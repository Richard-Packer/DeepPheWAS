#!/usr/bin/env Rscript
# profile_inputs.R
#
# Profiles the input files read by minimum_data_R() and data_preparation_R():
# column names and types, date formats, missingness, code formats and top values,
# and records per participant. Writes structure and aggregate counts only:
# no participant IDs and no row-level data. Every count below MIN_COUNT is
# written as "<10".
#
# Run on ALICE (the GP files need a lot of memory, so use a SLURM job):
#   module load R/4.3.1
#   Rscript profile_inputs.R
#
# Results are written to OUTPUT_DIR as tab-separated files. Read them before
# copying them off ALICE.
#
# Uses only packages DeepPheWAS already imports (data.table, lubridate, stringr).

# =========================== SET THESE PATHS ===========================
# Folder holding the linked health-record files (GP, HES, death)
LINKED_DIR <- "/path/to/linked_files_folder"

CONFIG <- list(
  dataset    = "ukb_alice",
  output_dir = "profile_out_ukb_alice",

  # Main dataset: the files minimum_data_R() reads (every file in main_dir
  # matching main_pattern, read in list.files() order as the package does)
  main_dir     = "/data/gen1/PheWAS/PheWAS_not_on_RFS/tab_data",
  main_pattern = "\\.gz$",
  main_files   = NULL,  # or a vector of full paths instead of main_dir
  r_format     = TRUE,  # TRUE for f.31.0.0 column names (ukbconv r / .tab)

  # Field-ID list. NULL = the package default (needs DeepPheWAS installed),
  # otherwise the full path to a fields-minimum.txt(.gz) file.
  field_list = NULL,

  # Linked files read by data_preparation_R(). Set any to NULL to skip it.
  GPC         = file.path(LINKED_DIR, "gp_clinical.txt.gz"),
  GPP         = file.path(LINKED_DIR, "gp_scripts.txt.gz"),
  HESIN       = file.path(LINKED_DIR, "hesin.txt.gz"),
  hesin_diag  = file.path(LINKED_DIR, "hesin_diag.txt.gz"),
  hesin_oper  = file.path(LINKED_DIR, "hesin_oper.txt.gz"),
  death_cause = file.path(LINKED_DIR, "death_cause.txt.gz"),
  death       = file.path(LINKED_DIR, "death.txt.gz"),
  king_coef   = NULL   # full path to the KING relatedness file, if you have it
)
# =======================================================================

MIN_COUNT <- 10L  # counts below this are written as "<10"
TOP_N     <- 20L  # top values reported per column
BATCH     <- 400L # main-dataset columns read per pass

# profile_worked_example.R sets CONFIG_OVERRIDE before sourcing this file
if (exists("CONFIG_OVERRIDE")) CONFIG <- CONFIG_OVERRIDE

suppressPackageStartupMessages({
  library(data.table)
  HAVE_BIT64 <- requireNamespace("bit64", quietly = TRUE)
  if (HAVE_BIT64) library(bit64)
})

# Fields data_preparation_R() uses from the main dataset
PREP_FIELDS <- c(31, 34, 52, 53, 190, 22001, 22005, 20002, 20008, 20004, 20010, 40005, 40006)

# Column names data_preparation_R() checks for in each linked file
EXPECTED <- list(
  GPC = c("eid", "data_provider", "event_dt", "read_2", "read_3", "value1", "value2", "value3"),
  GPP = c("eid", "data_provider", "issue_date", "read_2", "bnf_code", "dmd_code", "drug_name", "quantity"),
  HESIN = c("eid", "ins_index", "dsource", "source", "epistart", "epiend", "epidur", "bedyear", "epistat", "epitype", "epiorder", "spell_index", "spell_seq", "spelbgin", "spelend", "speldur", "pctcode", "gpprpct", "category", "elecdate", "elecdur", "admidate", "admimeth_uni", "admimeth", "admisorc_uni", "admisorc", "firstreg", "classpat_uni", "classpat", "intmanag_uni", "intmanag", "mainspef_uni", "mainspef", "tretspef_uni", "tretspef", "operstat", "disdate", "dismeth_uni", "dismeth", "disdest_uni", "disdest", "carersi"),
  hesin_diag = c("eid", "ins_index", "arr_index", "level", "diag_icd9", "diag_icd9_nb", "diag_icd10", "diag_icd10_nb"),
  hesin_oper = c("eid", "ins_index", "arr_index", "level", "opdate", "oper3", "oper3_nb", "oper4", "oper4_nb", "posopdur", "preopdur"),
  death_cause = c("eid", "ins_index", "arr_index", "level", "cause_icd10"),
  death = c("eid", "ins_index", "dsource", "source", "date_of_death"),
  king_coef = c("ID1", "ID2", "HetHet", "IBS0", "Kinship")
)

# Output helpers ---------------------------------------------------------

OUT <- new.env()

emit <- function(table, dt) {
  if (is.null(dt) || nrow(dt) == 0) return(invisible())
  dt <- cbind(data.table(dataset = CONFIG$dataset), as.data.table(dt))
  OUT[[table]] <- rbind(OUT[[table]], dt, fill = TRUE)
  invisible()
}

check <- function(input, name, n = NA, result = NA) {
  emit("checks", data.table(input = input, check = name, n = n, result = as.character(result)))
}

supp <- function(n) {
  n <- as.numeric(n)
  # true zeros are kept: they are structural and not disclosive
  ifelse(is.na(n), NA_character_,
         ifelse(n > 0 & n < MIN_COUNT, paste0("<", MIN_COUNT), format(n, scientific = FALSE, trim = TRUE)))
}

pct <- function(num, den) ifelse(num < MIN_COUNT | den == 0, NA_real_, round(100 * num / den, 2))

# Every column named n or n_* is a count and is suppressed on writing
write_out <- function() {
  dir.create(CONFIG$output_dir, showWarnings = FALSE, recursive = TRUE)
  for (nm in ls(OUT)) {
    dt <- copy(OUT[[nm]])
    for (cl in grep("^n$|^n_", names(dt), value = TRUE)) set(dt, j = cl, value = supp(dt[[cl]]))
    fwrite(dt, file.path(CONFIG$output_dir, paste0(nm, ".tsv")), sep = "\t", na = "NA", quote = FALSE)
  }
}

# Reading ----------------------------------------------------------------

# Reads a file, then makes it safe to profile:
# - fread() warnings can quote a whole data row between << and >>, which would
#   put participant data in the job log. The quoted text is removed.
# - Text that is not valid UTF-8 (UKB GP values hold Latin-1 bytes such as
#   0xB5 for the micro sign) makes gsub() and nchar() fail; it is converted
#   from Latin-1, and the number of converted values is logged.
read_input <- function(path, ...) {
  dt <- withCallingHandlers(
    read_raw(path, ...),
    warning = function(w) {
      msg <- gsub("<<.*?>>", "<<row text removed>>", conditionMessage(w))
      message("  fread warning (", basename(path), "): ", msg)
      invokeRestart("muffleWarning")
    }
  )
  for (cl in names(dt)[vapply(dt, is.character, logical(1))]) {
    x <- dt[[cl]]
    bad <- !is.na(x) & !validUTF8(x)
    if (any(bad)) {
      set(dt, i = which(bad), j = cl, value = iconv(x[bad], from = "latin1", to = "UTF-8"))
      message("  ", basename(path), ": ", cl, ": converted ", supp(sum(bad)),
              " values from Latin-1 to UTF-8")
    }
  }
  dt
}

# fread() needs R.utils for .gz files; fall back to zcat or gzfile without it
read_raw <- function(path, ...) {
  if (!grepl("\\.gz$", path) || requireNamespace("R.utils", quietly = TRUE)) return(fread(path, ...))
  if (.Platform$OS.type == "unix" && nzchar(Sys.which("zcat"))) {
    return(fread(cmd = paste("zcat", shQuote(path)), ...))
  }
  con <- gzfile(path)
  on.exit(close(con))
  fread(text = readLines(con), ...)
}

read_header <- function(path) {
  con <- gzfile(path)
  on.exit(close(con))
  # The trailing newline stops fread() treating a one-line string as a file name
  names(fread(text = paste0(readLines(con, n = 1), "\n"), header = TRUE))
}

# integer64 columns cannot be turned into text without bit64
fix_integer64 <- function(dt, path, read_args) {
  i64 <- names(dt)[vapply(dt, inherits, logical(1), "integer64")]
  if (length(i64) && !HAVE_BIT64) {
    re <- do.call(read_input, c(list(path, select = i64, colClasses = "character"), read_args))
    for (cl in i64) set(dt, j = cl, value = re[[cl]])
  }
  dt
}

# Profiling helpers ------------------------------------------------------

present <- function(x) if (is.character(x)) !is.na(x) & x != "" else !is.na(x)

# Value counts of non-missing, non-empty values, as text
vc <- function(x) {
  x <- x[present(x)]
  if (!length(x)) return(data.table(value = character(), N = integer()))
  if (inherits(x, "Date")) x <- format(x)
  data.table(value = x)[, .N, by = value][, value := as.character(value)][]
}

shape <- function(x) gsub("[A-Za-z]", "A", gsub("[0-9]", "9", x))

profile_columns <- function(dt, input, file, raw = names(dt), skip = character()) {
  n <- nrow(dt)
  rbindlist(lapply(seq_along(dt), function(i) {
    cl <- names(dt)[i]
    if (cl %in% skip) return(NULL)
    x <- dt[[i]]
    na <- sum(is.na(x))
    empty <- if (is.character(x)) sum(!is.na(x) & x == "") else 0L
    n_present <- n - na - empty
    data.table(input = input, file = file, column = cl, raw_column = raw[i],
               class = class(x)[1], n_rows = n, n_present = n_present,
               # complement suppression: a missing count would reveal a small present count
               n_missing = if (n_present < MIN_COUNT) NA_real_ else na,
               n_empty = if (n_present < MIN_COUNT) NA_real_ else empty,
               pct_missing = if (n_present < MIN_COUNT) NA_real_ else pct(na + empty, n),
               distinct_values = uniqueN(x[present(x)]))
  }))
}

top_values <- function(x, input, column) {
  tb <- vc(x)[order(-N)][N >= MIN_COUNT]
  tb <- tb[seq_len(min(nrow(tb), TOP_N))]
  if (!nrow(tb)) return(invisible())
  emit("values", data.table(input = input, column = column, rank = seq_len(nrow(tb)), value = tb$value, n = tb$N))
}

numeric_summary <- function(x, input, column) {
  x <- as.numeric(x[!is.na(x)])
  if (length(x) < 100) return(invisible())  # quantiles of very few values are close to row-level
  q <- quantile(x, c(.05, .25, .5, .75, .95), names = FALSE)
  emit("numeric_summary", data.table(input = input, column = column, n = length(x),
                                     mean = signif(mean(x), 5), p05 = signif(q[1], 5), p25 = signif(q[2], 5),
                                     p50 = signif(q[3], 5), p75 = signif(q[4], 5), p95 = signif(q[5], 5)))
}

profile_codes <- function(x, input, column, system) {
  tb <- vc(x)
  if (!nrow(tb)) return(invisible())
  shapes <- tb[, .(n = sum(N)), by = .(value = shape(value))][order(-n)]
  shapes <- shapes[seq_len(min(nrow(shapes), 15))]
  lens <- tb[, .(n = sum(N)), by = .(value = as.character(nchar(value)))][order(as.integer(value))]
  emit("code_formats", data.table(input = input, column = column, system = system, kind = "shape", shapes))
  emit("code_formats", data.table(input = input, column = column, system = system, kind = "length", lens))
  check(input, paste0(column, ": distinct codes"), result = nrow(tb))
  top_values(x, input, column)
}

SPECIAL_DATES <- as.Date(c("1900-01-01", "1901-01-01", "1902-02-02", "1903-03-03", "2037-07-07"))

# parser: the lubridate function data_preparation_R() applies to this column
profile_dates <- function(x, input, column, parser = NA) {
  tb <- vc(x)
  if (!nrow(tb)) return(invisible())
  total <- sum(tb$N)
  emit("dates", data.table(input = input, column = column, kind = "class_from_fread", value = class(x)[1], n = total))
  shapes <- tb[, .(n = sum(N)), by = .(value = shape(value))][order(-n)]
  emit("dates", data.table(input = input, column = column, kind = "shape", shapes[seq_len(min(nrow(shapes), 10))]))
  # lubridate parsers see a Date as its ISO text, so parsing tb$value matches the package
  d_dmy <- suppressWarnings(lubridate::dmy(tb$value, quiet = TRUE))
  d_ymd <- suppressWarnings(lubridate::ymd(tb$value, quiet = TRUE))
  ok_dmy <- sum(tb$N[!is.na(d_dmy)])
  ok_ymd <- sum(tb$N[!is.na(d_ymd)])
  emit("dates", data.table(input = input, column = column, kind = "parses_as", value = c("dmy", "ymd"), n = c(ok_dmy, ok_ymd)))
  if (!is.na(parser)) {
    ok <- if (parser == "dmy") ok_dmy else ok_ymd
    check(input, paste0(column, ": parsed by package parser ", parser), n = ok, result = paste0(pct(ok, total), "%"))
    check(input, paste0(column, ": NOT parsed by package parser ", parser), n = total - ok)
  }
  d <- if (ok_dmy >= ok_ymd) d_dmy else d_ymd
  yrs <- data.table(year = as.integer(format(d, "%Y")), N = tb$N)[!is.na(year), .(n = sum(N)), by = year][order(year)]
  emit("date_years", data.table(input = input, column = column, yrs))
  # UKB placeholder dates; only those that occur are written
  sp <- vapply(SPECIAL_DATES, function(s) sum(tb$N[!is.na(d) & d == s]), numeric(1))
  emit("dates", data.table(input = input, column = column, kind = "special_date", value = format(SPECIAL_DATES), n = sp)[n > 0])
}

RPP_BREAKS <- c(0, 1, 2, 5, 10, 20, 50, 100, 500, 1000, Inf)
RPP_LABELS <- c("1", "2", "3-5", "6-10", "11-20", "21-50", "51-100", "101-500", "501-1000", ">1000")

# cnt: number of records for each participant
emit_rpp <- function(cnt, input, measure) {
  cnt <- cnt[cnt > 0]
  if (!length(cnt)) return(invisible())
  tb <- as.data.table(table(bin = cut(cnt, RPP_BREAKS, labels = RPP_LABELS)))
  emit("records_per_participant", data.table(input = input, measure = measure, bin = tb$bin, n = tb$N))
  check(input, paste0(measure, ": participants with >=1 record"), n = length(cnt))
  numeric_summary(cnt, input, paste0(measure, ": records per participant"))
}

rpp <- function(eid, input, measure) emit_rpp(data.table(eid = eid)[, .N, by = eid]$N, input, measure)

# Main dataset -----------------------------------------------------------

# The package's renaming of r_format names: f.31.0.0 -> 31-0.0, f.eid -> eid
normalise <- function(cols) {
  if (!CONFIG$r_format) return(cols)
  cols <- stringr::str_replace(cols, "f\\.", "")
  stringr::str_replace(cols, "\\.", "-")
}
field_of <- function(norm) suppressWarnings(as.integer(sub("-.*", "", norm)))

load_field_ids <- function() {
  path <- CONFIG$field_list
  if (is.null(path)) {
    path <- system.file("extdata", "fields-minimum.txt.gz", package = "DeepPheWAS")
    if (path == "") stop("DeepPheWAS is not installed: set CONFIG$field_list to the path of fields-minimum.txt.gz")
  }
  con <- gzfile(path)
  on.exit(close(con))
  as.integer(readLines(con))
}

profile_main <- function() {
  input <- "main"
  ids <- load_field_ids()
  files <- if (!is.null(CONFIG$main_files)) CONFIG$main_files else
    list.files(CONFIG$main_dir, pattern = CONFIG$main_pattern, full.names = TRUE)
  if (!length(files)) stop("No main dataset files found")

  # selection exactly as minimum_data_R() builds it
  headings <- if (CONFIG$r_format) paste0("f.", ids, ".") else paste0("^", ids, "-")
  pattern <- paste0(c(headings, "eid", "f.eid"), collapse = "|")

  sel <- rbindlist(lapply(files, function(f) {
    cols <- read_header(f)
    norm <- normalise(cols)
    data.table(input = input, file = basename(f), position = seq_along(cols), column = norm,
               raw_column = cols, field = field_of(norm),
               selected_by_package = stringr::str_detect(cols, pattern))
  }))
  sel[, in_field_list := field %in% ids]
  sel[, used_by_data_preparation := field %in% PREP_FIELDS]
  emit("selection", sel)
  for (f in unique(sel$file)) {
    s <- sel[file == f]
    emit("files", data.table(input = input, file = f, status = "read", columns_in_file = nrow(s),
                             columns_selected = sum(s$selected_by_package),
                             selected_not_in_field_list = sum(s$selected_by_package & !s$in_field_list & s$position > 1),
                             first_column = s$raw_column[1]))
  }
  check(input, "field IDs in list (distinct)", n = length(unique(ids)))
  check(input, "field IDs in list found in files", n = sum(unique(ids) %in% sel$field))
  check(input, "columns selected by package pattern", n = sum(sel$selected_by_package))
  check(input, "columns selected but field not in list", n = sum(sel$selected_by_package & !sel$in_field_list & sel$position > 1))
  check(input, "selected column names in more than one file",
        n = sel[selected_by_package & position > 1, .N, by = column][N > 1, .N])

  # column order the package sees after the join: file order, then position
  joined_order <- sel[selected_by_package & position > 1, column]
  for (pr in list(c(20002, 20008), c(20004, 20010), c(40006, 40005))) {
    a <- sub("^[0-9]+-", "", grep(paste0("^", pr[1], "-"), joined_order, value = TRUE))
    b <- sub("^[0-9]+-", "", grep(paste0("^", pr[2], "-"), joined_order, value = TRUE))
    if (length(a) || length(b)) check(input, paste0("column order of ", pr[1], " matches ", pr[2]), result = identical(a, b))
  }

  # pass 1: type and missingness of every selected column, in batches
  eids <- list()
  for (f in files) {
    s <- sel[file == basename(f) & selected_by_package]
    message("main: ", basename(f), " (", nrow(s), " selected columns)")
    pos <- s$position[s$position > 1]
    batches <- split(pos, ceiling(seq_along(pos) / BATCH))
    if (!length(batches)) batches <- list(integer())
    for (b in seq_along(batches)) {
      dt <- read_input(f, select = c(1L, batches[[b]]))
      setnames(dt, 1, "eid")
      if (b == 1) {
        eids[[f]] <- dt$eid
        emit("files", data.table(input = input, file = basename(f), status = "rows", n_rows = nrow(dt),
                                 n_participants = uniqueN(dt$eid), n_duplicate_ids = nrow(dt) - uniqueN(dt$eid)))
        emit("columns", profile_columns(dt[, 1], input, basename(f), raw = s$raw_column[1]))
      }
      if (ncol(dt) > 1) {
        emit("columns", profile_columns(dt[, -1], input, basename(f),
                                        raw = sel[file == basename(f)][match(batches[[b]], position), raw_column]))
      }
      rm(dt); gc(verbose = FALSE)
    }
  }
  all_eid <- unique(unlist(eids, use.names = FALSE))
  check(input, "participants across all main files", n = length(all_eid))

  # pass 2: the fields data_preparation_R() uses, joined on eid as the package does
  parts <- lapply(files, function(f) {
    s <- sel[file == basename(f) & selected_by_package & used_by_data_preparation & position > 1]
    if (!nrow(s)) return(NULL)
    dt <- read_input(f, select = c(1L, s$position))
    setnames(dt, c("eid", s$column))
    dt
  })
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) {
    check(input, "fields used by data_preparation_R present", result = FALSE)
    return(list(eid = all_eid, callrate = NULL))
  }
  K <- Reduce(function(a, b) merge(a, b, by = "eid", all = TRUE), parts)
  profile_prep_fields(K, input)
  cr <- grep("^22005-", names(K), value = TRUE)
  callrate <- if (length(cr)) K[, c("eid", cr[1]), with = FALSE] else NULL
  rm(K, parts); gc(verbose = FALSE)
  list(eid = all_eid, callrate = callrate)
}

cols_of <- function(K, f) grep(paste0("^", f, "-"), names(K), value = TRUE)

profile_prep_fields <- function(K, input) {
  for (f in PREP_FIELDS) check(input, paste0("field ", f, ": columns present"), n = NA, result = length(cols_of(K, f)))

  # single-value fields: the package takes the first matching column
  for (f in c(31, 22001, 190, 52)) {
    cc <- cols_of(K, f)
    if (length(cc)) top_values(K[[cc[1]]], input, cc[1])
  }
  for (f in c(34, 22005)) {
    cc <- cols_of(K, f)
    if (length(cc)) { numeric_summary(K[[cc[1]]], input, cc[1]); if (f == 34) top_values(K[[cc[1]]], input, cc[1]) }
  }
  s1 <- cols_of(K, 31); s2 <- cols_of(K, 22001)
  if (length(s1) && length(s2)) {
    top_values(paste0("31=", K[[s1[1]]], " | 22001=", K[[s2[1]]]), input, "reported sex (31) x genetic sex (22001)")
  }
  for (cl in cols_of(K, 53)) profile_dates(K[[cl]], input, cl, parser = "ymd")

  profile_array_pair(K, input, 20002, 20008, "UKB self-report non-cancer coding 6", decimal_year = TRUE)
  profile_array_pair(K, input, 20004, 20010, "UKB self-report operation coding 5", decimal_year = TRUE)
  profile_array_pair(K, input, 40006, 40005, "ICD-10 (cancer registry)", decimal_year = FALSE)
}

# code field + date field with matching instance.array columns
profile_array_pair <- function(K, input, code_f, date_f, system, decimal_year) {
  cc <- cols_of(K, code_f); dc <- cols_of(K, date_f)
  if (!length(cc)) return(invisible())
  label <- paste0(code_f, " (all instances)")
  codes <- unlist(K[, cc, with = FALSE], use.names = FALSE)
  if (is.character(codes)) codes[codes == ""] <- NA
  profile_codes(codes, input, label, system)
  per_person <- rowSums(as.matrix(K[, lapply(.SD, present), .SDcols = cc]))
  emit_rpp(per_person, input, paste0(code_f, " entries"))

  if (!length(dc)) return(invisible())
  dlabel <- paste0(date_f, " (all instances)")
  if (decimal_year) {
    dates <- unlist(K[, dc, with = FALSE], use.names = FALSE)
    for (v in c(-1, -3)) check(input, paste0(dlabel, ": value ", v), n = sum(dates == v, na.rm = TRUE))
    check(input, paste0(dlabel, ": other negative values"), n = sum(dates < 0 & !dates %in% c(-1, -3), na.rm = TRUE))
    pos <- dates[!is.na(dates) & dates > 0]
    emit("dates", data.table(input = input, column = dlabel, kind = "class_from_fread", value = class(dates)[1], n = length(pos)))
    emit("dates", data.table(input = input, column = dlabel, kind = "shape",
                             data.table(value = shape(format(pos, trim = TRUE)))[, .(n = .N), by = value][order(-n)][1:min(.N, 10)]))
    emit("date_years", data.table(input = input, column = dlabel,
                                  data.table(year = as.integer(floor(pos)))[, .(n = .N), by = year][order(year)]))
    numeric_summary(pos, input, dlabel)
  } else {
    profile_dates(unlist(lapply(dc, function(cl) as.character(K[[cl]])), use.names = FALSE), input, dlabel, parser = "ymd")
  }

  # pair code and date by matching instance.array suffix
  suf <- intersect(sub("^[0-9]+-", "", cc), sub("^[0-9]+-", "", dc))
  code_no_date <- 0; date_no_code <- 0; code_and_date <- 0; fallback_no_visit <- 0
  for (s in suf) {
    cp <- present(K[[paste0(code_f, "-", s)]])
    dv <- K[[paste0(date_f, "-", s)]]
    dp <- present(dv) & (!decimal_year | !(dv %in% c(-1, -3)))
    code_and_date <- code_and_date + sum(cp & dp)
    code_no_date <- code_no_date + sum(cp & !dp)
    date_no_code <- date_no_code + sum(!cp & present(dv))
    if (decimal_year) {
      visit <- paste0("53-", sub("\\..*", "", s), ".0")
      vp <- if (visit %in% names(K)) present(K[[visit]]) else rep(FALSE, nrow(K))
      fallback_no_visit <- fallback_no_visit + sum(cp & !dp & !vp)
    }
  }
  check(input, paste0(code_f, ": entries with a usable ", date_f, " value"), n = code_and_date)
  check(input, paste0(code_f, ": entries without a usable ", date_f, " value"), n = code_no_date,
        result = if (decimal_year) "package falls back to the assessment date (53)" else "package drops these")
  check(input, paste0(date_f, ": values without a ", code_f, " code"), n = date_no_code)
  if (decimal_year) check(input, paste0(code_f, ": entries with no usable year and no assessment date"), n = fallback_no_visit)
}

# Linked files -----------------------------------------------------------

load_linked <- function(input, na_strings = NULL) {
  path <- CONFIG[[input]]
  if (is.null(path)) {
    emit("files", data.table(input = input, file = NA, status = "not supplied"))
    return(NULL)
  }
  if (!file.exists(path)) {
    emit("files", data.table(input = input, file = basename(path), status = "file not found"))
    return(NULL)
  }
  message(input, ": reading ", basename(path))
  args <- if (is.null(na_strings)) list() else list(na.strings = na_strings)
  dt <- do.call(read_input, c(list(path), args))
  dt <- fix_integer64(dt, path, args)
  id <- if ("eid" %in% names(dt)) "eid" else names(dt)[1]
  emit("files", data.table(input = input, file = basename(path), status = "read", columns_in_file = ncol(dt),
                           first_column = names(dt)[1], n_rows = nrow(dt),
                           n_participants = if (input == "king_coef") NA else uniqueN(dt[[id]])))
  emit("columns", profile_columns(dt, input, basename(path)))
  exp <- EXPECTED[[input]]
  check(input, "expected columns missing", n = NA, result = paste(setdiff(exp, names(dt)), collapse = ","))
  check(input, "columns not in expected list", n = NA, result = paste(setdiff(names(dt), exp), collapse = ","))
  dt
}

in_main <- function(dt, input, main_eid) {
  if (!length(main_eid) || !"eid" %in% names(dt)) return(invisible())
  u <- unique(dt$eid)
  check(input, "participants also in main dataset", n = sum(u %in% main_eid), result = paste0(pct(sum(u %in% main_eid), length(u)), "%"))
}

col_or_na <- function(dt, cl) if (cl %in% names(dt)) dt[[cl]] else rep(NA, nrow(dt))

profile_gp <- function(main_eid) {
  g <- load_linked("GPC", na_strings = "")
  if (!is.null(g)) {
    profile_dates(col_or_na(g, "event_dt"), "GPC", "event_dt", parser = "dmy")
    profile_codes(col_or_na(g, "read_2"), "GPC", "read_2", "Read v2")
    profile_codes(col_or_na(g, "read_3"), "GPC", "read_3", "CTV3 (Read v3)")
    for (cl in intersect(c("data_provider", "provider"), names(g))) top_values(g[[cl]], "GPC", cl)
    for (cl in intersect(c("value1", "value2", "value3"), names(g))) {
      top_values(g[[cl]], "GPC", cl)
      profile_codes(g[[cl]], "GPC", paste0(cl, " (format)"), "free value")
    }
    r2 <- present(col_or_na(g, "read_2")); r3 <- present(col_or_na(g, "read_3"))
    check("GPC", "rows with read_2 and read_3", n = sum(r2 & r3))
    check("GPC", "rows with read_2 only", n = sum(r2 & !r3))
    check("GPC", "rows with read_3 only", n = sum(!r2 & r3))
    check("GPC", "rows with neither code", n = sum(!r2 & !r3))
    rpp(g$eid, "GPC", "GPC rows")
    in_main(g, "GPC", main_eid)
    rm(g); gc(verbose = FALSE)
  }

  p <- load_linked("GPP", na_strings = "")
  if (!is.null(p)) {
    profile_dates(col_or_na(p, "issue_date"), "GPP", "issue_date", parser = "dmy")
    profile_codes(col_or_na(p, "read_2"), "GPP", "read_2", "Read v2")
    profile_codes(col_or_na(p, "bnf_code"), "GPP", "bnf_code", "BNF")
    profile_codes(col_or_na(p, "dmd_code"), "GPP", "dmd_code", "dm+d")
    for (cl in intersect(c("data_provider", "provider"), names(p))) top_values(p[[cl]], "GPP", cl)
    # drug_name and quantity are free text: types and missingness only (in columns.tsv)
    rpp(p$eid, "GPP", "GPP rows")
    in_main(p, "GPP", main_eid)
    rm(p); gc(verbose = FALSE)
  }
}

profile_hes <- function(main_eid) {
  h <- load_linked("HESIN")
  hes_dates <- NULL
  if (!is.null(h)) {
    profile_dates(col_or_na(h, "epistart"), "HESIN", "epistart", parser = "dmy")
    profile_dates(col_or_na(h, "admidate"), "HESIN", "admidate", parser = "dmy")
    for (cl in intersect(c("dsource", "source", "level"), names(h))) top_values(h[[cl]], "HESIN", cl)
    rpp(h$eid, "HESIN", "HESIN episodes")
    in_main(h, "HESIN", main_eid)
    check("HESIN", "duplicate eid + ins_index rows", n = nrow(h) - uniqueN(h[, c("eid", "ins_index")]))
    # date the package uses: epistart, else admidate, then dmy() (data_preparation.R lines 383-389)
    es <- col_or_na(h, "epistart"); ad <- col_or_na(h, "admidate")
    if (is.character(es)) es[es == ""] <- NA
    if (is.character(ad)) ad[ad == ""] <- NA
    check("HESIN", "episodes with epistart missing, admidate present", n = sum(is.na(es) & !is.na(ad)))
    check("HESIN", "episodes with both dates missing", n = sum(is.na(es) & is.na(ad)))
    dated <- ifelse(is.na(es) & is.na(ad), NA, ifelse(is.na(es), ad, es))
    u <- unique(dated)
    ok_u <- !is.na(suppressWarnings(lubridate::dmy(u, quiet = TRUE)))
    ok <- ok_u[match(dated, u)]
    check("HESIN", "episodes with a date the package can parse", n = sum(ok), result = paste0(pct(sum(ok), nrow(h)), "%"))
    hes_dates <- unique(data.table(eid = h$eid, ins_index = h$ins_index, dated_ok = ok))
    rm(h); gc(verbose = FALSE)
  }

  d <- load_linked("hesin_diag", na_strings = "")
  if (!is.null(d)) {
    top_values(col_or_na(d, "level"), "hesin_diag", "level")
    profile_codes(col_or_na(d, "diag_icd10"), "hesin_diag", "diag_icd10", "ICD-10")
    profile_codes(col_or_na(d, "diag_icd9"), "hesin_diag", "diag_icd9", "ICD-9")
    i10 <- present(col_or_na(d, "diag_icd10")); i9 <- present(col_or_na(d, "diag_icd9"))
    check("hesin_diag", "rows with ICD-10 only", n = sum(i10 & !i9))
    check("hesin_diag", "rows with ICD-9 only", n = sum(!i10 & i9))
    check("hesin_diag", "rows with both", n = sum(i10 & i9))
    check("hesin_diag", "rows with neither", n = sum(!i10 & !i9))
    rpp(d$eid, "hesin_diag", "hesin_diag rows")
    in_main(d, "hesin_diag", main_eid)
    join_coverage(d, hes_dates, "hesin_diag")
    rm(d); gc(verbose = FALSE)
  }

  o <- load_linked("hesin_oper")
  if (!is.null(o)) {
    top_values(col_or_na(o, "level"), "hesin_oper", "level")
    profile_codes(col_or_na(o, "oper4"), "hesin_oper", "oper4", "OPCS-4")
    profile_codes(col_or_na(o, "oper3"), "hesin_oper", "oper3", "OPCS-3")
    profile_dates(col_or_na(o, "opdate"), "hesin_oper", "opdate")  # not used by the package
    rpp(o$eid, "hesin_oper", "hesin_oper rows")
    in_main(o, "hesin_oper", main_eid)
    join_coverage(o, hes_dates, "hesin_oper")
    rm(o); gc(verbose = FALSE)
  }
}

# rows of a HES child table that find an episode, and a parseable date, in HESIN
join_coverage <- function(dt, hes_dates, input) {
  if (is.null(hes_dates) || !all(c("eid", "ins_index") %in% names(dt))) return(invisible())
  m <- merge(dt[, c("eid", "ins_index")], hes_dates, by = c("eid", "ins_index"), all.x = TRUE, sort = FALSE)
  check(input, "rows matching a HESIN episode (eid + ins_index)", n = sum(!is.na(m$dated_ok)),
        result = paste0(pct(sum(!is.na(m$dated_ok)), nrow(dt)), "%"))
  check(input, "rows kept by package (matched with parseable date)", n = sum(m$dated_ok %in% TRUE),
        result = paste0(pct(sum(m$dated_ok %in% TRUE), nrow(dt)), "%"))
}

profile_death <- function(main_eid) {
  dd <- load_linked("death")
  death_ok <- NULL
  if (!is.null(dd)) {
    profile_dates(col_or_na(dd, "date_of_death"), "death", "date_of_death", parser = "dmy")
    for (cl in intersect(c("dsource", "source", "ins_index"), names(dd))) top_values(dd[[cl]], "death", cl)
    rpp(dd$eid, "death", "death records")
    in_main(dd, "death", main_eid)
    dod <- suppressWarnings(lubridate::dmy(as.character(col_or_na(dd, "date_of_death")), quiet = TRUE))
    multi <- data.table(eid = dd$eid, dod = dod)[!is.na(dod), uniqueN(dod), by = eid][V1 > 1, .N]
    check("death", "participants with more than one distinct date of death (package drops them)", n = multi)
    death_ok <- unique(data.table(eid = dd$eid, ins_index = col_or_na(dd, "ins_index"), dated_ok = !is.na(dod)))
    rm(dd); gc(verbose = FALSE)
  }

  dc <- load_linked("death_cause")
  if (!is.null(dc)) {
    top_values(col_or_na(dc, "level"), "death_cause", "level")
    profile_codes(col_or_na(dc, "cause_icd10"), "death_cause", "cause_icd10", "ICD-10")
    rpp(dc$eid, "death_cause", "death_cause rows")
    in_main(dc, "death_cause", main_eid)
    if (!is.null(death_ok)) {
      m <- merge(dc[, c("eid", "ins_index")], death_ok, by = c("eid", "ins_index"), all.x = TRUE, sort = FALSE)
      check("death_cause", "rows matching a death record with a parseable date", n = sum(m$dated_ok %in% TRUE),
            result = paste0(pct(sum(m$dated_ok %in% TRUE), nrow(dc)), "%"))
    }
    rm(dc); gc(verbose = FALSE)
  }
}

profile_king <- function(main) {
  k <- load_linked("king_coef")
  if (is.null(k)) return(invisible())
  for (cl in intersect(c("Kinship", "HetHet", "IBS0"), names(k))) numeric_summary(k[[cl]], "king_coef", cl)
  if ("Kinship" %in% names(k)) {
    b <- cut(k$Kinship, c(-Inf, 0.0442, 0.0884, 0.177, 0.354, Inf),
             labels = c("<0.0442", "0.0442-0.0884", "0.0884-0.177 (2nd degree)", "0.177-0.354 (1st degree)", ">=0.354 (duplicate/MZ)"), right = FALSE)
    tb <- as.data.table(table(bin = b))
    emit("records_per_participant", data.table(input = "king_coef", measure = "pairs by Kinship band", bin = tb$bin, n = tb$N))
    check("king_coef", "pairs with Kinship >= 0.0884 (kept by package)", n = sum(k$Kinship >= 0.0884, na.rm = TRUE))
  }
  if (all(c("ID1", "ID2") %in% names(k))) {
    rpp(c(k$ID1, k$ID2), "king_coef", "pairs per participant")
    ids <- unique(c(k$ID1, k$ID2))
    check("king_coef", "IDs found in main dataset", n = sum(ids %in% main$eid))
    if (!is.null(main$callrate)) {
      cr <- main$callrate[present(main$callrate[[2]])]
      check("king_coef", "IDs with a call rate (22005)", n = sum(ids %in% cr$eid))
    }
  }
}

# Run --------------------------------------------------------------------

message("Profiling dataset '", CONFIG$dataset, "' into ", CONFIG$output_dir)
main <- profile_main(); write_out()
profile_gp(main$eid);   write_out()
profile_hes(main$eid);  write_out()
profile_death(main$eid); write_out()
profile_king(main);     write_out()
message("Done. Files written to ", normalizePath(CONFIG$output_dir))
