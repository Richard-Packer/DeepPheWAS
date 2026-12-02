# make_fixtures.R
#
# Builds the synthetic UK Biobank-shaped input files used by the tests in
# tests/testthat/fixtures/ukb/. Run from the package root:
#
#   Rscript tests/testthat/fixtures/make_fixtures.R
#
# All data are invented. Layouts (file formats, column names, delimiters,
# date formats, code shapes) follow the profile of the real UKB files on ALICE
# (December 2026), which is where each edge case below comes from. Nothing
# here is copied from real participant data.
#
# The output is deterministic (fixed seed), so rerunning gives identical
# files. If you change this script, rerun it and explain the resulting
# snapshot changes in the commit message.

suppressPackageStartupMessages(library(data.table))
set.seed(20261202)

out <- file.path("tests", "testthat", "fixtures", "ukb")
unlink(out, recursive = TRUE)
dir.create(file.path(out, "main_csv"), recursive = TRUE)
dir.create(file.path(out, "main_r"), recursive = TRUE)

N <- 300L
eid <- 3000000L + seq_len(N)

# Participants with hand-set edge cases. Everyone else is random.
EDGE <- list(
  no_genetic_sex     = eid[1],   # 22001 missing: reported sex (31) is used
  no_sex_at_all      = eid[2],   # 31 and 22001 missing: dropped from combined_sex
  sex_mismatch       = eid[3],   # 22001 differs from 31: genetic sex wins
  sr_year_minus1     = eid[4],   # 20008 = -1: falls back to assessment date
  sr_year_minus3     = eid[5],   # 20008 = -3: falls back to assessment date
  sr_year_missing    = eid[6],   # 20002 code with no 20008 value
  sr_instance2       = eid[7],   # self-report at the instance 2 visit
  op_year_minus1     = eid[8],   # 20010 = -1
  cancer_5char       = eid[9],   # 40006 five-character code, truncated to 4
  cancer_no_code     = eid[10],  # 40005 date with no 40006 code
  lost_died          = eid[11],  # 190 = 1 (death): not a control exclusion
  lost_withdrew      = eid[12],  # 190 = 5: control exclusion
  gp_placeholders    = eid[13],  # GP dates 1901-01-01, 1902-02-02, 1903-03-03, 2037-07-07
  gp_no_date         = eid[14],  # GP rows with an empty event_dt
  gp_latin1          = eid[15],  # GP value3 holds a Latin-1 byte (micro sign)
  hes_admidate_only  = eid[16],  # episode with epistart empty, admidate present
  hes_no_dates       = eid[17],  # episode with both dates empty
  hes_orphan_diag    = eid[18],  # diag row whose ins_index has no HESIN episode
  hes_icd9           = eid[19],  # ICD-9 episode, including a 6-character code
  hes_icd10_5char    = eid[20],  # ICD-10 five-character code, truncated to 4
  death_two_same     = eid[21],  # two death records with the same date
  death_two_diff     = eid[22],  # two death records with different dates: dropped
  excluded_1         = eid[23],  # listed in exclusions.txt
  excluded_2         = eid[24],  # listed in exclusions.txt
  not_in_part2       = eid[25]   # absent from the second main-dataset file
)

pick <- function(x, n, ...) x[sample.int(length(x), n, replace = TRUE, ...)]
dmy_text <- function(d) format(d, "%d/%m/%Y")
rand_date <- function(n, from, to) as.Date(from) + sample.int(as.integer(as.Date(to) - as.Date(from)), n, replace = TRUE)
dec_year <- function(d) {
  y <- as.integer(format(d, "%Y"))
  round(y + (as.integer(format(d, "%j")) - 1) / 365.25, 4)
}

# Code pools: real code systems, shapes as seen in the ALICE profile
SR_NC <- c(1065L, 1066L, 1074L, 1111L, 1220L, 1223L, 1226L, 1082L, 1081L, 1453L, 1286L, 99999L)
SR_OP <- c(1069L, 1095L, 1138L, 1501L, 1197L, 1428L)
CANCER <- c("C509", "C61", "C443", "C189", "D069", "C449", "C800")
READ2 <- c("A789A", "A5322", "9Oi0.", "178B.", "1M8..", "12521", "A73z.", "12CL.", "AB504",
           "122..", "14B4.", "1B6B.", "2822.", "1Bc..", "1B24.", "G30..", "H33..", "C10..", "1994")
CTV3 <- c("F261z", "F250z", "E2721", "663O.", "A30z.", "12C1.", "663O0", "F2543", "1BAZ.",
          "F35z0", "XE0Uh", "X76Ds", "XaIP9", "Eu951", "A5323", "XE2eD", "Xa3fQ", "XaJLa")
ICD10 <- c("I10", "I209", "I251", "J459", "J440", "E119", "K219", "M179", "N390", "R074",
           "Z864", "K573", "I489", "C509", "G473", "F329", "M545", "R10", "Z880", "I500")
ICD10_EXT <- c("W010", "X599", "Y831", "V892")
ICD9 <- c("4109", "4019", "4939", "2500", "5409", "V700", "4140")
OPCS4 <- c("H229", "W401", "G451", "K401", "M459", "C751", "Q071", "T202")
OPCS3 <- c("812", "4501", "93", "7")

# Main dataset ----------------------------------------------------------------

sex <- rbinom(N, 1, 0.45)
main <- data.table(eid = eid, `31-0.0` = sex)
main[, `34-0.0` := sample(1937:1970, N, replace = TRUE)]
main[, `52-0.0` := sample(1:12, N, replace = TRUE)]
visit0 <- rand_date(N, "2006-03-01", "2010-10-01")
main[, `53-0.0` := format(visit0)]
has_v1 <- runif(N) < 0.10; has_v2 <- runif(N) < 0.20; has_v3 <- runif(N) < 0.05
has_v2[eid == EDGE$sr_instance2] <- TRUE
main[, `53-1.0` := ifelse(has_v1, format(visit0 + sample(1200:2000, N, TRUE)), NA_character_)]
main[, `53-2.0` := ifelse(has_v2, format(visit0 + sample(2500:4000, N, TRUE)), NA_character_)]
main[, `53-3.0` := ifelse(has_v3, format(visit0 + sample(4100:4500, N, TRUE)), NA_character_)]
gsex <- ifelse(runif(N) < 0.05, NA, sex)
main[, `22001-0.0` := gsex]
main[, `22005-0.0` := ifelse(is.na(gsex), NA, round(rlnorm(N, log(0.003), 0.8), 6))]
main[, `190-0.0` := NA_integer_]
main[sample.int(N, 6), `190-0.0` := sample(c(2L, 3L, 4L), 6, TRUE)]
main[eid == EDGE$no_genetic_sex, c("22001-0.0", "22005-0.0") := list(NA, NA)]
main[eid == EDGE$no_sex_at_all, c("31-0.0", "22001-0.0", "22005-0.0") := list(NA, NA, NA)]
main[eid == EDGE$sex_mismatch, c("31-0.0", "22001-0.0") := list(1L, 0L)]
main[eid == EDGE$lost_died, `190-0.0` := 1L]
main[eid == EDGE$lost_withdrew, `190-0.0` := 5L]
# Fields in the default field list that data_preparation_R() does not use
main[, `21003-0.0` := as.integer(format(visit0, "%Y")) - `34-0.0`]
main[, `50-0.0` := round(rnorm(N, 168, 9), 1)]
# A field not in the field list: minimum_data_R() must drop it
main[, `4041-0.0` := sample(0:1, N, TRUE)]

# Self-report (20002/20008 non-cancer, 20004/20010 operations): 4 instances x
# 4 arrays. A code exists only for instances the participant attended. Years
# are decimal years with -1 (unknown) and -3 (prefer not to answer).
visits <- list(rep(TRUE, N), has_v1, has_v2, has_v3)
self_report <- function(code_field, year_field, pool, p) {
  cols <- list()
  for (i in 0:3) for (a in 0:3) {
    present <- visits[[i + 1]] & runif(N) < p / (a + 1)
    code <- ifelse(present, pick(pool, N), NA)
    visit_date <- as.Date(main[[paste0("53-", i, ".0")]])
    onset <- visit_date - sample(200:15000, N, TRUE)
    yr <- ifelse(present, dec_year(onset), NA)
    odd <- present & runif(N) < 0.04
    yr[odd] <- sample(c(-1, -3), sum(odd), TRUE)
    cols[[paste0(code_field, "-", i, ".", a)]] <- code
    cols[[paste0(year_field, "-", i, ".", a)]] <- yr
  }
  as.data.table(cols)
}
sr_nc <- self_report(20002, 20008, SR_NC, 0.6)
sr_op <- self_report(20004, 20010, SR_OP, 0.5)
row <- function(id) which(eid == id)
sr_nc[row(EDGE$sr_year_minus1), c("20002-0.0", "20008-0.0") := list(1065L, -1)]
sr_nc[row(EDGE$sr_year_minus3), c("20002-0.0", "20008-0.0") := list(1111L, -3)]
sr_nc[row(EDGE$sr_year_missing), c("20002-0.0", "20008-0.0") := list(1220L, NA)]
sr_nc[row(EDGE$sr_instance2), c("20002-2.0", "20008-2.0") := list(1074L, 2012.5)]
sr_op[row(EDGE$op_year_minus1), c("20004-0.0", "20010-0.0") := list(1069L, -1)]

# Cancer registry: 5 instances of 40005 (date) and 40006 (ICD-10)
cancer <- list()
for (i in 0:4) {
  present <- runif(N) < 0.12 / (i + 1)
  cancer[[paste0("40005-", i, ".0")]] <- ifelse(present, format(rand_date(N, "1990-01-01", "2020-12-31")), NA)
  cancer[[paste0("40006-", i, ".0")]] <- ifelse(present, pick(CANCER, N), "")
}
cancer <- as.data.table(cancer)
cancer[row(EDGE$cancer_5char), c("40005-0.0", "40006-0.0") := list("2011-04-02", "C5091")]
cancer[row(EDGE$cancer_no_code), c("40005-0.0", "40006-0.0") := list("2009-08-17", "")]

main <- cbind(main, sr_nc, sr_op, cancer)
# Order columns as UKB does: all 20002 columns, then all 20004, 20008, ...
setcolorder(main, c(names(main)[1:14], sort(names(main)[-(1:14)])))

part1_cols <- c("eid", "31-0.0", "34-0.0", "52-0.0", grep("^53-", names(main), value = TRUE),
                "22001-0.0", "22005-0.0", "190-0.0", "21003-0.0", "50-0.0", "4041-0.0")
part2_cols <- c("eid", setdiff(names(main), part1_cols))
part1 <- main[, ..part1_cols]
part2 <- main[eid != EDGE$not_in_part2, ..part2_cols]

# csv layout (31-0.0), as from ukbconv csv. Plain text.
fwrite(part1, file.path(out, "main_csv", "ukb_part1.csv"), na = "")
fwrite(part2, file.path(out, "main_csv", "ukb_part2.csv"), na = "")
writeLines("not a data file: excluded by data_name_pattern", file.path(out, "main_csv", "README.txt"))
# A file repeating a column already in part1, for the duplicate-column warning
fwrite(part1[, .(eid, `31-0.0` = 1L - `31-0.0`)], file.path(out, "dup_31.csv"), na = "")

# R layout (f.31.0.0), as on ALICE: one comma-delimited *_edit.tab.gz with
# first column eid, one tab-delimited .tab.gz with first column f.eid and
# quoted strings (40006 codes quoted, "" for empty).
to_r <- function(x) sub("^([0-9]+)-([0-9]+)\\.([0-9]+)$", "f.\\1.\\2.\\3", x)
p1r <- copy(part1); setnames(p1r, to_r(names(p1r)))
# f.3140 (pregnancy) is not in the field list, but the R-format pattern
# "f.31." matches it: recorded by the tests, not treated as a bug yet
p1r[, f.3140.0.0 := ifelse(`f.31.0.0` %in% 0L, sample(0:1, .N, TRUE), NA)]
fwrite(p1r, file.path(out, "main_r", "ukb_a_edit.tab.gz"), na = "NA")
p2r <- copy(part2); setnames(p2r, to_r(names(p2r))); setnames(p2r, "eid", "f.eid")
fwrite(p2r, file.path(out, "main_r", "ukb_b.tab.gz"), sep = "\t", na = "NA", quote = TRUE)

fwrite(data.table(c(EDGE$excluded_1, EDGE$excluded_2)), file.path(out, "exclusions.txt"), col.names = FALSE)

# GP clinical (gp_clinical) ----------------------------------------------------

gp_people <- c(eid[runif(N) < 0.75], unlist(EDGE[c("gp_placeholders", "gp_no_date", "gp_latin1")]), 3999999L)
gp_people <- unique(gp_people)  # 3999999 is in GP data but not in the main dataset (as on ALICE)
n_rows <- sample(1:40, length(gp_people), TRUE)
gpc <- data.table(eid = rep(gp_people, n_rows))
gpc[, data_provider := rep(sample(1:4, length(gp_people), TRUE), n_rows)]
gpc[, event_dt := dmy_text(rand_date(.N, "1965-01-01", "2017-06-30"))]
v2 <- runif(nrow(gpc)) < 0.3  # one code system per row, never both
gpc[, read_2 := ifelse(v2, pick(READ2, .N), "")]
gpc[, read_3 := ifelse(!v2, pick(CTV3, .N), "")]
has_val <- runif(nrow(gpc)) < 0.15
gpc[, value1 := ifelse(has_val, format(round(rnorm(.N, 5, 1.5), 3), nsmall = 3), "")]
gpc[, value2 := ifelse(has_val & runif(.N) < 0.2, format(round(rnorm(.N, 80, 10), 2)), "")]
gpc[, value3 := ifelse(has_val & runif(.N) < 0.3, pick(c("MEA000", "MEA082", "mmol/L", "%"), .N), "")]
ph <- which(gpc$eid == EDGE$gp_placeholders)[1:4]
gpc[ph, event_dt := c("01/01/1901", "02/02/1902", "03/03/1903", "07/07/2037")]
gpc[which(gpc$eid == EDGE$gp_no_date)[1:2], event_dt := ""]
lat <- which(gpc$eid == EDGE$gp_latin1)[1]
gpc[lat, c("value1", "value3") := list("45.000", "LATIN1_MICRO_mol/L")]

# Write as tab-delimited gzip, then swap the marker for the Latin-1 byte 0xB5
write_gz_bytes <- function(dt, path, marker = NULL, bytes = NULL) {
  tmp <- tempfile(fileext = ".txt")
  fwrite(dt, tmp, sep = "\t", na = "", quote = FALSE)
  raw <- readBin(tmp, "raw", file.size(tmp))
  if (!is.null(marker)) {
    txt <- rawToChar(raw)
    parts <- strsplit(txt, marker, fixed = TRUE)[[1]]
    raw <- unlist(lapply(seq_along(parts), function(i) c(charToRaw(parts[i]), if (i < length(parts)) bytes)))
  }
  con <- gzfile(path, "wb"); writeBin(raw, con); close(con)
}
write_gz_bytes(gpc, file.path(out, "gp_clinical.txt.gz"), "LATIN1_MICRO_", as.raw(0xB5))

# GP prescriptions (gp_scripts) ------------------------------------------------

gpp_people <- sample(gp_people, round(length(gp_people) * 0.9))
n_rows <- sample(1:30, length(gpp_people), TRUE)
gpp <- data.table(eid = rep(gpp_people, n_rows))
gpp[, data_provider := rep(sample(1:4, length(gpp_people), TRUE), n_rows)]
gpp[, issue_date := dmy_text(rand_date(.N, "1990-01-01", "2017-06-30"))]
drugs <- data.table(
  read_2   = c("bd3j.", "", "", "di2..", "", ""),
  bnf_code = c("02.12.00.00.00", "04.03.03.00.00", "0212000AAAAAAAA", "", "03.01.01.01.00", ""),
  dmd_code = c("", "", "321711000001101", "", "3245911000001107", "100000000000000001"),
  drug_name = c("Simvastatin 40mg tablets", "Sertraline 50mg tablets", "Atorvastatin 20mg tablets",
                "Amoxicillin 500mg capsules", "Salbutamol 100micrograms inhaler", "Paracetamol 500mg tablets"),
  quantity = c("28 tablet", "28", "28 tablets - 20 mg", "21 capsule", "1 inhaler", "100 tablet")
)
gpp <- cbind(gpp, drugs[sample.int(nrow(drugs), nrow(gpp), TRUE)])
gpp[sample.int(.N, 3), issue_date := "07/07/2037"]
write_gz_bytes(gpp, file.path(out, "gp_scripts.txt.gz"))

# HES (hesin, hesin_diag, hesin_oper) -------------------------------------------

HESIN_COLS <- c("eid", "ins_index", "dsource", "source", "epistart", "epiend", "epidur", "bedyear", "epistat",
                "epitype", "epiorder", "spell_index", "spell_seq", "spelbgin", "spelend", "speldur", "pctcode",
                "gpprpct", "category", "elecdate", "elecdur", "admidate", "admimeth_uni", "admimeth",
                "admisorc_uni", "admisorc", "firstreg", "classpat_uni", "classpat", "intmanag_uni", "intmanag",
                "mainspef_uni", "mainspef", "tretspef_uni", "tretspef", "operstat", "disdate", "dismeth_uni",
                "dismeth", "disdest_uni", "disdest", "carersi")
hes_people <- unique(c(eid[runif(N) < 0.85], unlist(EDGE[grep("^hes_", names(EDGE))])))
n_ep <- sample(1:12, length(hes_people), TRUE)
hesin <- data.table(eid = rep(hes_people, n_ep))
hesin[, ins_index := seq_len(.N) - 1L, by = eid]
start <- rand_date(nrow(hesin), "1997-04-01", "2021-03-31")
icd9_ep <- hesin$eid == EDGE$hes_icd9 & hesin$ins_index == 0L
start[icd9_ep] <- as.Date("1993-06-14")
hesin[, dsource := ifelse(icd9_ep, "SMR", "HES")]
hesin[, source := ifelse(icd9_ep, 4L, 6L)]
hesin[, epistart := dmy_text(start)]
hesin[, epiend := dmy_text(start + sample(0:10, .N, TRUE))]
hesin[, admidate := dmy_text(start - sample(c(0L, 0L, 0L, 1L, 3L), .N, TRUE))]
hesin[, disdate := epiend]
for (cl in setdiff(HESIN_COLS, names(hesin))) set(hesin, j = cl, value = "")
setcolorder(hesin, HESIN_COLS)
hesin[eid == EDGE$hes_admidate_only & ins_index == 0L, epistart := ""]
hesin[eid == EDGE$hes_no_dates & ins_index == 0L, c("epistart", "admidate") := list("", "")]

diag <- hesin[, .(eid, ins_index, n = sample(1:5, .N, TRUE))][, .(arr_index = seq_len(n) - 1L), by = .(eid, ins_index)]
diag[, level := ifelse(arr_index == 0L, 1L, 2L)]
diag[level == 2L & runif(.N) < 0.08, level := 3L]
is9 <- diag$eid == EDGE$hes_icd9 & diag$ins_index == 0L
diag[, diag_icd9 := ifelse(is9, pick(ICD9, .N), "")]
diag[, diag_icd9_nb := ""]
diag[, diag_icd10 := ifelse(is9, "", ifelse(level == 3L, pick(ICD10_EXT, .N), pick(ICD10, .N)))]
diag[, diag_icd10_nb := ""]
diag[is9 & arr_index == 0L, diag_icd9 := "E88800"]  # six characters: truncated to 5
first10 <- which(diag$eid == EDGE$hes_icd10_5char & diag$level == 1L)[1]
diag[first10, diag_icd10 := "S0600"]
diag <- rbind(diag, data.table(eid = EDGE$hes_orphan_diag, arr_index = 0L, level = 1L, ins_index = 99L,
                               diag_icd9 = "", diag_icd9_nb = "", diag_icd10 = "K359", diag_icd10_nb = ""))
setcolorder(diag, c("eid", "ins_index", "arr_index", "level", "diag_icd9", "diag_icd9_nb", "diag_icd10", "diag_icd10_nb"))
write_gz_bytes(hesin, file.path(out, "hesin.txt.gz"))
write_gz_bytes(diag, file.path(out, "hesin_diag.txt.gz"))

oper <- hesin[runif(.N) < 0.4, .(eid, ins_index, epistart)]
oper <- oper[, .(arr_index = seq_len(sample(1:3, 1)) - 1L), by = .(eid, ins_index, epistart)]
oper[, level := ifelse(arr_index == 0L, 1L, 2L)]
oper[, opdate := epistart]
old <- runif(nrow(oper)) < 0.05  # OPCS-3 only: no oper4 code, so not used
oper[, oper3 := ifelse(old, pick(OPCS3, .N), "")]
oper[, oper3_nb := ""]
oper[, oper4 := ifelse(old, "", pick(OPCS4, .N))]
oper[, oper4_nb := ""]
oper[, posopdur := ""]
oper[, preopdur := ""]
oper[, epistart := NULL]
write_gz_bytes(oper, file.path(out, "hesin_oper.txt.gz"))

# Death (death, death_cause) ----------------------------------------------------

dead <- unique(c(eid[runif(N) < 0.08], EDGE$death_two_same, EDGE$death_two_diff))
death <- data.table(eid = dead, ins_index = 0L, dsource = "E/W", source = 1L,
                    date_of_death = dmy_text(rand_date(length(dead), "2008-01-01", "2021-12-31")))
same <- death[eid == EDGE$death_two_same]
differ <- death[eid == EDGE$death_two_diff]
death <- rbind(death,
               same[, .(eid, ins_index = 1L, dsource = "SCOT", source = 2L, date_of_death)],
               differ[, .(eid, ins_index = 1L, dsource = "SCOT", source = 2L, date_of_death = "01/01/2020")])
cause <- death[, .(arr_index = seq_len(sample(1:4, 1)) - 1L), by = .(eid, ins_index)]
cause[, level := ifelse(arr_index == 0L, 1L, 2L)]
cause[, cause_icd10 := pick(ICD10, .N)]
setcolorder(cause, c("eid", "ins_index", "arr_index", "level", "cause_icd10"))
write_gz_bytes(death, file.path(out, "death.txt.gz"))
write_gz_bytes(cause, file.path(out, "death_cause.txt.gz"))

# KING relatedness (space-delimited .dat, as UKB supplies it) -------------------

pairs <- data.table(ID1 = sample(eid[30:N], 30), ID2 = sample(eid[30:N], 30))[ID1 != ID2]
pairs[, Kinship := c(0.05, 0.07, 0.08, 0.09, 0.12, 0.2, 0.24, 0.26, 0.4, 0.49,
                     round(runif(.N - 10, 0.0442, 0.3), 4))]
pairs[, HetHet := round(runif(.N, 0.03, 0.08), 3)]
pairs[, IBS0 := round(runif(.N, 0, 0.016), 4)]
extra <- data.table(
  ID1 = c(EDGE$no_genetic_sex, 3999998L, EDGE$excluded_1),
  ID2 = c(eid[40], eid[41], eid[42]),
  HetHet = 0.05, IBS0 = 0.002, Kinship = c(0.25, 0.25, 0.25)
)  # partner with no call rate; ID not in main dataset; excluded participant
king <- rbind(pairs[, .(ID1, ID2, HetHet, IBS0, Kinship)], extra)
fwrite(king, file.path(out, "king.dat"), sep = " ")

# Record which participant carries which edge case
fwrite(data.table(edge_case = names(EDGE), eid = unlist(EDGE)), file.path(out, "edge_cases.tsv"), sep = "\t")

cat("Fixtures written to", out, "\n")
for (f in list.files(out, recursive = TRUE)) cat(sprintf("  %-28s %8d bytes\n", f, file.size(file.path(out, f))))
