# Characterisation tests for data_preparation_R(): they record what the
# function does now, including behaviour that may later be judged wrong. A
# failure means the output changed; check whether the change was intended
# before updating a snapshot.

skip_if_not_installed("R.utils")  # fread() needs it to read .gz files

out_dir <- tempfile("data_prep_")
dir.create(out_dir)
min_data <- file.path(out_dir, "minimum_tab_data.tsv")
quietly_collect_warnings(
  minimum_data_R(data_folder = fixture("main_csv"), data_files = NULL, r_format = FALSE,
                 data_field_ID = "fields-minimum.txt", data_name_pattern = "csv$",
                 N_cores = NULL, save_loc = min_data, exclusions = NULL)
)
prep_warnings <- quietly_collect_warnings(
  data_preparation_R(min_data = min_data,
                     GPC = fixture("gp_clinical.txt.gz"),
                     GPP = fixture("gp_scripts.txt.gz"),
                     hesin_diag = fixture("hesin_diag.txt.gz"),
                     HESIN = fixture("hesin.txt.gz"),
                     hesin_oper = fixture("hesin_oper.txt.gz"),
                     death_cause = fixture("death_cause.txt.gz"),
                     death = fixture("death.txt.gz"),
                     exclusions = fixture("exclusions.txt"),
                     king_coef = fixture("king.dat"),
                     save_location = out_dir)
)
out <- function(name) file.path(out_dir, name)
read_out <- function(name, ...) data.table::fread(out(name), ...)

health <- read_out("health_records.txt.gz", colClasses = list(character = "code"))
main <- data.table::fread(fixture("main_csv", "ukb_part1.csv"))
excluded <- c(edge("excluded_1"), edge("excluded_2"))

# Snapshots ----------------------------------------------------------------

OUTPUTS <- c("combined_sex", "control_exclusions", "control_populations", "DOB", "related_callrate",
             "GP_C_edit.txt.gz", "GP_C_ID.txt.gz", "GP_P_edit.txt.gz", "health_records.txt.gz")

test_that("writes the expected set of files", {
  expect_setequal(setdiff(list.files(out_dir), basename(min_data)), OUTPUTS)
})

for (name in OUTPUTS) {
  local({
    nm <- name
    test_that(paste("output matches snapshot:", nm), {
      expect_snapshot_file(normalised_copy(out(nm)), paste0(sub("\\.txt\\.gz$", "", nm), ".tsv"))
    })
  })
}

test_that("raises no warnings on correctly named UKB inputs, apart from deprecations", {
  # The many `.data$` uses inside select() are deprecated in tidyselect 1.2;
  # testthat shows each one. Replacing them is Phase 2 work.
  other <- prep_warnings[!grepl("Use of .data in tidyselect expressions was deprecated", prep_warnings, fixed = TRUE)]
  expect_length(other, 0)
})

# Exclusions -----------------------------------------------------------------

test_that("excluded participants are absent from every participant-level output", {
  for (nm in c("combined_sex", "control_populations", "GP_C_edit.txt.gz", "GP_C_ID.txt.gz", "GP_P_edit.txt.gz")) {
    expect_false(any(excluded %in% read_out(nm)$eid), label = nm)
  }
  expect_false(any(excluded %in% health$eid))
  rel <- read_out("related_callrate")
  expect_false(any(excluded %in% c(rel$ID1, rel$ID2)))
})

test_that("DOB and control_exclusions also leave out excluded participants", {
  # Both are built from the main dataset after exclusions are applied on reading.
  expect_false(any(excluded %in% read_out("DOB")$eid))
  expect_false(any(excluded %in% read_out("control_exclusions")$eid))
})

# Sex, loss to follow-up, DOB ---------------------------------------------------

test_that("combined_sex uses genetic sex, falls back to reported sex, drops people with neither", {
  sx <- read_out("combined_sex")
  expect_equal(sx$sex[sx$eid == edge("no_genetic_sex")], main$`31-0.0`[main$eid == edge("no_genetic_sex")])
  expect_false(edge("no_sex_at_all") %in% sx$eid)
  expect_equal(sx$sex[sx$eid == edge("sex_mismatch")], 0L)  # 22001 = 0, 31 = 1
})

test_that("control_exclusions lists 190 values other than 1 (death)", {
  ce <- read_out("control_exclusions")
  expect_true(edge("lost_withdrew") %in% ce$eid)
  expect_false(edge("lost_died") %in% ce$eid)
  expect_setequal(ce$eid, main$eid[!is.na(main$`190-0.0`) & main$`190-0.0` != 1 & !main$eid %in% excluded])
})

test_that("DOB is the 15th of the birth month", {
  dob <- read_out("DOB")
  m <- merge(dob, main[, .(eid, y = `34-0.0`, mo = `52-0.0`)], by = "eid")
  expect_equal(as.Date(m$DOB), as.Date(sprintf("%d-%02d-15", m$y, m$mo)))
})

test_that("control_populations: everyone with a sex is all_pop, GP participants are primary_care_pop", {
  cp <- read_out("control_populations")
  gp_ids <- read_out("GP_C_ID.txt.gz")$eid
  expect_setequal(cp$eid[cp$primary_care_pop %in% 1], gp_ids)
  expect_setequal(cp$eid[cp$all_pop %in% 1], read_out("combined_sex")$eid)
  # 3999999 has GP records but is not in the main dataset
  expect_true(3999999L %in% cp$eid)
  expect_true(is.na(cp$all_pop[cp$eid == 3999999L]))
})

# Kinship ------------------------------------------------------------------------

test_that("related_callrate keeps pairs with Kinship >= 0.0884 and flags the pair member with lower missingness", {
  rel <- read_out("related_callrate")
  expect_true(all(rel$Kinship >= 0.0884))
  king <- data.table::fread(fixture("king.dat"))
  expect_equal(nrow(rel), sum(king$Kinship >= 0.0884 & !king$ID1 %in% excluded & !king$ID2 %in% excluded))
  ok <- !is.na(rel$missingness_ID1) & !is.na(rel$missingness_ID2)
  expect_equal(rel$lower_missing[ok], ifelse(rel$missingness_ID1[ok] < rel$missingness_ID2[ok], 1L, 2L))
})

test_that("current behaviour: a pair with a missing call rate gets lower_missing NA", {
  rel <- read_out("related_callrate")
  expect_true(any(is.na(rel$missingness_ID1) | is.na(rel$missingness_ID2)))
  expect_true(all(is.na(rel$lower_missing[is.na(rel$missingness_ID1) | is.na(rel$missingness_ID2)])))
})

# health_records ---------------------------------------------------------------------

test_that("current behaviour: health_records contains one all-NA row", {
  # Left over from the data.frame(remove = NA) the function starts from.
  expect_equal(sum(is.na(health$eid)), 1)
  expect_true(all(is.na(unlist(health[is.na(eid)]))))
})

test_that("health_records has the expected sources", {
  expect_setequal(stats::na.omit(unique(health$source)),
                  c("SR", "SROP", "cancer", "V2", "V3", "ICD10_1", "ICD10_2", "ICD10_3",
                    "ICD9_1", "ICD9_2", "OPCS", "MD"))
})

visit0 <- function(id) as.Date(main$`53-0.0`[main$eid == id])

test_that("self-report: years of -1, -3 or missing fall back to the assessment date", {
  for (nm in c("sr_year_minus1", "sr_year_minus3", "sr_year_missing")) {
    id <- edge(nm)
    rec <- health[eid == id & source == "SR"]
    expect_true(visit0(id) %in% as.Date(rec$date), label = nm)
  }
  rec <- health[eid == edge("op_year_minus1") & source == "SROP" & code == "1069"]
  expect_true(visit0(edge("op_year_minus1")) %in% as.Date(rec$date))
})

test_that("self-report: decimal years become dates, at the instance they were reported", {
  rec <- health[eid == edge("sr_instance2") & source == "SR" & code == "1074"]
  expected <- lubridate::as_date(lubridate::round_date(lubridate::date_decimal(2012.5), unit = "day"))
  expect_true(expected %in% as.Date(rec$date))
})

test_that("cancer registry: codes over 4 characters are cut to 4; dates without a code are dropped", {
  rec <- health[eid == edge("cancer_5char") & source == "cancer"]
  expect_true("C509" %in% rec$code)
  expect_false("C5091" %in% health$code)
  expect_false(as.Date("2009-08-17") %in% as.Date(health[eid == edge("cancer_no_code") & source == "cancer"]$date))
})

test_that("GP: rows with an empty event date are dropped from health_records but kept in GP_C_edit", {
  id <- edge("gp_no_date")
  gpc <- read_out("GP_C_edit.txt.gz")
  expect_equal(sum(gpc$eid == id & is.na(gpc$event_dt)), 2)
  raw_rows <- data.table::fread(fixture("gp_clinical.txt.gz"))[eid == id]
  expect_equal(nrow(health[eid == id & source %in% c("V2", "V3")]), nrow(raw_rows) - 2)
})

test_that("current behaviour: GP placeholder dates are kept as real dates", {
  # UKB uses 1901-01-01, 1902-02-02, 1903-03-03 and 2037-07-07 as placeholders.
  dates <- as.Date(health[eid == edge("gp_placeholders") & source %in% c("V2", "V3")]$date)
  expect_true(all(as.Date(c("1901-01-01", "1902-02-02", "1903-03-03", "2037-07-07")) %in% dates))
})

test_that("GP: a Latin-1 byte in a value column passes through without error", {
  gpc <- read_out("GP_C_edit.txt.gz", encoding = "Latin-1")
  v3 <- gpc$value3[gpc$eid == edge("gp_latin1")]
  expect_true(any(grepl("mol/L", v3, useBytes = TRUE)))
})

test_that("GP prescriptions: dates become yyyy-mm-dd and long dm+d codes keep every digit", {
  skip_if_not_installed("bit64")  # without bit64, fread reads 18-digit codes as doubles
  gpp <- read_out("GP_P_edit.txt.gz", colClasses = "character")
  expect_true(all(grepl("^\\d{4}-\\d{2}-\\d{2}$", gpp$issue_date)))
  expect_true("100000000000000001" %in% gpp$dmd_code)
})

test_that("HES: epistart is used, then admidate; episodes with neither are dropped", {
  hesin <- data.table::fread(fixture("hesin.txt.gz"), colClasses = "character")
  ep <- hesin[eid == as.character(edge("hes_admidate_only")) & ins_index == "0"]
  rec <- health[eid == edge("hes_admidate_only") & grouping_variable == 0 & grepl("^ICD", source)]
  expect_true(nrow(rec) > 0)
  expect_true(all(as.Date(rec$date) == lubridate::dmy(ep$admidate)))
  expect_equal(nrow(health[eid == edge("hes_no_dates") & grouping_variable == 0 & grepl("^ICD", source)]), 0)
})

test_that("HES: diagnoses with no matching episode are dropped", {
  expect_equal(nrow(health[eid == edge("hes_orphan_diag") & grouping_variable == 99]), 0)
})

test_that("HES: ICD-10 codes are cut to 4 characters and ICD-9 codes to 5", {
  expect_true("S060" %in% health[eid == edge("hes_icd10_5char") & source == "ICD10_1"]$code)
  expect_false("S0600" %in% health$code)
  icd9 <- health[eid == edge("hes_icd9") & startsWith(source, "ICD9")]
  expect_true("E8880" %in% icd9$code)
  expect_true(all(as.Date(icd9$date) == as.Date("1993-06-14")))
})

test_that("HES operations: OPCS-4 codes are used, never OPCS-3 codes", {
  ops <- health[source == "OPCS"]
  oper <- data.table::fread(fixture("hesin_oper.txt.gz"), colClasses = "character")
  expect_setequal(setdiff(unique(ops$code), ""), unique(oper$oper4[oper$oper4 != ""]))
  expect_false(any(oper$oper3[oper$oper3 != ""] %in% ops$code))
})

test_that("current behaviour: OPCS-3-only rows give OPCS records with an empty code", {
  # hesin_oper is read without na.strings = "", so an empty oper4 is "" not
  # NA, and drop_na(code) keeps it. Real UKB has about 20,000 such rows.
  ops <- health[source == "OPCS"]
  oper <- data.table::fread(fixture("hesin_oper.txt.gz"), colClasses = "character")
  oper <- oper[!eid %in% as.character(excluded)]
  expect_equal(sum(ops$code == ""), sum(oper$oper4 == ""))
})

test_that("death: people with two different dates of death are dropped; same-date duplicates are kept", {
  expect_equal(nrow(health[eid == edge("death_two_diff") & source == "MD"]), 0)
  same <- health[eid == edge("death_two_same") & source == "MD"]
  expect_gt(nrow(same), 0)
  expect_length(unique(same$date), 1)
})
