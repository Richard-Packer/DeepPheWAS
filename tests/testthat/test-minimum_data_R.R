# Characterisation tests for minimum_data_R(): they record what the function
# does now, including behaviour that may later be judged wrong. A failure
# means the output changed; check whether the change was intended before
# updating a snapshot.

skip_if_not_installed("R.utils")  # fread() needs it to read .gz files

run_min <- function(data_folder = NULL, data_files = NULL, r_format = FALSE,
                    pattern = NULL, exclusions = NULL) {
  out <- tempfile(fileext = ".tsv")
  warns <- quietly_collect_warnings(
    minimum_data_R(data_folder = data_folder, data_files = data_files, r_format = r_format,
                   data_field_ID = "fields-minimum.txt", data_name_pattern = pattern,
                   N_cores = NULL, save_loc = out, exclusions = exclusions)
  )
  list(path = out, data = data.table::fread(out), warnings = warns)
}

csv <- run_min(data_folder = fixture("main_csv"), pattern = "csv$")
rfm <- run_min(data_folder = fixture("main_r"), r_format = TRUE)

test_that("csv layout: output matches snapshot", {
  expect_snapshot_file(normalised_copy(csv$path), "minimum_data_csv.tsv")
})

test_that("csv layout: keeps listed fields only and joins the files on eid", {
  expect_equal(nrow(csv$data), 300)
  expect_equal(names(csv$data)[1], "eid")
  expect_false("4041-0.0" %in% names(csv$data))  # field not in the default list
  expect_true(all(c("31-0.0", "53-3.0", "20002-3.3", "20010-0.0", "40006-4.0") %in% names(csv$data)))
  expect_length(csv$warnings, 0)
})

test_that("csv layout: a participant missing from one file gets NA for that file's fields", {
  row <- csv$data[csv$data$eid == edge("not_in_part2"), ]
  expect_false(is.na(row[["31-0.0"]]))
  expect_true(is.na(row[["20002-0.0"]]))
})

test_that("R layout gives the same data as the csv layout, with column names converted", {
  expect_equal(nrow(rfm$data), 300)
  expect_false(any(startsWith(names(rfm$data), "f.")))
  same <- rfm$data[, names(csv$data), with = FALSE]
  data.table::setkey(same, eid)
  expected <- data.table::copy(csv$data)
  data.table::setkey(expected, eid)
  expect_equal(same, expected, ignore_attr = TRUE)
})

test_that("R layout: pattern 'f.31.' also matches field 3140, which is not in the list", {
  # Current behaviour, recorded rather than judged: the R-format search
  # pattern is unanchored and its dots match any character.
  expect_true("3140-0.0" %in% names(rfm$data))
  expect_equal(setdiff(names(rfm$data), names(csv$data)), "3140-0.0")
})

test_that("exclusions are removed", {
  ex <- run_min(data_folder = fixture("main_csv"), pattern = "csv$", exclusions = fixture("exclusions.txt"))
  expect_equal(nrow(ex$data), 298)
  expect_false(any(c(edge("excluded_1"), edge("excluded_2")) %in% ex$data$eid))
})

test_that("a column in two files gives a warning and the last file's values are kept", {
  dup <- run_min(data_files = paste(fixture("main_csv", "ukb_part1.csv"), fixture("dup_31.csv"), sep = ","))
  expect_match(dup$warnings, "Data files contain duplicate columns", all = FALSE)
  part1 <- data.table::fread(fixture("main_csv", "ukb_part1.csv"))
  merged <- merge(dup$data[, .(eid, out = `31-0.0`)], part1[, .(eid, orig = `31-0.0`)], by = "eid")
  expect_equal(merged$out, 1L - merged$orig)  # dup_31.csv holds 1 - sex
})

test_that("without data_name_pattern every file in the folder is read, including non-data files", {
  # Current behaviour: README.txt is read as a table with no rows, and the
  # words of its first line become extra all-NA columns in the output.
  all_files <- run_min(data_folder = fixture("main_csv"))
  extra <- setdiff(names(all_files$data), names(csv$data))
  expect_equal(extra, c("a", "data", "file:", "excluded", "by", "data_name_pattern"))
  expect_true(all(is.na(all_files$data[, ..extra])))
})

test_that("bad arguments stop with an error", {
  expect_error(run_min(data_folder = fixture("no_such_folder")), "'data_folder' must be an active directory")
  expect_error(run_min(data_files = fixture("no_such_file.csv")), "must be files")
  expect_error(run_min(data_folder = fixture("main_csv"), pattern = "csv$", exclusions = fixture("none.txt")),
               "'exclusions' must be a readable file")
})
