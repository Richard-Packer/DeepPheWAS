# Helpers for tests that use the synthetic UKB fixtures in fixtures/ukb/
# (built by fixtures/make_fixtures.R).

fixture <- function(...) testthat::test_path("fixtures", "ukb", ...)

# eid of a named edge case (see fixtures/ukb/edge_cases.tsv)
edge <- local({
  tab <- NULL
  function(name) {
    if (is.null(tab)) tab <<- data.table::fread(fixture("edge_cases.tsv"))
    id <- tab$eid[tab$edge_case == name]
    if (length(id) != 1) stop("unknown edge case: ", name)
    id
  }
})

# Reads an output table as text and sorts it on every column, so snapshots do
# not depend on row order or on type guessing. Returns the path of a .tsv copy
# that expect_snapshot_file() can compare.
normalised_copy <- function(path, header = TRUE) {
  dt <- data.table::fread(path, colClasses = "character", na.strings = c("", "NA"), header = header)
  data.table::setorderv(dt, names(dt), na.last = TRUE)
  out <- tempfile(fileext = ".tsv")
  data.table::fwrite(dt, out, sep = "\t", na = "NA", quote = FALSE)
  out
}

# Runs a function with its messages and warnings captured, so expected
# warnings (wrong column names, failed date parses) do not clutter test output.
# Returns the warning messages.
quietly_collect_warnings <- function(expr) {
  warnings <- character()
  withCallingHandlers(
    expr,
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) invokeRestart("muffleMessage")
  )
  warnings
}
