#!/usr/bin/env Rscript
# profile_worked_example.R
#
# Runs profile_inputs.R on inst/extdata/worked_example, so its output can be
# compared file by file with the profile of the real data.
#
#   Rscript tools/profiling/profile_worked_example.R [output_dir]
#
# output_dir defaults to profile_out_worked_example in the current folder.
# The worked example has no GPP or hesin_oper file; its main dataset uses the
# csv layout (31-0.0), so r_format is FALSE.

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE))))
repo <- normalizePath(file.path(script_dir, "..", ".."))
we <- file.path(repo, "inst", "extdata", "worked_example")
out <- commandArgs(trailingOnly = TRUE)

CONFIG_OVERRIDE <- list(
  dataset      = "worked_example",
  output_dir   = if (length(out)) out[1] else "profile_out_worked_example",
  main_dir     = NULL,
  main_pattern = NULL,
  main_files   = file.path(we, "ukb_data.csv.gz"),
  r_format     = FALSE,
  field_list   = file.path(repo, "inst", "extdata", "fields-minimum.txt.gz"),
  GPC          = file.path(we, "GPC.csv.gz"),
  GPP          = NULL,
  HESIN        = file.path(we, "hesin.csv.gz"),
  hesin_diag   = file.path(we, "HES_Diag.csv.gz"),
  hesin_oper   = NULL,
  death_cause  = file.path(we, "death.csv.gz"),
  death        = file.path(we, "death_date.csv.gz"),
  king_coef    = file.path(we, "KING_coef.csv.gz")
)

source(file.path(script_dir, "profile_inputs.R"))
