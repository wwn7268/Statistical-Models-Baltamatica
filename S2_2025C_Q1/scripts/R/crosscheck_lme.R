# Compatibility entry point for the V5 within-between model.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_arg) != 1L) stop("Run this script with Rscript.")
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", file_arg), fixed = TRUE), winslash = "/"))
message("Running V5 crosscheck_wb_lme.R. See S2_2025C_Q1/README.md.")
source(file.path(here, "crosscheck_wb_lme.R"), encoding = "UTF-8")
