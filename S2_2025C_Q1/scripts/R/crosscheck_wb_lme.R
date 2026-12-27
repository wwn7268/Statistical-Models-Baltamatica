options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(nlme))

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_arg) != 1L) stop("Run this script with Rscript.")
script_file <- normalizePath(gsub("~+~", " ", sub("^--file=", "", file_arg), fixed = TRUE), winslash = "/")
root <- dirname(dirname(dirname(script_file)))
data_file <- file.path(root, "deidentified_data", "analysis_draw_level_deidentified.tsv")
result_dir <- Sys.getenv("V5_CHECK_DIR", unset = file.path(dirname(root), "reproduction_output", "crosschecks"))
dir.create(result_dir, showWarnings = FALSE, recursive = TRUE)
if (startsWith(paste0(normalizePath(result_dir, winslash = "/"), "/"), paste0(root, "/"))) {
  stop("Choose an output directory outside S2_2025C_Q1.")
}
d <- read.delim(data_file, check.names = FALSE, fileEncoding = "UTF-8-BOM")
stopifnot(nrow(d) == 1020L, length(unique(d$patient_id)) == 267L)
d$patient_factor <- factor(d$patient_id)

control <- lmeControl(
  opt = "optim",
  maxIter = 1000,
  msMaxIter = 2000,
  tolerance = 1e-9,
  msVerbose = FALSE,
  returnObject = FALSE
)
fixed_formula <- Y ~ Week_within + I(Week_within^2) + Week_between + BMI_c

fit_one <- function(random_formula, method) {
  lme(
    fixed_formula,
    random = random_formula,
    data = d,
    method = method,
    control = control
  )
}

specs <- list(
  list(model = "WB_M3_RI_WB2", random = ~ 1 | patient_factor, method = "ML"),
  list(model = "WB_M4_RS_WB2", random = ~ Week_within | patient_factor, method = "ML"),
  list(model = "WB_M3_RI_WB2", random = ~ 1 | patient_factor, method = "REML"),
  list(model = "WB_M4_RS_WB2", random = ~ Week_within | patient_factor, method = "REML")
)

term_map <- c(
  "(Intercept)" = "Intercept",
  "Week_within" = "Week_within",
  "I(Week_within^2)" = "Week_within2",
  "Week_between" = "Week_between",
  "BMI_c" = "BMI_c"
)

statistics <- list()
coefficients <- list()
for (i in seq_along(specs)) {
  s <- specs[[i]]
  fit <- fit_one(s$random, s$method)
  random_cov <- as.matrix(getVarCov(fit, type = "random.effects"))
  statistics[[i]] <- data.frame(
    model = s$model,
    engine = "R_nlme",
    engine_version = as.character(packageVersion("nlme")),
    fit_method = s$method,
    converged = TRUE,
    n_records = nobs(fit),
    logLik = as.numeric(logLik(fit)),
    AIC = AIC(fit),
    BIC = BIC(fit),
    residual_variance = sigma(fit)^2,
    random_intercept_variance = random_cov[1, 1],
    random_intercept_Week_within_covariance = if (nrow(random_cov) > 1) random_cov[1, 2] else NA_real_,
    random_Week_within_slope_variance = if (nrow(random_cov) > 1) random_cov[2, 2] else NA_real_,
    check.names = FALSE
  )
  tt <- summary(fit)$tTable
  coefficients[[i]] <- data.frame(
    model = s$model,
    engine = "R_nlme",
    fit_method = s$method,
    term = unname(term_map[rownames(tt)]),
    estimate = tt[, "Value"],
    SE = tt[, "Std.Error"],
    row.names = NULL,
    check.names = FALSE
  )
}

ref <- read.delim(file.path(root, "results", "final_WB_M4_REML_fixed_effects.tsv"))
stopifnot(identical(coefficients[[4]]$term, ref$term),
          max(abs(coefficients[[4]]$estimate - ref$estimate)) < 1e-4)
write.table(
  do.call(rbind, statistics),
  file.path(result_dir, "r_wb_model_statistics.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE,
  na = "NA"
)
write.table(
  do.call(rbind, coefficients),
  file.path(result_dir, "r_wb_fixed_effects.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE,
  na = "NA"
)
write.table(
  data.frame(
    item = c("R", "platform", "nlme", "data_file"),
    value = c(R.version.string, R.version$platform, as.character(packageVersion("nlme")), data_file)
  ),
  file.path(result_dir, "r_wb_environment.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("R_WB_CROSSCHECK_PASS\n")
