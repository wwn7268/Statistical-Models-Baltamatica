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
d$week_band <- cut(
  d$Week,
  breaks = c(-Inf, 14, 18, 22, Inf),
  labels = c("<14", "14-<18", "18-<22", ">=22"),
  right = FALSE
)

# The original sensitivity analysis used optim. Its trial steps can trigger
# singular-precision warnings. Use nlme's default nlminb for a fresh check,
# or set V5_VARIANCE_OPT=optim to repeat the original optimizer.
optimizer <- match.arg(Sys.getenv("V5_VARIANCE_OPT", "nlminb"), c("nlminb", "optim"))
control <- lmeControl(
  opt = optimizer,
  maxIter = 1000,
  msMaxIter = 2000,
  tolerance = 1e-8,
  msVerbose = FALSE,
  returnObject = FALSE
)

fixed_formula <- Y ~ Week_within + I(Week_within^2) + Week_between + BMI_c

fit_homo <- lme(
  fixed_formula,
  random = ~ Week_within | patient_factor,
  data = d,
  method = "ML",
  control = control
)

fit_power <- lme(
  fixed_formula,
  random = ~ Week_within | patient_factor,
  weights = varPower(form = ~ fitted(.)),
  data = d,
  method = "ML",
  control = control
)

fit_band <- lme(
  fixed_formula,
  random = ~ Week_within | patient_factor,
  weights = varIdent(form = ~ 1 | week_band),
  data = d,
  method = "ML",
  control = control
)

jb_test <- function(x) {
  n <- length(x)
  s <- mean((x - mean(x))^3) / sd(x)^3
  k <- mean((x - mean(x))^4) / sd(x)^4
  stat <- n / 6 * (s^2 + (k - 3)^2 / 4)
  c(stat = stat, p = pchisq(stat, df = 2, lower.tail = FALSE))
}

bp_test <- function(residuals, design) {
  aux <- lm(I(residuals^2) ~ design)
  stat <- length(residuals) * summary(aux)$r.squared
  c(stat = stat, p = pchisq(stat, df = ncol(design), lower.tail = FALSE))
}

extract_model <- function(fit, model_name, variance_structure) {
  tt <- summary(fit)$tTable
  random_cov <- as.matrix(getVarCov(fit, type = "random.effects"))
  normalized_residual <- residuals(fit, type = "normalized")
  design <- cbind(
    Week_within = d$Week_within,
    Week_within2 = d$Week_within^2,
    Week_between = d$Week_between,
    BMI_c = d$BMI_c
  )
  jb <- jb_test(normalized_residual)
  bp <- bp_test(normalized_residual, design)
  variance_parameters <- coef(fit$modelStruct$varStruct, unconstrained = FALSE)
  variance_parameter_text <- if (length(variance_parameters) == 0) {
    "none"
  } else {
    paste(sprintf("%s=%.8g", names(variance_parameters), variance_parameters), collapse = ";")
  }
  row <- data.frame(
    model = model_name,
    engine = "R_nlme_sensitivity",
    fit_method = "ML",
    variance_structure = variance_structure,
    variance_parameters = variance_parameter_text,
    converged = TRUE,
    n_records = nobs(fit),
    logLik = as.numeric(logLik(fit)),
    AIC = AIC(fit),
    BIC = BIC(fit),
    random_intercept_variance = random_cov[1, 1],
    random_Week_within_slope_variance = random_cov[2, 2],
    random_intercept_Week_within_covariance = random_cov[1, 2],
    residual_scale_squared = sigma(fit)^2,
    normalized_residual_JB_stat = unname(jb["stat"]),
    normalized_residual_JB_p = unname(jb["p"]),
    normalized_residual_BP_stat = unname(bp["stat"]),
    normalized_residual_BP_p = unname(bp["p"]),
    check.names = FALSE
  )
  term_map <- c(
    "(Intercept)" = "Intercept",
    "Week_within" = "Week_within",
    "I(Week_within^2)" = "Week_within2",
    "Week_between" = "Week_between",
    "BMI_c" = "BMI_c"
  )
  fixed <- data.frame(
    model = model_name,
    variance_structure = variance_structure,
    term = unname(term_map[rownames(tt)]),
    estimate = tt[, "Value"],
    SE = tt[, "Std.Error"],
    DF = tt[, "DF"],
    t_stat = tt[, "t-value"],
    p_value = tt[, "p-value"],
    CI95_lower = tt[, "Value"] - qt(0.975, tt[, "DF"]) * tt[, "Std.Error"],
    CI95_upper = tt[, "Value"] + qt(0.975, tt[, "DF"]) * tt[, "Std.Error"],
    row.names = NULL,
    check.names = FALSE
  )
  list(statistics = row, fixed = fixed)
}

fits <- list(
  extract_model(fit_homo, "WB_M4_RS_WB2_homoscedastic", "homoscedastic"),
  extract_model(fit_power, "WB_M4_RS_WB2_varPower", "varPower_by_fitted"),
  extract_model(fit_band, "WB_M4_RS_WB2_varIdent_week", "varIdent_by_absolute_week_band")
)

statistics <- do.call(rbind, lapply(fits, `[[`, "statistics"))
fixed <- do.call(rbind, lapply(fits, `[[`, "fixed"))

ref <- read.delim(file.path(root, "results", "heteroscedasticity_sensitivity.tsv"))
stopifnot(identical(statistics$model, ref$model), max(abs(statistics$AIC - ref$AIC)) < 0.05)
write.table(
  statistics,
  file.path(result_dir, "heteroscedasticity_sensitivity.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE,
  na = "NA"
)
write.table(
  fixed,
  file.path(result_dir, "heteroscedasticity_fixed_effects.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE,
  na = "NA"
)

environment <- data.frame(
  item = c("R", "platform", "nlme", "optimizer", "week_band_definition"),
  value = c(
    R.version.string,
    R.version$platform,
    as.character(packageVersion("nlme")),
    optimizer,
    "[-Inf,14), [14,18), [18,22), [22,Inf)"
  )
)
write.table(
  environment,
  file.path(result_dir, "heteroscedasticity_environment.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("HETEROSCEDASTICITY_SENSITIVITY_PASS\n")
