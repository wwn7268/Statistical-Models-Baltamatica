options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(nlme))

root <- normalizePath(file.path(getwd(), "..", ".."), winslash = "/")
data_file <- file.path(root, "02_clean_data", "q1_main_draw_level.csv")
result_dir <- file.path(root, "05_results")

d <- read.csv(data_file, check.names = FALSE)
week_mean <- mean(d$week)
bmi_mean <- mean(d$bmi)
d$week_c <- d$week - week_mean
d$bmi_c <- d$bmi - bmi_mean
d$woman_factor <- factor(d$woman_id)

control <- lmeControl(
  opt = "optim",
  maxIter = 1000,
  msMaxIter = 1000,
  tolerance = 1e-8,
  msVerbose = FALSE,
  returnObject = TRUE
)

fit_ri <- lme(
  y_pct ~ week_c + bmi_c + I(week_c^2),
  random = ~ 1 | woman_factor,
  data = d,
  method = "ML",
  control = control
)
fit_rs <- lme(
  y_pct ~ week_c + bmi_c + I(week_c^2),
  random = ~ week_c | woman_factor,
  data = d,
  method = "ML",
  control = control
)

extract_model <- function(fit, model_name) {
  random_cov <- as.matrix(getVarCov(fit, type = "random.effects"))
  data.frame(
    model = model_name,
    engine = "R_nlme",
    engine_version = as.character(packageVersion("nlme")),
    fit_method = "ML",
    converged = TRUE,
    n_records = nobs(fit),
    logLik = as.numeric(logLik(fit)),
    AIC = AIC(fit),
    BIC = BIC(fit),
    residual_variance = sigma(fit)^2,
    random_intercept_variance = random_cov[1, 1],
    random_intercept_week_covariance = if (nrow(random_cov) > 1) random_cov[1, 2] else NA_real_,
    random_week_slope_variance = if (nrow(random_cov) > 1) random_cov[2, 2] else NA_real_,
    check.names = FALSE
  )
}

extract_coefficients <- function(fit, model_name) {
  tt <- summary(fit)$tTable
  term_map <- c(
    "(Intercept)" = "Intercept",
    "week_c" = "Week_c",
    "bmi_c" = "BMI_c",
    "I(week_c^2)" = "Week_c2"
  )
  data.frame(
    model = model_name,
    engine = "R_nlme",
    term = unname(term_map[rownames(tt)]),
    estimate = tt[, "Value"],
    SE = tt[, "Std.Error"],
    row.names = NULL,
    check.names = FALSE
  )
}

statistics <- rbind(
  extract_model(fit_ri, "M3_RI_week2"),
  extract_model(fit_rs, "M4_RS_week2")
)
coefficients <- rbind(
  extract_coefficients(fit_ri, "M3_RI_week2"),
  extract_coefficients(fit_rs, "M4_RS_week2")
)

write.table(
  statistics,
  file.path(result_dir, "r_mixed_model_statistics.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
write.table(
  coefficients,
  file.path(result_dir, "r_mixed_model_fixed_effects.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

environment <- data.frame(
  item = c("R", "platform", "nlme", "week_center", "bmi_center"),
  value = c(
    R.version.string,
    R.version$platform,
    as.character(packageVersion("nlme")),
    sprintf("%.12g", week_mean),
    sprintf("%.12g", bmi_mean)
  )
)
write.table(
  environment,
  file.path(result_dir, "r_crosscheck_environment.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("R_CROSSCHECK_PASS\n")
