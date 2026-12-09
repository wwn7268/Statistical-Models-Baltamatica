options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(nlme))

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
if (length(file_arg) != 1) {
  stop("Cannot locate the running R script.")
}
script_file <- normalizePath(sub("^--file=", "", file_arg), winslash = "/")
script_dir <- dirname(script_file)
out_dir <- dirname(script_dir)
project_dir <- dirname(out_dir)
a1_dir <- file.path(project_dir, "A1_refinement")
data_file <- file.path(a1_dir, "data", "within_between_variables.csv")
output_file <- file.path(out_dir, "source_data", "mixed_model_R2_r_crosscheck.tsv")

d <- read.csv(data_file, check.names = FALSE)
d$patient_factor <- factor(d$patient_id)

control <- lmeControl(
  opt = "optim",
  maxIter = 1000,
  msMaxIter = 2000,
  tolerance = 1e-9,
  msVerbose = FALSE,
  returnObject = TRUE
)
fixed_formula <- Y ~ Week_within + I(Week_within^2) + Week_between + BMI_c

nakagawa_gaussian <- function(fit, random_slope) {
  X <- model.matrix(fixed_formula, data = d)
  beta <- fixed.effects(fit)
  fixed_variance <- var(as.vector(X %*% beta))
  G <- as.matrix(getVarCov(fit, type = "random.effects"))
  if (random_slope) {
    Z <- cbind(1, d$Week_within)
  } else {
    Z <- matrix(1, nrow(d), 1)
  }
  random_variance <- mean(rowSums((Z %*% G) * Z))
  residual_variance <- sigma(fit)^2
  total_variance <- fixed_variance + random_variance + residual_variance
  c(
    fixed_effect_variance = fixed_variance,
    random_effect_variance = random_variance,
    residual_variance = residual_variance,
    marginal_R2 = fixed_variance / total_variance,
    conditional_R2 = (fixed_variance + random_variance) / total_variance
  )
}

fit_m3 <- lme(
  fixed_formula,
  random = ~ 1 | patient_factor,
  data = d,
  method = "REML",
  control = control
)
fit_m4 <- lme(
  fixed_formula,
  random = ~ Week_within | patient_factor,
  data = d,
  method = "REML",
  control = control
)

r3 <- nakagawa_gaussian(fit_m3, FALSE)
r4 <- nakagawa_gaussian(fit_m4, TRUE)
result <- data.frame(
  model = c("WB_M3_RI_WB2", "WB_M4_RS_WB2"),
  engine = "R_nlme",
  engine_version = as.character(packageVersion("nlme")),
  fit_method = "REML",
  n_records = nrow(d),
  fixed_effect_variance = c(r3[["fixed_effect_variance"]], r4[["fixed_effect_variance"]]),
  random_effect_variance = c(r3[["random_effect_variance"]], r4[["random_effect_variance"]]),
  residual_variance = c(r3[["residual_variance"]], r4[["residual_variance"]]),
  marginal_R2 = c(r3[["marginal_R2"]], r4[["marginal_R2"]]),
  conditional_R2 = c(r3[["conditional_R2"]], r4[["conditional_R2"]]),
  calculation_method = "Nakagawa-Johnson Gaussian: Var(X beta), mean diag(Z G Z'), residual sigma^2",
  check.names = FALSE
)

dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
write.table(
  result,
  output_file,
  sep = "\t",
  row.names = FALSE,
  quote = FALSE,
  na = "NA"
)

cat(sprintf("R2_R_CROSSCHECK_PASS\t%s\n", output_file))
