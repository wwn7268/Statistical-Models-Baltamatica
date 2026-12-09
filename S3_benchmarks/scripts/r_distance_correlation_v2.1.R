args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop(paste(
    "Usage: Rscript r_distance_correlation_v2.1.R",
    "<data.csv> <raw.csv> <summary.csv>"
  ))
}

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)
suppressPackageStartupMessages(library(energy))

set.seed(20260725)
data <- read.csv(
  args[1],
  header = FALSE,
  col.names = c("x", "y")
)
sizes <- c(500L, 1000L, 2500L)
trial_map <- list(
  "R energy::dcor" = c(30L, 15L, 8L),
  "R native matrix" = c(30L, 15L, 8L),
  "Pure R byte-code loops" = c(10L, 5L, 3L)
)
batch_map <- list(
  "R energy::dcor" = c(50L, 20L, 5L),
  "R native matrix" = c(30L, 10L, 2L),
  "Pure R byte-code loops" = c(2L, 1L, 1L)
)

centered_distance <- function(values) {
  distances <- as.matrix(stats::dist(values, method = "euclidean"))
  row_means <- rowMeans(distances)
  distances <- sweep(distances, 1L, row_means, FUN = "-")
  distances <- sweep(distances, 2L, row_means, FUN = "-")
  distances + mean(row_means)
}

dcor_native <- function(x, y) {
  ax <- centered_distance(x)
  ay <- centered_distance(y)
  n2 <- as.double(length(x))^2
  dcov2 <- as.numeric(crossprod(as.vector(ax), as.vector(ay))) / n2
  dvarx2 <- as.numeric(crossprod(as.vector(ax), as.vector(ax))) / n2
  dvary2 <- as.numeric(crossprod(as.vector(ay), as.vector(ay))) / n2
  sqrt(dcov2 / sqrt(dvarx2 * dvary2))
}

dcor_pure <- function(x, y) {
  n <- length(x)
  mean_x <- numeric(n)
  mean_y <- numeric(n)
  for (i in seq_len(n - 1L)) {
    sum_x <- mean_x[i]
    sum_y <- mean_y[i]
    for (j in (i + 1L):n) {
      dx <- abs(x[i] - x[j])
      dy <- abs(y[i] - y[j])
      sum_x <- sum_x + dx
      mean_x[j] <- mean_x[j] + dx
      sum_y <- sum_y + dy
      mean_y[j] <- mean_y[j] + dy
    }
    mean_x[i] <- sum_x
    mean_y[i] <- sum_y
  }
  n2 <- as.double(n)^2
  grand_x <- sum(mean_x) / n2
  grand_y <- sum(mean_y) / n2
  mean_x <- mean_x / n
  mean_y <- mean_y / n
  sum_ab <- 0.0
  sum_aa <- 0.0
  sum_bb <- 0.0
  for (i in seq_len(n)) {
    diagonal_a <- -2.0 * mean_x[i] + grand_x
    diagonal_b <- -2.0 * mean_y[i] + grand_y
    sum_ab <- sum_ab + diagonal_a * diagonal_b
    sum_aa <- sum_aa + diagonal_a^2
    sum_bb <- sum_bb + diagonal_b^2
    if (i < n) {
      for (j in (i + 1L):n) {
        a <- abs(x[i] - x[j]) - mean_x[i] - mean_x[j] + grand_x
        b <- abs(y[i] - y[j]) - mean_y[i] - mean_y[j] + grand_y
        sum_ab <- sum_ab + 2.0 * a * b
        sum_aa <- sum_aa + 2.0 * a^2
        sum_bb <- sum_bb + 2.0 * b^2
      }
    }
  }
  dcov2 <- sum_ab / n2
  dvarx2 <- sum_aa / n2
  dvary2 <- sum_bb / n2
  sqrt(dcov2 / sqrt(dvarx2 * dvary2))
}

dcor_pure <- compiler::cmpfun(dcor_pure)
methods <- list(
  "R energy::dcor" = function(x, y) energy::dcor(x, y, index = 1),
  "R native matrix" = dcor_native,
  "Pure R byte-code loops" = dcor_pure
)

results <- list()
row <- 0L
for (method_name in names(methods)) {
  method <- methods[[method_name]]
  for (size_index in seq_along(sizes)) {
    n <- sizes[size_index]
    x <- as.double(data$x[seq_len(n)])
    y <- as.double(data$y[seq_len(n)])
    batch_count <- batch_map[[method_name]][size_index]
    for (warmup in seq_len(5L)) {
      invisible(method(x, y))
    }
    for (trial in seq_len(trial_map[[method_name]][size_index])) {
      gc()
      started <- proc.time()[["elapsed"]]
      for (batch in seq_len(batch_count)) {
        value <- method(x, y)
      }
      elapsed <- (proc.time()[["elapsed"]] - started) / batch_count
      row <- row + 1L
      results[[row]] <- data.frame(
        implementation = method_name,
        n = n,
        trial = trial,
        seconds = elapsed,
        distance_correlation = value
      )
    }
  }
}

raw <- do.call(rbind, results)
write.csv(
  raw,
  args[2],
  row.names = FALSE,
  quote = FALSE
)

means <- aggregate(
  cbind(seconds, distance_correlation) ~ implementation + n,
  data = raw,
  FUN = mean
)
standard_deviations <- aggregate(
  seconds ~ implementation + n,
  data = raw,
  FUN = sd
)
names(standard_deviations)[3L] <- "seconds_sd"
summary <- merge(means, standard_deviations, by = c("implementation", "n"))
summary <- summary[order(summary$implementation, summary$n), ]
write.csv(summary, args[3], row.names = FALSE, quote = FALSE)

cat("Distance-correlation multiscale R benchmark complete.\n")
cat("R version:", R.version.string, "\n")
cat("energy version:", as.character(packageVersion("energy")), "\n")
cat("energy Built:", packageDescription("energy")[["Built"]], "\n")
cat("Thread controls: OMP/OPENBLAS/MKL/VECLIB/NUMEXPR = 1\n")
print(summary, row.names = FALSE, digits = 12)
