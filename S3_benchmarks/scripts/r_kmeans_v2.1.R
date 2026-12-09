args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) {
  stop(paste(
    "Usage: Rscript r_kmeans_v2.1.R <data.csv> <starts.csv>",
    "<raw.csv> <labels.csv> <centers.csv> <summary.csv>"
  ))
}

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)
set.seed(20260725)
data_all <- as.matrix(read.csv(
  args[1],
  header = FALSE
))
storage.mode(data_all) <- "double"
stacked_starts <- as.matrix(read.csv(
  args[2],
  header = FALSE
))
storage.mode(stacked_starts) <- "double"

sizes <- c(3000L, 30000L, 120000L)
trial_counts <- c(10L, 7L, 5L)
batch_counts <- c(20L, 5L, 2L)
k <- 4L
max_iterations <- 100L
restarts <- 5L

starts <- lapply(seq_len(restarts), function(restart) {
  rows <- ((restart - 1L) * k + 1L):(restart * k)
  stacked_starts[rows, , drop = FALSE]
})

fit_all_starts <- function(data, initial_starts) {
  best <- NULL
  iterations <- integer(length(initial_starts))
  for (restart in seq_along(initial_starts)) {
    fit <- stats::kmeans(
      data,
      centers = initial_starts[[restart]],
      iter.max = max_iterations,
      nstart = 1L,
      algorithm = "Lloyd"
    )
    iterations[restart] <- fit$iter
    if (is.null(best) || fit$tot.withinss < best$tot.withinss) {
      best <- fit
    }
  }
  list(fit = best, iterations = iterations)
}

invisible(fit_all_starts(data_all[1:3000, , drop = FALSE], starts))
results <- list()
row <- 0L
full_fit <- NULL

for (size_index in seq_along(sizes)) {
  n <- sizes[size_index]
  data <- data_all[seq_len(n), , drop = FALSE]
  batch_count <- batch_counts[size_index]
  for (trial in seq_len(trial_counts[size_index])) {
    gc()
    started <- proc.time()[["elapsed"]]
    for (batch in seq_len(batch_count)) {
      result <- fit_all_starts(data, starts)
    }
    elapsed <- (proc.time()[["elapsed"]] - started) / batch_count
    row <- row + 1L
    results[[row]] <- data.frame(
      implementation = "R stats::kmeans",
      n = n,
      trial = trial,
      seconds = elapsed,
      sse = result$fit$tot.withinss,
      best_iterations = result$fit$iter,
      total_iterations = sum(result$iterations)
    )
    if (n == tail(sizes, 1L)) {
      full_fit <- result$fit
    }
  }
}

raw <- do.call(rbind, results)
write.csv(
  raw,
  args[3],
  row.names = FALSE,
  quote = FALSE
)
write.table(
  full_fit$cluster,
  args[4],
  sep = ",",
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE
)
write.table(
  full_fit$centers,
  args[5],
  sep = ",",
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE
)

means <- aggregate(
  cbind(seconds, sse, best_iterations, total_iterations) ~ implementation + n,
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
summary <- summary[order(summary$n), ]
write.csv(summary, args[6], row.names = FALSE, quote = FALSE)

cat("K-means multiscale R benchmark complete.\n")
cat("R version:", R.version.string, "\n")
cat("Thread controls: OMP/OPENBLAS/MKL/VECLIB/NUMEXPR = 1\n")
print(summary, row.names = FALSE, digits = 12)
