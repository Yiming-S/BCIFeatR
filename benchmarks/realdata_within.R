# Stratified five-fold CV inside each session. Use the same environment
# variables as realdata_bench.R. The training sizes and test sessions
# differ between protocols, so their difference does not isolate drift.
script <- if (sys.nframe() && !is.null(sys.frame(1L)$ofile)) {
  sys.frame(1L)$ofile
} else {
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
}
source(file.path(dirname(normalizePath(script, mustWork = TRUE)), "realdata_bench.R"), local = TRUE)

strat_folds <- function(y, k = 5L, seed = 1L) {
  set.seed(seed); y <- factor(y); folds <- integer(length(y))
  for (lv in levels(y)) { idx <- sample(which(y == lv)); folds[idx] <- rep_len(seq_len(k), length(idx)) }
  folds
}

within_cv <- function(sess, k = 5L) {
  y <- factor(sess$y)
  if (anyNA(y) || nlevels(y) != 2L || min(table(y)) < k) {
    stop("Expected both classes with at least ", k, " trials each.")
  }
  folds <- strat_folds(y, k)
  accs <- lapply(seq_len(k), function(f) {
    tr <- list(x = sess$x[folds != f], y = y[folds != f], fs = sess$fs)
    te <- list(x = sess$x[folds == f], y = y[folds == f], fs = sess$fs)
    with_context(paste("fold", f), evaluate_fold(tr, te, include_msvar = FALSE)$acc)
  })
  colMeans(do.call(rbind, accs))
}

run_within <- function(config, dataset, subjects) {
  rows <- list()
  for (sj in subjects) {
    sessions <- load_sessions(config, dataset, sj)
    for (k in seq_along(sessions)) {
      context <- paste(dataset, sj, "session", k)
      scores <- with_context(context, within_cv(sessions[[k]]))
      id <- if (dataset == "Zhou") paste0("sub", sj) else sj
      rows[[length(rows) + 1L]] <- data.frame(subject = id, session = k, t(scores))
      message(context, " complete")
    }
  }
  out <- do.call(rbind, rows)
  message(dataset, " within-session summary")
  summ(out)
  out
}

if (sys.nframe() == 0L) {
  config <- benchmark_setup(script, "within")
  zhou <- run_within(config, "Zhou", 1:4)
  bnci <- run_within(config, "BNCI", sprintf("B%02d", 1:9))
  save_benchmark(list(zhou = zhou, bnci = bnci), config$files)
}
