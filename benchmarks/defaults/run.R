# From the repository root, supply the isolated release library, split cache
# and an empty results directory. A restart may reuse completed splits.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L, all(dir.exists(args)))
.libPaths(c(args[1], .libPaths()))
suppressPackageStartupMessages(library(BCIFeatR))
source("benchmarks/realdata_bench.R")
source("benchmarks/defaults/settings.R", local = TRUE)
version <- as.character(packageVersion("BCIFeatR"))
stopifnot(version == benchmark_version, identical(normalizePath(find.package("BCIFeatR")),
                                      normalizePath(file.path(args[1], "BCIFeatR"))))
features <- c("logvar", "logvar_pca", "CSP", "FBCSP", "FBCSSP", "TS", "ACM_TS",
              "Riemannian", "ATM", "FB_TS", "TWSB", "RW_FBCSP", "bandpower",
              "Hjorth", "MVAR", "MSVAR")
direct <- list(MDM = mdm_train, MF = mf_train, MSVAR_direct = msvar_train,
               CSP_MSVAR = csp_msvar_train)
methods <- c(features, names(direct))
params_for <- function(method, p, fs) {
  # Only arguments required by feat_ex_train(). All optional knobs are omitted.
  if (method == "logvar_pca") return(list(ncomps = min(6L, p)))
  if (method %in% c("FBCSP", "FBCSSP", "bandpower")) {
    return(list(fs = fs, frequency_bands = list(c(8,12), c(12,16), c(16,24), c(24,30))))
  }
  if (method %in% c("FB_TS", "TWSB", "RW_FBCSP")) return(list(fs = fs))
  list()
}
time_now <- function() as.numeric(Sys.time())
measure <- function(tr, te, method) {
  y <- tr$y
  raw_model <- method %in% names(direct)
  params <- params_for(method, ncol(tr$x[[1]]), tr$fs)
  force(params)
  gc(FALSE)
  start <- time_now()
  if (raw_model) {
    model <- direct[[method]](tr$x, y)
  } else {
    fit <- feat_ex_train(tr$x, y, method, params)
    model <- lda_fit(fit$features, y)
  }
  trained <- time_now()
  if (raw_model) {
    pred <- predict(model, te$x)
  } else {
    test <- feat_ex_test(te$x, fit$object)
    pred <- lda_predict(model, test)
  }
  done <- time_now()
  truth <- te$y
  pred <- factor(pred, levels = levels(y))
  mat <- table(truth, pred)
  stopifnot(identical(levels(truth), levels(y)), all(dim(mat) == 2L),
            sum(mat) == length(te$x), all(rowSums(mat) > 0),
            trained > start, done > trained)
  diagnostics <- NULL
  if (!raw_model) {
    stopifnot(ncol(fit$features) == ncol(test), all(is.finite(test)))
    if (method == "RW_FBCSP") {
      o <- fit$object
      stopifnot(o$weighting == "uniform", o$order == rw$order,
                identical(o$frequency_bands, rw$bands), length(o$filter) == length(rw$bands),
                o$ncomps == min(rw$ncomps, ncol(tr$x[[1L]])),
                all(abs(sweep(o$effective_n, 2L, as.numeric(table(y)), "-")) < 1e-8))
      diagnostics <- o[c("frequency_bands", "weighting", "order", "ncomps", "effective_n")]
    }
    if (method %in% c("FB_TS", "TWSB")) diagnostics <- fit$object[c("spec", "selection")]
  }
  if (method == "MF") diagnostics <- model$diagnostics
  if (method == "MDM") stopifnot(model$metric == "riemann")
  if (method %in% c("MSVAR", "MSVAR_direct", "CSP_MSVAR")) {
    m <- switch(method, MSVAR = fit$object$msvar, MSVAR_direct = model, CSP_MSVAR = model$msvar)
    stopifnot(m$control$maxit == 10L, m$control$segments == "deterministic",
              m$normalization == (if (method == "CSP_MSVAR") "training" else "trial"))
    diagnostics <- m$diagnostics
  }
  row <- data.frame(version, method, estimator = if (raw_model) method else "LW_LDA",
                    features = if (raw_model) NA_integer_ else ncol(fit$features),
                    n_train = length(y), n_test = length(truth),
                    c11 = mat[1,1], c12 = mat[1,2], c21 = mat[2,1], c22 = mat[2,2],
                    accuracy = mean(pred == truth), BA = bal_acc(truth, pred),
                    train_s = trained-start, test_s = done-trained, total_s = done-start)
  list(row = row, diagnostics = diagnostics, predictions = pred)
}
files <- list.files(args[2], pattern = "[.]rds$", full.names = TRUE)
stopifnot(length(files) == 21L)
run_fold <- function(path) {
  key <- sub("[.]rds$", "", basename(path))
  tags <- strsplit(key, "_")[[1L]]
  d <- readRDS(path)
  stopifnot(d$tr$fs == 250, d$te$fs == d$tr$fs, length(tags) == 3L)
  set.seed(400L + match(path, files))
  order <- sample(methods)
  ok <- TRUE
  for (id in seq_along(order)) {
    method <- order[id]
    output <- file.path(args[3], paste0(key, "_", method, ".rds"))
    if (file.exists(output)) {
      stopifnot(identical(readRDS(output)$row$version, benchmark_version))
      next
    }
    messages <- character()
    z <- tryCatch(withCallingHandlers(measure(d$tr, d$te, method),
      warning = function(w) {
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = function(e) {
        message("ERROR ", key, " ", method, " ", conditionMessage(e))
        NULL
      })
    if (is.null(z)) {
      ok <- FALSE
      next
    }
    z$warnings <- messages
    z$row <- data.frame(dataset = tags[1], subject = tags[2], fold = as.integer(tags[3]),
                        z$row, order = id, warnings = length(messages))
    saveRDS(z, output)
    message(sprintf("%s %-14s %5.2f%% %.3fs + %.3fs warnings=%d", key, method,
                    100*z$row$accuracy, z$row$train_s, z$row$test_s, length(messages)))
  }
  ok
}
workers <- as.integer(Sys.getenv("BCI_WORKERS","1"))
print(sessionInfo())
# Larger folds first, four independent processes, no nested parallelism.
jobs <- c(files[grepl("zhou_sub", files)], files[grepl("bnci_B", files)])
stopifnot(length(jobs) == 21L)
result <- parallel::mclapply(jobs, run_fold, mc.cores = workers, mc.preschedule = FALSE)
stopifnot(all(vapply(result, isTRUE, logical(1))))
