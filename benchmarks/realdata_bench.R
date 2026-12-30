# Run with Rscript benchmarks/realdata_bench.R after exporting EEG_LOADER
# (R file), ZHOU_DIR, BNCI_DIR and BCI_OUT (directory for new results).
# Sourcing this script only defines helpers shared by realdata_within.R.
benchmark_setup <- function(script, prefix) {
  root <- dirname(dirname(normalizePath(script, mustWork = TRUE)))
  paths <- Sys.getenv(c("EEG_LOADER", "ZHOU_DIR", "BNCI_DIR", "BCI_OUT"))
  if (any(!nzchar(paths))) {
    stop("Set the following environment variables: ",
         paste(names(paths)[!nzchar(paths)], collapse = ", "))
  }
  loader <- paths[["EEG_LOADER"]]
  if (!file.exists(loader) || dir.exists(loader)) stop("Invalid EEG_LOADER file: ", loader)
  for (key in c("ZHOU_DIR", "BNCI_DIR")) {
    if (!dir.exists(paths[[key]])) stop("Invalid ", key, " directory: ", paths[[key]])
  }
  out <- paths[["BCI_OUT"]]
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create BCI_OUT: ", out)
  if (normalizePath(out) == normalizePath(file.path(root, "benchmarks"))) {
    stop("BCI_OUT must differ from the directory of the historical CSV files.")
  }
  files <- file.path(out, paste0(prefix, c("_zhou.csv", "_bnci.csv", "_results.rds")))
  if (any(file.exists(files))) stop("Refusing to overwrite ", paste(files[file.exists(files)], collapse = ", "))

  suppressPackageStartupMessages({
    library(gsignal)
    library(R.matlab)
    library(edfReader)
  })
  pkgload::load_all(root, quiet = TRUE, export_all = FALSE, attach_testthat = FALSE)
  loaders <- new.env(parent = globalenv())
  sys.source(loader, envir = loaders)
  for (f in c("load_eeg_zhou2016", "load_eeg_bnci004")) {
    if (!exists(f, envir = loaders, mode = "function", inherits = FALSE)) stop("EEG_LOADER lacks ", f)
  }
  list(loaders = loaders, zhou = paths[["ZHOU_DIR"]], bnci = paths[["BNCI_DIR"]], files = files)
}

with_context <- function(context, expr) {
  tryCatch(expr, error = function(e) stop(context, ": ", conditionMessage(e), call. = FALSE))
}

valid_labels <- function(x) {
  is.atomic(x) && is.null(dim(x)) && !anyNA(x) && !anyNA(as.character(x)) &&
    (!is.numeric(x) || all(is.finite(x))) && all(nzchar(trimws(as.character(x))))
}

# Load each session separately. A pooled loader can silently omit one session.
load_sessions <- function(config, dataset, subject) {
  zhou <- dataset == "Zhou"
  sessions <- lapply(if (zhou) 1:3 else 1:5, function(k) {
    with_context(paste(dataset, subject, "session", k), {
      x <- if (zhou) {
        config$loaders$load_eeg_zhou2016(subject = as.character(subject), sess_index = k,
                                        data_dir = config$zhou, nclass = 2L, verbose = FALSE)
      } else {
        config$loaders$load_eeg_bnci004(subject = subject, sess_index = k,
                                       data_dir = config$bnci, nclass = 2L)
      }
      if (!is.list(x$x) || !length(x$x)) stop("Missing or empty session.")
      if (length(x$y) != length(x$x) || !valid_labels(x$y) || length(unique(x$y)) != 2L) {
        stop("Expected one label per trial and both classes.")
      }
      if (!is.numeric(x$fs) || length(x$fs) != 1L || !is.finite(x$fs) || x$fs <= 0) {
        stop("Invalid sampling rate.")
      }
      x
    })
  })
  ref <- sessions[[1L]]
  for (k in seq_along(sessions)) {
    x <- sessions[[k]]
    if (x$fs != ref$fs || !identical(x$ch_names, ref$ch_names) ||
        !setequal(as.character(x$y), as.character(ref$y))) {
      stop(dataset, " ", subject, " session ", k, " has inconsistent channels, sampling rate or labels.")
    }
  }
  sessions
}

pool_sessions <- function(sessions) {
  list(x = do.call(c, lapply(sessions, "[[", "x")),
       y = unlist(lapply(sessions, "[[", "y")), fs = sessions[[1L]]$fs)
}

## ---- neutral downstream classifier: shrinkage LDA (reuses LW_covariance) ----
lda_fit <- function(X, y) {
  y <- factor(y); classes <- levels(y)
  mu <- colMeans(X); sdv <- apply(X, 2, sd); sdv[!is.finite(sdv) | sdv <= 0] <- 1
  Z <- sweep(sweep(X, 2, mu, "-"), 2, sdv, "/")
  resid <- Z; cmeans <- matrix(0, length(classes), ncol(Z), dimnames = list(classes, NULL))
  for (c in classes) { idx <- y == c; cmeans[c, ] <- colMeans(Z[idx, , drop = FALSE]); resid[idx, ] <- sweep(Z[idx, , drop = FALSE], 2, cmeans[c, ], "-") }
  Sw <- LW_covariance(resid); Swinv <- solve(Sw + diag(1e-6, ncol(Sw)))
  list(classes = classes, mu = mu, sdv = sdv, cmeans = cmeans, Swinv = Swinv,
       logprior = log(as.numeric(table(y)) / length(y)))
}
lda_predict <- function(m, X) {
  Z <- sweep(sweep(X, 2, m$mu, "-"), 2, m$sdv, "/")
  M <- m$cmeans %*% m$Swinv; quad <- rowSums(M * m$cmeans)
  score <- sweep(Z %*% t(M), 2, 0.5 * quad - m$logprior, "-")
  factor(m$classes[max.col(score, ties.method = "first")], levels = m$classes)
}
bal_acc <- function(truth, pred) {
  if (!length(truth) || length(pred) != length(truth)) stop("Expected one prediction per trial.")
  if (!valid_labels(truth) || !valid_labels(pred)) stop("Invalid or missing label or prediction.")
  truth <- factor(truth)
  if (nlevels(truth) != 2L) stop("Expected both test classes.")
  pred <- factor(pred, levels = levels(truth))
  if (anyNA(pred)) stop("Unknown predicted class.")
  mean(tapply(pred == truth, truth, mean))
}

## ---- methods ----
feat_methods <- function(nch, fs) {
  bands <- list(c(8, 12), c(12, 16), c(16, 24), c(24, 30))
  list(
    logvar     = list(f = "logvar",     p = list()),
    CSP        = list(f = "CSP",        p = list(ncomps = min(6L, nch))),
    FBCSP      = list(f = "FBCSP",      p = list(fs = fs, channels = seq_len(nch), frequency_bands = bands, ncomps = 2L)),
    bandpower  = list(f = "bandpower",  p = list(fs = fs, frequency_bands = bands)),
    Hjorth     = list(f = "Hjorth",     p = list()),
    TS         = list(f = "TS",         p = list(cov_type = "oas")),
    ACM_TS     = list(f = "ACM_TS",     p = list(order = 2L, delay = 1L, shrinkage = "oas", use_filter = FALSE)),
    Riemannian = list(f = "Riemannian", p = list(cov_type = "oas", use_filter = FALSE)),
    MVAR       = list(f = "MVAR",       p = list(order = 3L))
  )
}

evaluate_fold <- function(tr, te, include_msvar = TRUE) {
  tr$y <- factor(tr$y)
  te$y <- factor(te$y, levels = levels(tr$y))
  if (anyNA(tr$y) || anyNA(te$y) || nlevels(tr$y) != 2L || any(table(te$y) == 0L)) {
    stop("Both splits must contain the same two classes without missing labels.")
  }
  methods <- feat_methods(ncol(tr$x[[1L]]), tr$fs)
  # Only the nine feature + LDA pipelines are included in elapsed times.
  tm <- acc <- setNames(numeric(length(methods)), names(methods))
  for (nm in names(methods)) {
    t0 <- proc.time()[["elapsed"]]
    acc[nm] <- with_context(nm, {
      fit <- featEx4Train(tr$x, tr$y, methods[[nm]]$f, methods[[nm]]$p)
      Xte <- featEx4Test(te$x, fit$object, methods[[nm]]$f)
      if (!all(is.finite(fit$features)) || !all(is.finite(Xte))) stop("Non-finite features.")
      bal_acc(te$y, lda_predict(lda_fit(fit$features, tr$y), Xte))
    })
    tm[nm] <- proc.time()[["elapsed"]] - t0
  }
  acc["MDM"] <- with_context("MDM", {
    model <- mdm_train(tr$x, tr$y, cov_type = "oas", metric = "logeuclid")
    pred <- mdm_predict(model, te$x)
    if (!all(is.finite(attr(pred, "distances")))) stop("Non-finite distance.")
    bal_acc(te$y, pred)
  })
  if (include_msvar) acc["CSP_MSVAR"] <- with_context("CSP_MSVAR", {
    model <- csp_msvar_train(tr$x, tr$y, M = 2L, p = 1L, seed = 1L,
                             control = list(maxit = 8L, tol = 1e-4, init = "conditional", nseg = 20L))
    scores <- predict(model, te$x, type = "loglik")
    if (!all(is.finite(scores))) stop("Non-finite log likelihood.")
    bal_acc(te$y, colnames(scores)[max.col(scores, ties.method = "first")])
  })
  list(acc = acc, tm = tm)
}

summ <- function(df) {
  cols <- setdiff(names(df), c("subject", "fold", "session"))
  if (anyNA(df$subject) || !all(is.finite(as.matrix(df[cols])))) stop("Incomplete results.")
  per_subj <- aggregate(df[cols], list(subject = df$subject), mean)
  tab <- data.frame(method = cols, mean = round(colMeans(per_subj[cols]), 3),
                    sd = round(vapply(per_subj[cols], sd, numeric(1)), 3))
  print(tab[order(-tab$mean), ], row.names = FALSE)
}

save_benchmark <- function(results, files) {
  # Wait for both datasets to complete before writing either CSV.
  if (any(file.exists(files))) stop("BCI_OUT already contains benchmark results.")
  write.csv(results$zhou, files[1L], row.names = FALSE)
  write.csv(results$bnci, files[2L], row.names = FALSE)
  saveRDS(results, files[3L])
}

run_cross <- function(config) {
  zhou_rows <- zhou_tm <- bnci_rows <- bnci_tm <- list()
  for (sj in 1:4) {
    sess <- load_sessions(config, "Zhou", sj)
    for (ho in 1:3) {
      context <- paste("Zhou", sj, "held-out session", ho)
      r <- with_context(context, evaluate_fold(pool_sessions(sess[-ho]), sess[[ho]]))
      i <- length(zhou_rows) + 1L
      zhou_rows[[i]] <- data.frame(subject = paste0("sub", sj), fold = ho, t(r$acc))
      zhou_tm[[i]] <- r$tm
      message(context, " complete")
    }
  }
  for (sj in sprintf("B%02d", 1:9)) {
    sess <- load_sessions(config, "BNCI", sj)
    r <- with_context(paste("BNCI", sj), evaluate_fold(pool_sessions(sess[1:3]), pool_sessions(sess[4:5])))
    i <- length(bnci_rows) + 1L
    bnci_rows[[i]] <- data.frame(subject = sj, fold = 1L, t(r$acc))
    bnci_tm[[i]] <- r$tm
    message("BNCI ", sj, " complete")
  }
  zhou <- do.call(rbind, zhou_rows)
  bnci <- do.call(rbind, bnci_rows)
  message("Zhou2016 leave-one-session-out")
  summ(zhou)
  message("BNCI2014-004 train T / test E")
  summ(bnci)
  cat("Mean fold time in seconds for nine feature + LDA methods, Zhou",
      mean(vapply(zhou_tm, sum, numeric(1))), "BNCI", mean(vapply(bnci_tm, sum, numeric(1))), "\n")
  save_benchmark(list(zhou = zhou, bnci = bnci, zhou_tm = zhou_tm, bnci_tm = bnci_tm), config$files)
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  config <- benchmark_setup(script, "real")
  run_cross(config)
}
