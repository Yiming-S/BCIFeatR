# Recreate the fixed session-disjoint splits for BCIFeatR 0.4.0.
# Arguments: path to loaders.R, Zhou root, BNCI 004-2014 root, scratch.
a <- commandArgs(TRUE)
stopifnot(length(a) == 4L, file.exists(a[1]), all(dir.exists(a[2:4])))
source(a[1])
message("Loader MD5 ", unname(tools::md5sum(a[1])))
save_fold <- function(id, tr, te, p) {
  stopifnot(tr$fs == 250, te$fs == 250, identical(tr$ch_names, te$ch_names))
  samples <- if (p == 14L) 1250L else 1125L
  stopifnot(!anyDuplicated(lapply(c(tr$x, te$x), as.numeric)))
  for (d in list(tr, te)) {
    stopifnot(length(d$x) == length(d$y), !anyNA(d$y), nlevels(factor(d$y)) == 2,
              all(vapply(d$x, function(m)
                all(is.finite(m)) && nrow(m) == samples && ncol(m) == p, logical(1))))
  }
  tr$y <- factor(tr$y)
  te$y <- factor(te$y, levels = levels(tr$y))
  stopifnot(!anyNA(te$y))
  saveRDS(list(tr = tr, te = te), file.path(a[4], paste0(id, ".rds")), compress = FALSE)
  message(id, " ", length(tr$x), " / ", length(te$x))
  TRUE
}
prepare <- function(i) {
  if (i <= 4) {
    sessions <- lapply(1:3, function(k)
      load_eeg_zhou2016(as.character(i), k, a[2], nclass = 2L, verbose = FALSE))
    stopifnot(all(vapply(sessions, function(d)
      d$fs == 250 && identical(d$ch_names, sessions[[1]]$ch_names), logical(1))))
    for (k in 1:3) {
      tr <- list(x = do.call(c, lapply(sessions[-k], "[[", "x")),
                 y = unlist(lapply(sessions[-k], "[[", "y")),
                 fs = 250, ch_names = sessions[[1]]$ch_names)
      save_fold(sprintf("zhou_sub%d_%d", i, k), tr, sessions[[k]], 14L)
    }
  } else {
    id <- sprintf("B%02d", i - 4)
    read <- function(k) load_eeg_bnci004(id, k, a[3], nclass = 2L)
    save_fold(paste0("bnci_", id, "_1"), read(1:3), read(4:5), 3L)
  }
  TRUE
}
workers <- as.integer(Sys.getenv("BCI_WORKERS", "1"))
ok <- parallel::mclapply(c(1, 5, 2:4, 6:13), prepare, mc.cores = workers,
                         mc.preschedule = FALSE)
stopifnot(all(vapply(ok, isTRUE, logical(1))))
