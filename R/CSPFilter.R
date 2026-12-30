
# Module: CSP/FBCSP/FBCSSP spatial filtering utilities.
# Scope: Learns class-discriminative spatial filters and extracts log-variance
# features after one-stage or two-stage filter-bank projections.

#' Train one-vs-one multiclass CSP filters.
#'
#' @param x List of trial matrices (samples x channels).
#' @param labels Class labels for each trial.
#' @param ncomps Number of components kept per class pair, capped at the
#'   smallest rank of the pooled class-pair scatter matrices. Directions with
#'   zero variance in both classes are excluded before estimating filters.
#' @param mean_type Class covariance mean type: `euclidean` or `riemannian`.
#' @param max_iterations Maximum iterations for Riemannian mean.
#' @param epsilon Numerical floor for Riemannian computations.
#' @param metric Mean metric used when `mean_type = "riemannian"`; forwarded to
#'   `riemannian_mean()`. Defaults to `"euclid"` for speed.
#' @return List with flattened `filter`, projected `pattern`, eigen `var_ratio`,
#'   and class `pairs`.
#' @examples
#' set.seed(1)
#' x <- lapply(1:12, function(i) matrix(rnorm(128 * 4), 128, 4))
#' y <- rep(1:2, each = 6)
#' csp <- multiclass_csp(x, y, ncomps = 2L)
#' dim(csp$filter)
#' @export
multiclass_csp <- function(x, labels,
                           ncomps = 6,
                           mean_type = "euclidean",
                           max_iterations = 100,
                           epsilon = 1e-6,
                           metric = c("euclid", "logeuclid", "riemann")) {
  metric <- match.arg(metric)
  if (!is.list(x) || !length(x) || length(x) != length(labels) ||
      anyNA(labels) || length(unique(labels)) < 2L) {
    stop("CSP requires one non-missing label per trial and at least two classes.")
  }
  if (!.is_positive_intish_scalar(ncomps)) {
    stop("`ncomps` must be a positive integer.")
  }
  labels <- as.integer(factor(labels))
  nclass <- length(unique(labels))
  nchans <- vapply(x, ncol, integer(1))
  if (any(nchans != nchans[1])) {
    stop("All matrices in 'x' must have the same number of columns (channels).")
  }
  nchans <- nchans[[1L]]
  x <- lapply(x, scale, center = TRUE, scale = FALSE)
  mean_type <- match.arg(mean_type, c("euclidean", "riemannian"))
  # Determine support from the original data. An eigenvalue floor in a
  # Riemannian mean could otherwise give a flat electrode artificial power.
  classes <- lapply(seq_len(nclass), function(i) {
    idx <- which(labels == i)
    if (mean_type == "riemannian" && metric != "euclid") {
      covs <- lapply(x[idx], crossprod)
      scatter <- Reduce(`+`, covs) / length(idx)
      center <- riemannian_mean(array(unlist(covs), c(nchans, nchans, length(idx))),
                                max_iterations = max_iterations, epsilon = epsilon,
                                metric = metric)
    } else {
      # Accumulate without retaining one channels-by-channels matrix per trial.
      scatter <- matrix(0, nchans, nchans)
      for (j in idx) scatter <- scatter + crossprod(x[[j]])
      center <- scatter <- scatter / length(idx)
    }
    list(scatter = scatter, center = center)
  })
  pairs <- combn(nclass, 2)
  npairs <- ncol(pairs)
  # Keep the original coordinate system in full rank. Otherwise work only
  # in the range of C1 + C2 and map the resulting filters back to electrodes.
  bases <- lapply(seq_len(npairs), function(k) {
    pooled <- classes[[pairs[1, k]]]$scatter + classes[[pairs[2, k]]]$scatter
    e <- eigen(pooled, symmetric = TRUE)
    keep <- e$values > max(e$values) * nchans * .Machine$double.eps
    if (!any(keep)) stop("CSP requires nonzero variance in each class pair.")
    if (!all(keep)) e$vectors[, keep, drop = FALSE] else NULL
  })
  ncomps <- min(ncomps, vapply(bases, function(B) {
    if (is.null(B)) nchans else ncol(B)
  }, integer(1)))
  spatial_filters <- array(dim = c(nchans, ncomps, npairs))
  var_ratio <- matrix(NA, ncomps, npairs)
  # Solve each OvO generalized eigenproblem via Cholesky whitening of cov2:
  # cov1 v = lambda cov2 v   ⇔   (U')^{-1} cov1 U^{-1} w = lambda w, v = U^{-1} w
  # where U is upper-tri with U'U = cov2. Avoids geigen() which is notably
  # slower on moderate p and drags in a heavy dependency on the CSP hot path.
  for (k in seq_len(npairs)) {
    i1 <- pairs[1, k]
    i2 <- pairs[2, k]
    cov1 <- classes[[i1]]$center
    cov2 <- classes[[i2]]$center
    B <- bases[[k]]
    if (!is.null(B)) {
      cov1 <- crossprod(B, cov1) %*% B
      cov2 <- crossprod(B, cov2) %*% B
    }
    C1 <- (cov1 + t(cov1)) / 2
    C2 <- (cov2 + t(cov2)) / 2
    U <- tryCatch(chol(C2), error = function(e) NULL)
    if (is.null(U) || min(diag(U))^2 <= max(diag(C2)) * nrow(C2) * .Machine$double.eps) {
      # One class alone can still be singular. Scale the ridge to the data.
      ridge <- epsilon * mean(diag(C1 + C2))
      diag(C1) <- diag(C1) + ridge
      diag(C2) <- diag(C2) + ridge
      U <- chol(C2)
    }
    invU <- backsolve(U, diag(nrow(U)))
    M <- crossprod(invU, C1) %*% invU
    M <- (M + t(M)) / 2
    eig <- eigen(M, symmetric = TRUE)
    vals <- eig$values
    # Rank by deviation from 1 (discriminative contrast), matching original logic.
    abs_vals <- pmax(abs(vals), 1e-12)
    ordv <- pmax(abs_vals, 1 / abs_vals)
    idx <- order(ordv, decreasing = TRUE)[seq_len(ncomps)]
    W <- invU %*% eig$vectors[, idx, drop = FALSE]
    spatial_filters[, , k] <- if (is.null(B)) W else B %*% W
    var_ratio[, k] <- vals[idx]
  }
  # Concatenate pair-specific filters into a single projection matrix.
  spatial_filters <- aperm(spatial_filters, c(1, 3, 2))
  dim(spatial_filters) <- c(nchans, npairs * ncomps)
  filtered_data <- lapply(x, "%*%", y = spatial_filters)
  list(
    filter    = spatial_filters,
    pattern   = filtered_data,
    var_ratio = var_ratio,
    pairs     = pairs
  )
}

#' Apply per-band CSP filters to each trial and concatenate outputs.
#'
#' @param data List of trial matrices.
#' @param filters List of projection matrices, typically one per band.
#' @return List of projected trial matrices.
#' @export
apply_csp_filters <- function(data, filters) {
  lapply(data, function(trial) {
    filtered <- lapply(filters, function(f) as.matrix(trial) %*% f)
    do.call(cbind, filtered)
  })
}

#' Extract log-variance features from projected trial matrices.
#'
#' @param filtered_data List of projected trial matrices.
#' @return Numeric feature matrix (`n_trials` x `n_features`).
#' @export
extract_logvar_features <- function(filtered_data) {
  features <- lapply(filtered_data, function(trial_matrix) {
    if (is.complex(trial_matrix)) trial_matrix <- Mod(trial_matrix)
    .log_power(.col_vars(trial_matrix))
  })
  do.call(rbind, features)
}

#' Train and package CSP-family filters for train/test pipelines.
#'
#' @param data_train List of training trials.
#' @param labels_train Training labels.
#' @param fs Sampling rate.
#' @param channels Optional subset of channels.
#' @param csp_type One of `FBCSP` or `FBCSSP`.
#' @param frequency_bands List of band ranges.
#' @param ncomps A positive component count per stage, or for FBCSSP a pair
#'   giving the per-band count followed by the second-stage count.
#' @return List with projected training patterns and trained filters.
#' @export
prepare_csp_filters <- function(data_train, labels_train,
                                fs, channels, csp_type,
                                frequency_bands = list(c(8, 30), c(11, 20),
                                                       c(21, 30), c(31, 40)),
                                ncomps = 3L) {
  csp_type <- match.arg(csp_type, c("FBCSP", "FBCSSP"))
  if (!is.numeric(ncomps) || !length(ncomps) ||
      length(ncomps) > (if (csp_type == "FBCSSP") 2L else 1L) ||
      !all(vapply(ncomps, .is_positive_intish_scalar, logical(1)))) {
    stop("Use a positive integer for `ncomps`, or two counts for FBCSSP.")
  }
  # Stage-1 FBCSP is needed in both paths; FBCSSP consumes its output directly
  # (its stage-detection branch reuses the stage-1 result without recomputing).
  stage1 <- FBCSP(data_list = data_train,
                  labels = labels_train,
                  fs = fs,
                  frequency_bands = frequency_bands,
                  channels = channels,
                  ncomps = ncomps[1L])
  if (csp_type == "FBCSP") {
    list(pattern = stage1$pattern, filter = stage1$filter)
  } else {
    stage2 <- FBCSSP(stage1,
                     labels_train,
                     fs = fs,
                     frequency_bands = frequency_bands,
                     channels = channels,
                     ncomps1 = ncomps[1L],
                     ncomps2 = ncomps[length(ncomps)])
    list(pattern = stage2$pattern,
         filter  = stage2$filter,
         filter2 = stage2$filter2)
  }
}

#' Train Filter Bank CSP and return per-band features.
#'
#' @param data_list List of trial matrices.
#' @param labels Trial labels.
#' @param fs Sampling rate.
#' @param frequency_bands List of pass bands.
#' @param channels Optional channel subset.
#' @param ncomps Components per band.
#' @return List with per-band filters, projected patterns, log sample variances
#'   (one row per trial), and eigen ratios.
#' @export
FBCSP <- function(data_list, labels, fs,
                  frequency_bands,
                  channels = NULL, ncomps = 5) {
  stopifnot(is.list(data_list))
  ntrials <- length(data_list)
  nbands <- length(frequency_bands)
  data_list <- .apply_channel_subset(data_list, channels)
  # Design Butterworth band filters once and reuse them across all trials; the
  # coefficients depend only on (fs, order, band), so the previous per-trial
  # design inside `freqBank` was pure overhead on the FBCSP hot path.
  band_filters <- build_bandpass_bank(fs, frequency_bands, order = 3L)
  filtered_data_list <- lapply(data_list, function(trial) {
    lapply(band_filters, gsignal::filtfilt, x = trial)
  })
  filtered_data_list <- unlist(filtered_data_list, recursive = FALSE)
  dim(filtered_data_list) <- c(nbands, ntrials)
  spatial_filter <- var_ratio <- vector("list", nbands)
  pattern <- vector("list", ntrials * nbands)
  dim(pattern) <- c(ntrials, nbands)

  for (b in 1:nbands) {
    # Train CSP independently in each frequency band.
    CSP <- multiclass_csp(filtered_data_list[b, ], labels, ncomps)
    spatial_filter[[b]] <- CSP$filter
    pattern[, b] <- CSP$pattern
    var_ratio[[b]] <- CSP$var_ratio
  }

  spatial_pattern <- vector("list", ntrials)
  for (trial in 1:ntrials) {
    spatial_pattern[[trial]] <- do.call(cbind, pattern[trial, ])
  }

  return(list(
    filter  = spatial_filter,
    pattern = spatial_pattern,
    feature = extract_logvar_features(spatial_pattern),
    var_ratio = var_ratio
  ))
}

#' Train two-stage filter-bank CSP filters.
#'
#' The second CSP operates on concatenated band projections. Each returned
#' per-band filter incorporates its block of the second-stage projection.
#'
#' @param data_list Raw trial list or a precomputed first-stage FBCSP object.
#' @param labels Trial labels.
#' @param fs Sampling rate when raw trials are provided.
#' @param frequency_bands Frequency bands used in first stage.
#' @param channels Optional channel subset.
#' @param ncomps1 Components for stage-1 (per band).
#' @param ncomps2 Components for stage-2 (across concatenated stage-1 outputs).
#' @return List with combined filters, second-stage filter, projected patterns,
#'   log sample variances (one row per trial), and eigen ratios.
#' @export
FBCSSP <- function(data_list, labels, fs = NULL, frequency_bands,
                   channels = NULL, ncomps1 = 2, ncomps2 = 2)
{
  names1 <- c("filter", "pattern", "feature", "var_ratio")
  stage1 <- if (identical(names(data_list), names1)) {
    data_list
  } else {
    FBCSP(data_list, labels, fs, frequency_bands, channels, ncomps1)
  }
  stage2 <- multiclass_csp(stage1$pattern, labels, ncomps2)
  # Different bands can have different effective ranks.
  offsets <- c(0L, cumsum(vapply(stage1$filter, ncol, integer(1))))
  nbands <- length(stage1$filter)
  combined_filter <- vector("list", nbands)

  for (b in 1:nbands) {
    # Compose first-stage band filter with its corresponding stage-2 block.
    idx <- seq.int(offsets[b] + 1L, offsets[b + 1L])
    combined_filter[[b]] <- stage1$filter[[b]] %*% stage2$filter[idx, , drop = FALSE]
  }

  return(list(
    filter    = combined_filter,
    filter2   = stage2$filter,
    pattern   = stage2$pattern,
    feature   = extract_logvar_features(stage2$pattern),
    var_ratio = stage2$var_ratio
  ))
}
