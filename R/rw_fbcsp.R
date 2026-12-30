# Jihen et al. (2026), Brain Informatics 13:12, Algorithm 3.
# The distance-to-weight rule is from compute_weights in the authors'
# BCI_RW-FBCSP.ipynb, v0.1 (doi:10.5281/zenodo.15828535).

.rw_cov <- function(X, epsilon = NULL) {
  # Trials here are samples x channels. Algorithm 3 uses the uncentered
  # cross-product for fitting and the centered variance for the features.
  C <- crossprod(X)
  tr <- sum(diag(C))
  if (!is.finite(tr) || tr <= 0) stop("RW_FBCSP requires nonzero finite trial power.")
  if (is.null(epsilon)) return(C / tr)
  .regularize_cov(C / tr, epsilon)
}

# The eigenvalue floor must not manufacture power in a direction that is
# absent from every training trial. Compute the common range before flooring.
.rw_support <- function(covs, band) {
  pooled <- Reduce(`+`, covs)
  e <- eigen(pooled, symmetric = TRUE)
  keep <- e$values > max(e$values) * nrow(pooled) * .Machine$double.eps
  if (sum(keep) < 2L) {
    stop(sprintf("RW_FBCSP requires at least two independent signal directions in band %d.", band))
  }
  if (all(keep)) return(NULL)
  e$vectors[, keep, drop = FALSE]
}

# covs contains the regularized matrices of a single class in a single band.
# Accumulate both row sums at once. No n x n distance matrix is needed.
.rw_weights <- function(covs, epsilon) {
  n <- length(covs)
  if (n < 3L) return(rep(1 / n, n))
  sums <- numeric(n)
  for (i in seq_len(n - 1L)) {
    W <- .spd_roots(covs[[i]], epsilon)$inv_sqrt
    for (j in seq.int(i + 1L, n)) {
      d <- .distance_to_reference(covs[[j]], W)
      sums[i] <- sums[i] + d
      sums[j] <- sums[j] + d
    }
  }
  score <- -sums / (n - 1L)
  w <- exp(score - max(score))
  w / sum(w)
}

# Solve sum_i w_i log(P^(-1/2) C_i P^(-1/2)) = 0. Reuse the accepted
# tangent step and backtrack when a unit update overshoots the mean.
.rw_mean <- function(covs, weights, epsilon, tol = 1e-8, max_iter = 100L) {
  n <- length(covs)
  if (!is.numeric(weights) || length(weights) != n || any(!is.finite(weights)) || any(weights < 0) ||
      !is.finite(sum(weights)) || sum(weights) <= 0) stop("Invalid RW_FBCSP weights.")
  if (n == 1L) return(covs[[1L]])
  w <- weights / sum(weights)
  tangent <- function(P) {
    roots <- .spd_roots(P, epsilon)
    W <- roots$inv_sqrt
    S <- matrix(0, nrow(P), ncol(P))
    for (i in seq_len(n)) {
      S <- S + w[i] * .whitened_log_matrix(covs[[i]], W)
    }
    list(roots = roots, S = S, norm = sqrt(sum(S * S)))
  }
  P <- Reduce(`+`, Map(`*`, covs, w))
  current <- tangent(P)
  step <- 1
  for (iter in seq_len(max_iter)) {
    if (current$norm < tol) return(P)
    repeat {
      next_P <- exp_map(current$roots, step * current$S)
      candidate <- tangent(next_P)
      if (candidate$norm < tol || candidate$norm <= (1 - step / 2) * current$norm) break
      step <- step / 2
      if (step < sqrt(.Machine$double.eps)) {
        warning("RW_FBCSP weighted mean stalled before convergence.")
        return(P)
      }
    }
    P <- next_P
    current <- candidate
    step <- min(1, 1.5 * step)
  }
  if (current$norm >= tol) warning("RW_FBCSP weighted mean reached the iteration limit.")
  P
}

# Resolve a tie without using the class order or the arbitrary eigenvector
# signs. Compare unit direction projectors in sensor order, diagonals first.
.rw_prefer_first <- function(first, second) {
  delta <- tcrossprod(first) / sum(first^2) - tcrossprod(second) / sum(second^2)
  d <- c(diag(delta), delta[upper.tri(delta)])
  idx <- which(abs(d) > 1e-10)
  !length(idx) || d[idx[1L]] > 0
}

.rw_filters <- function(centers, ncomps, multiclass, epsilon, basis = NULL) {
  k <- length(centers)
  # For two classes the reverse contrast gives the same eigenbasis.
  contrasts <- if (k == 2L || multiclass == "ovo") {
    utils::combn(seq_len(k), 2L, simplify = FALSE)
  } else {
    lapply(seq_len(k), function(i) c(i, seq_len(k)[-i]))
  }
  do.call(cbind, lapply(contrasts, function(idx) {
    A <- centers[[idx[1L]]]
    # Algorithm 3, lines 12-18. Average the other class centers equally,
    # even when their training trial counts differ.
    B <- .rw_mean(centers[idx[-1L]], rep(1, length(idx) - 1L), epsilon)
    P <- .spd_roots(A + B, epsilon)$inv_sqrt
    e <- eigen(P %*% A %*% P, symmetric = TRUE)
    V <- e$vectors
    # Take an equal count from both ends. For an odd truncated request
    # keep the remaining direction with the greater deviation from 1/2.
    lo <- ncomps %/% 2L
    if (ncomps %% 2L && ncomps < ncol(V)) {
      pos <- c(lo + 1L, ncol(V) - lo)
      distance <- abs(e$values[pos] - 0.5)
      prefer_first <- distance[1L] > distance[2L]
      if (abs(diff(distance)) <= 1e-10) {
        W <- P %*% V[, pos, drop = FALSE]
        if (!is.null(basis)) W <- basis %*% W
        prefer_first <- .rw_prefer_first(W[, 1L], W[, 2L])
      }
      if (!prefer_first) lo <- lo + 1L
    }
    keep <- c(seq_len(ncomps - lo), seq.int(ncol(V) - lo + 1L, ncol(V)))
    W <- P %*% V[, keep, drop = FALSE]
    if (is.null(basis)) W else basis %*% W
  }))
}

.rw_project <- function(trials, filters, ncomps) {
  .trial_rows(trials, function(X) {
    vars <- matrix(.col_vars(X %*% filters), nrow = ncomps)
    # Normalize within each contrast, separately for every band and trial.
    denom <- colSums(vars)
    if (any(!is.finite(denom)) || any(denom <= 0)) {
      stop("RW_FBCSP requires positive finite projected variance per contrast.")
    }
    log(pmax(as.vector(vars) / rep(denom, each = ncomps), 1e-10))
  }, ncol(filters))
}

.rw_fbcsp_fit <- function(x, y, params, epsilon) {
  .check_spd_epsilon(epsilon)
  fs <- params$fs
  if (!is.numeric(fs) || length(fs) != 1L || !is.finite(fs) || fs <= 0) {
    stop("`params$fs` must be a positive sampling rate for RW_FBCSP.")
  }
  bands <- params$frequency_bands
  if (is.null(bands)) bands <- list(c(8, 12), c(12, 16), c(16, 24), c(24, 30))
  .validate_frequency_bands(bands, fs)
  order <- if (is.null(params$order)) 3L else .as_scalar_param(params$order)
  ncomps <- if (is.null(params$ncomps)) 2L else .as_scalar_param(params$ncomps)
  if (!.is_positive_intish_scalar(order)) stop("RW_FBCSP order must be a positive integer.")
  if (!.is_positive_intish_scalar(ncomps) || ncomps < 2L) {
    stop("RW_FBCSP ncomps must be an integer of at least 2.")
  }
  weighting <- match.arg(params$weighting, c("uniform", "distance"))
  multiclass <- match.arg(params$multiclass, c("ovr", "ovo"))
  channels <- .as_scalar_param(params$channels)
  x <- .apply_channel_subset(x, channels)
  ncomps <- min(as.integer(ncomps), ncol(x[[1L]]))
  if (ncomps < 2L) stop("RW_FBCSP requires at least two channels.")
  .validate_labels(y, length(x), "y")
  classes <- sort(unique(y))
  if (length(classes) < 2L) stop("RW_FBCSP requires at least two classes.")
  groups <- lapply(seq_along(classes), function(i) which(y == classes[i]))
  bank <- .stable_bandpass_bank(fs, bands, order)
  fits <- models <- vector("list", length(bank))
  widths <- integer(length(bank))
  filtered <- function(b) lapply(x, function(X) gsignal::filtfilt(bank[[b]], as.matrix(X)))
  project <- function(b, trials) {
    W <- .rw_filters(models[[b]]$centers, ncomps, multiclass, epsilon, models[[b]]$basis)
    list(filter = W, features = .rw_project(trials, W, ncomps))
  }
  weights <- matrix(0, length(x), length(bank))
  effective_n <- matrix(0, length(bank), length(classes),
                        dimnames = list(NULL, as.character(classes)))
  for (b in seq_along(bank)) {
    trials <- filtered(b)
    covs <- lapply(trials, .rw_cov)
    basis <- .rw_support(covs, b)
    if (!is.null(basis)) {
      ncomps <- min(ncomps, ncol(basis))
      covs <- lapply(covs, function(C) crossprod(basis, C) %*% basis)
    }
    covs <- lapply(covs, .regularize_cov, eps = epsilon)
    centers <- vector("list", length(classes))
    for (i in seq_along(groups)) {
      idx <- groups[[i]]
      C <- covs[idx]
      w <- if (weighting == "distance") .rw_weights(C, epsilon) else rep(1 / length(C), length(C))
      weights[idx, b] <- w
      effective_n[b, i] <- 1 / sum(w^2)
      centers[[i]] <- .rw_mean(C, w, epsilon)
    }
    models[[b]] <- list(centers = centers, basis = basis)
    widths[b] <- ncomps
    fits[[b]] <- project(b, trials)
  }
  # A lower rank in a later band changes the normalization denominator
  # of earlier, wider blocks. Revisit only those blocks, keeping one band
  # of filtered trial signals in memory at a time.
  for (b in which(widths > ncomps)) fits[[b]] <- project(b, filtered(b))
  filters <- lapply(fits, `[[`, "filter")
  features <- lapply(fits, `[[`, "features")
  object <- list(filter = filters, frequency_bands = bands, fs = fs, order = order,
                 channels = channels, classes = classes, ncomps = ncomps,
                 weighting = weighting, multiclass = multiclass,
                 weights = weights, effective_n = effective_n)
  list(features = do.call(cbind, features), object = object)
}

.rw_fbcsp_transform <- function(x, object, epsilon) {
  .check_spd_epsilon(epsilon)
  if (!length(object$filter) || length(object$filter) != length(object$frequency_bands)) {
    stop("RW_FBCSP requires one fitted spatial filter matrix per band.")
  }
  x <- .apply_channel_subset(x, object$channels)
  bank <- .stable_bandpass_bank(object$fs, object$frequency_bands, object$order)
  do.call(cbind, lapply(seq_along(bank), function(b) {
    trials <- lapply(x, function(X) gsignal::filtfilt(bank[[b]], as.matrix(X)))
    .rw_project(trials, object$filter[[b]], object$ncomps)
  }))
}
