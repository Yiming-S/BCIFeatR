# Module: Riemannian geometry utilities on SPD matrices.
# Scope: Mean/log-exp maps, tangent-space conversion, geodesic filtering,
# and manifold-side variable selection used by TS/ACM/Riemannian features.

# An absolute covariance floor depends on whether trials use V or microvolts.
# Set the floor separately for each covariance, before whitening destroys
# its units. This also makes the same matrix regularize identically in
# either argument of a distance.
.check_spd_epsilon <- function(eps) {
  if (!is.numeric(eps) || length(eps) != 1L || !is.finite(eps) ||
      eps <= 0 || eps >= 1) {
    stop("The relative eigenvalue floor must be between 0 and 1.")
  }
}

.spd_eigen <- function(A, eps) {
  .check_spd_epsilon(eps)
  if (!is.matrix(A) || !is.numeric(A) || nrow(A) == 0L ||
      nrow(A) != ncol(A) || any(!is.finite(A))) {
    stop("A covariance must be a finite numeric square matrix.")
  }
  e <- eigen((A + t(A)) / 2, symmetric = TRUE)
  scale <- e$values[1L]
  if (scale <= 0 || min(e$values) < -sqrt(.Machine$double.eps) * scale) {
    stop("A covariance must be positive semidefinite with nonzero variance.")
  }
  floor <- max(eps, .Machine$double.eps) * scale
  e$clipped <- min(e$values) < floor
  e$values <- pmax(e$values, floor)
  e
}

.regularize_cov <- function(A, eps) {
  e <- .spd_eigen(A, eps)
  if (e$clipped) return(e$vectors %*% (t(e$vectors) * e$values))
  (A + t(A)) / 2
}

.spd_roots <- function(A, eps) {
  e <- .spd_eigen(A, eps)
  d <- sqrt(e$values)
  list(sqrt = e$vectors %*% (t(e$vectors) * d),
       inv_sqrt = e$vectors %*% (t(e$vectors) / d))
}

# All callers supply an already regularized matrix. Whitening can square
# the condition number, so a second eigenvalue floor would bias the log.
.whitened_log_eigen <- function(A, W, product = W %*% A %*% W) {
  C <- (product + t(product)) / 2
  if (all(is.finite(C))) {
    e <- eigen(C, symmetric = TRUE)
    if (e$values[nrow(C)] > sqrt(.Machine$double.eps) * e$values[1L]) {
      return(list(logs = log(e$values), vectors = e$vectors))
    }
  }
  .factor_log_spectrum(A, W, vectors = TRUE)
}

.whitened_log_matrix <- function(A, W, product = W %*% A %*% W) {
  e <- .whitened_log_eigen(A, W, product)
  e$vectors %*% (t(e$vectors) * e$logs)
}

.cov_array <- function(x) {
  if (is.list(x)) {
    if (!length(x) || !is.matrix(x[[1L]])) stop("Expected a non-empty covariance list.")
    p <- nrow(x[[1L]])
    if (!all(vapply(x, function(A) is.numeric(A) && identical(dim(A), c(p, p)),
                    logical(1)))) stop("Covariances must have matching square dimensions.")
    # simplify2array() drops dimensions for a list of 1 x 1 matrices.
    x <- array(unlist(x, use.names = FALSE), c(p, p, length(x)))
  }
  d <- dim(x)
  if (!is.numeric(x) || length(d) != 3L || any(d == 0L) || d[1L] != d[2L] ||
      any(!is.finite(x))) stop("Expected finite covariances in a p x p x n array or list.")
  x
}

# Row-major upper triangle. sqrt(2) restores the contribution of each
# off-diagonal element's symmetric counterpart to the Frobenius norm.
.tangent_index <- function(p) {
  ij <- which(upper.tri(diag(p), diag = TRUE), arr.ind = TRUE)
  ij <- ij[order(ij[, 1L], ij[, 2L]), , drop = FALSE]
  list(ij = ij, scale = ifelse(ij[, 1L] == ij[, 2L], 1, sqrt(2)))
}

#' Compute a mean of SPD matrices under a chosen Riemannian metric.
#'
#' @param cov_matrices 3D array (p x p x n) or list of SPD matrices.
#' @param max_iterations Maximum number of fixed-point updates (affine-invariant only).
#' @param epsilon Minimum covariance eigenvalue relative to the largest one.
#' @param tol Convergence threshold for the norm of the mean tangent step.
#' @param metric One of `"euclid"` (arithmetic mean, fastest — default),
#'   `"logeuclid"` (matrix-log arithmetic mean, closed form), or
#'   `"riemann"` (affine-invariant Fréchet mean, iterative).
#' @return SPD matrix representing the manifold mean.
#' @examples
#' set.seed(1)
#' covs <- replicate(6, crossprod(matrix(rnorm(100 * 3), 100, 3)) / 100,
#'                   simplify = FALSE)
#' riemannian_mean(simplify2array(covs), metric = "logeuclid")
#' @export
riemannian_mean <- function(cov_matrices, max_iterations = 30, epsilon = 1e-5,
                            metric = c("euclid", "logeuclid", "riemann"),
                            tol = 1e-8) {
  metric <- match.arg(metric)
  .check_spd_epsilon(epsilon)
  cov_matrices <- .cov_array(cov_matrices)
  m <- dim(cov_matrices)[3]
  n <- dim(cov_matrices)[1]

  if (metric == "euclid") {
    P <- rowMeans(cov_matrices, dims = 2L)
    return((P + t(P)) / 2)
  }

  if (metric == "logeuclid") {
    # log-Euclidean: closed-form, one eigen per trial, no iteration.
    Lsum <- matrix(0, n, n)
    for (i in seq_len(m)) {
      Ci  <- (cov_matrices[, , i] + t(cov_matrices[, , i])) / 2
      ei  <- .spd_eigen(Ci, epsilon)
      lam <- log(ei$values)
      Lsum <- Lsum + ei$vectors %*% (t(ei$vectors) * lam)
    }
    Lmean <- Lsum / m
    Lmean <- (Lmean + t(Lmean)) / 2
    eL <- eigen(Lmean, symmetric = TRUE)
    out <- eL$vectors %*% (t(eL$vectors) * exp(eL$values))
    return((out + t(out)) / 2)
  }

  # metric == "riemann": affine-invariant Fréchet mean.
  if (!.is_positive_intish_scalar(max_iterations) || !is.numeric(tol) ||
      length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("max_iterations must be a positive integer and tol must be positive.")
  }
  for (i in seq_len(m)) {
    cov_matrices[, , i] <- .regularize_cov(matrix(cov_matrices[, , i], n, n), epsilon)
  }
  tangent_step <- function(P) {
    roots <- .spd_roots(P, epsilon)
    W <- roots$inv_sqrt
    S <- matrix(0, n, n)
    for (i in seq_len(m)) {
      S <- S + .whitened_log_matrix(matrix(cov_matrices[, , i], n, n), W)
    }
    S <- S / m
    list(roots = roots, S = S, norm = sqrt(sum(S * S)))
  }

  # A unit step can oscillate when different trials have strongly elongated
  # covariances with different principal directions. Backtrack until the
  # norm of the mean log map decreases, reusing the accepted tangent step.
  P_omega <- rowMeans(cov_matrices, dims = 2L)
  current <- tangent_step(P_omega)
  step <- 1
  for (iteration in seq_len(max_iterations)) {
    if (current$norm < tol) break
    repeat {
      candidate <- exp_map(current$roots, step * current$S)
      trial <- tangent_step(candidate)
      if (trial$norm < tol || trial$norm <= (1 - step / 2) * current$norm) break
      step <- step / 2
      if (step < sqrt(.Machine$double.eps)) {
        warning("The affine-invariant mean stalled before reaching tol.")
        return((P_omega + t(P_omega)) / 2)
      }
    }
    P_omega <- candidate
    current <- trial
    step <- min(1, 1.5 * step)
  }
  if (current$norm >= tol) warning("The affine-invariant mean reached max_iterations before tol.")
  (P_omega + t(P_omega)) / 2
}

#' Apply the affine-invariant logarithmic map to an SPD matrix.
#'
#' @param P_omega Reference SPD matrix or list containing `inv_sqrt`.
#' @param P_i SPD matrix to be mapped to tangent space at `P_omega`.
#' @param eps Minimum covariance eigenvalue relative to the largest one.
#' @return Symmetric matrix of whitened tangent coordinates for [exp_map()].
#' @export
log_map <- function(P_omega, P_i, eps = 1e-12) {
  if (is.list(P_omega)) {
    inv_sqrt_P <- P_omega$inv_sqrt
  } else {
    inv_sqrt_P <- .spd_roots(P_omega, eps)$inv_sqrt
  }
  Pi   <- .regularize_cov(P_i, eps)
  L <- .whitened_log_matrix(Pi, inv_sqrt_P)
  (L + t(L)) / 2
}

#' Apply the affine-invariant exponential map from tangent to SPD space.
#'
#' @param P_omega Reference SPD matrix or list with `sqrt`.
#' @param S_i Whitened tangent matrix returned by [log_map()].
#' @param eps Relative eigenvalue floor used for the reference in [log_map()].
#' @return SPD matrix on the manifold.
#' @export
exp_map <- function(P_omega, S_i, eps = 1e-12) {
  if (is.list(P_omega)) {
    sqrt_P_omega <- P_omega[["sqrt"]]
  } else {
    sqrt_P_omega <- .spd_roots(P_omega, eps)$sqrt
  }
  eig_w <- eigen((S_i + t(S_i)) / 2, symmetric = TRUE)
  exp_w <- eig_w$vectors %*% (t(eig_w$vectors) * exp(eig_w$values))
  out <- sqrt_P_omega %*% exp_w %*% sqrt_P_omega
  if (any(!is.finite(out))) stop("Exponential map overflowed. Check the tangent input.")
  (out + t(out)) / 2
}

#' Estimate FGDA filter weights in tangent space.
#'
#' @param cov_matrices List of SPD matrices.
#' @param labels Class labels aligned with `cov_matrices`.
#' @param epsilon Minimum covariance eigenvalue relative to the largest one.
#' @param metric Mean metric used for the tangent reference.
#' @return List with `W_tilde` discriminant directions in [map_2_tangent_space()]
#'   coordinates and the reference roots `P_omega` for [geodesic_filtering()].
#' @export
fgda_filters <- function(cov_matrices, labels, epsilon = 1e-6,
                         metric = c("euclid", "logeuclid", "riemann")) {
  metric <- match.arg(metric)
  ntrials <- length(labels)
  if (length(cov_matrices) != ntrials || anyNA(labels) || length(unique(labels)) < 2L) {
    stop("FGDA requires one label per covariance and at least two classes.")
  }
  tg <- map_2_tangent_space(cov_matrices, epsilon = epsilon, metric = metric)
  P_omega <- .spd_roots(tg$P_omega, epsilon)
  S_tilde <- tg$S
  nfeats <- nrow(S_tilde)
  unique_labels <- unique(labels)
  nclass <- length(unique_labels)
  class_mean <- matrix(0, nfeats, nclass)
  for (k in 1:nclass) {
    class_mean[, k] <- rowMeans(S_tilde[, labels == unique_labels[k], drop = FALSE])
  }
  # Generalized eigenproblem between between-class and within-class scatter.
  Sigma_b <- cov(t(class_mean))
  S_centered <- S_tilde - class_mean[, match(labels, unique_labels), drop = FALSE]
  Sigma_w <- tcrossprod(S_centered) / ntrials
  # Apply Ledoit-Wolf-style shrinkage directly to the scatter matrix.
  trSw <- sum(diag(Sigma_w))
  mu_w <- trSw / nfeats
  Sigma_w <- (1 - 1 / ntrials) * Sigma_w
  diag(Sigma_w) <- diag(Sigma_w) + (1 / ntrials) * mu_w
  # Replace geigen(Sigma_b, Sigma_w) with a Cholesky-whitened standard eigen.
  # Solves Sigma_b v = lambda Sigma_w v by forming M = (U')^{-1} Sigma_b U^{-1}
  # where U is the upper-triangular Cholesky factor of Sigma_w (U' U = Sigma_w),
  # recovering eigenvectors v = U^{-1} w. Substantially faster than geigen for
  # the sizes produced by ACM/TS and keeps the hot path free of geigen deps.
  Sigma_w_sym <- (Sigma_w + t(Sigma_w)) / 2
  U <- tryCatch(chol(Sigma_w_sym), error = function(e) {
    diag(Sigma_w_sym) <- diag(Sigma_w_sym) + epsilon
    chol(Sigma_w_sym)
  })
  invU <- backsolve(U, diag(nrow(U)))
  M    <- crossprod(invU, Sigma_b) %*% invU
  M    <- (M + t(M)) / 2
  eig  <- eigen(M, symmetric = TRUE)
  ncomps <- min(nclass - 1, nfeats)
  keep   <- head(order(eig$values, decreasing = TRUE), ncomps)
  Wtilde <- invU %*% eig$vectors[, keep, drop = FALSE]
  Wtilde <- sweep(Wtilde, 2, sqrt(colSums(Wtilde^2)), "/")
  
  list(W_tilde = Wtilde, P_omega = P_omega)
}

#' Apply geodesic feature filtering and map back to SPD.
#'
#' @param P_x Input SPD matrix.
#' @param P_omega Reference manifold point.
#' @param W_tilde Vector of coordinate weights, or a matrix whose columns
#'   span the subspace to retain. Uses the row-major upper triangle with
#'   scaled off-diagonal entries returned by [map_2_tangent_space()].
#' @param epsilon Minimum covariance eigenvalue relative to the largest one.
#' @return Filtered SPD matrix.
#' @export
geodesic_filtering <- function(P_x, P_omega, W_tilde, epsilon = 1e-6) {
  roots <- if (is.list(P_omega)) P_omega else .spd_roots(P_omega, epsilon)
  S_x <- log_map(roots, P_x, eps = epsilon)
  idx <- .tangent_index(nrow(S_x))
  vec_S_x <- S_x[idx$ij] * idx$scale
  if (!is.numeric(W_tilde) || any(!is.finite(W_tilde))) {
    stop("W_tilde must contain finite numeric weights.")
  }
  if (is.matrix(W_tilde)) {
    if (nrow(W_tilde) != length(vec_S_x)) {
      stop("W_tilde rows must match upper-tri length.")
    }
    # Orthogonal projection also works for nonorthogonal FGDA directions.
    Q <- qr(W_tilde)
    filtered <- if (Q$rank == 0L) numeric(length(vec_S_x)) else qr.fitted(Q, vec_S_x)
  } else {
    if (length(W_tilde) != length(vec_S_x)) {
      stop("W_tilde length must match upper-tri length.")
    }
    filtered <- vec_S_x * W_tilde
  }
  S_x[idx$ij] <- filtered / idx$scale
  S_x[lower.tri(S_x)] <- t(S_x)[lower.tri(S_x)]
  exp_map(roots, S_x, eps = epsilon)
}

#' Compute affine-invariant Riemannian distance between two SPD matrices.
#'
#' @param A First SPD matrix.
#' @param B Second SPD matrix.
#' @param eps Minimum covariance eigenvalue relative to the largest one.
#' @return Scalar geodesic distance.
#' @examples
#' set.seed(1)
#' A <- crossprod(matrix(rnorm(100 * 3), 100, 3))
#' B <- crossprod(matrix(rnorm(100 * 3), 100, 3))
#' riemannian_distance(A, B)
#' @export
riemannian_distance <- function(A, B, eps = 1e-12) {
  # Whitening-based formulation: d(A,B)^2 = sum(log eig(B^{-1/2} A B^{-1/2})^2).
  # Avoids the generalized eigenproblem (geigen) which is markedly slower on
  # moderate-sized SPD matrices and often unavailable in lean runtimes.
  inv_sqrt_B <- .spd_roots(B, eps)$inv_sqrt
  .distance_to_reference(.regularize_cov(A, eps), inv_sqrt_B)
}

.distance_to_reference <- function(A, inv_sqrt_B) {
  W <- inv_sqrt_B %*% A %*% inv_sqrt_B
  W <- (W + t(W)) / 2
  if (all(is.finite(W))) {
    ew <- eigen(W, symmetric = TRUE, only.values = TRUE)$values
    if (ew[length(ew)] > sqrt(.Machine$double.eps) * ew[1L]) {
      return(sqrt(sum(log(ew)^2)))
    }
  }

  sqrt(sum(.factor_log_spectrum(A, inv_sqrt_B, vectors = FALSE)$logs^2))
}

.factor_log_spectrum <- function(A, inv_sqrt_B, vectors) {
  # W is the Gram matrix of chol(A) %*% B^(-1/2). Its smallest eigenvalues
  # can lose most of their precision or be rounded to zero. Work on the
  # factor directly, restoring both scale factors in log units.
  a <- max(abs(A))
  b <- max(abs(inv_sqrt_B))
  R <- tryCatch(chol(A / a), error = function(e) {
    # At the machine-precision floor the reconstructed covariance may no
    # longer be positive definite to Cholesky precision.
    .spd_roots(A / a, .Machine$double.eps)$sqrt
  })
  s <- svd(R %*% (inv_sqrt_B / b), nu = 0L, nv = if (vectors) ncol(A) else 0L)
  list(logs = 2 * log(s$d) + log(a) + 2 * log(b), vectors = s$v)
}

#' Map SPD matrices to upper-triangular tangent-space vectors.
#'
#' @param cov_matrices List of SPD matrices.
#' @param epsilon Minimum covariance eigenvalue relative to the largest one.
#' @param P_omega Optional manifold reference; if NULL it is estimated from data.
#' @param metric Mean metric passed to `riemannian_mean()` when `P_omega` is NULL.
#'   Defaults to `"euclid"` (arithmetic mean).
#' @return List with tangent coordinates `S` (d x n) and reference `P_omega`.
#'   Coordinates follow the upper triangle in row-major order, with
#'   off-diagonal entries multiplied by the square root of two.
#' @examples
#' set.seed(1)
#' covs <- lapply(1:6, function(i) crossprod(matrix(rnorm(100 * 3), 100, 3)) / 100)
#' tg <- map_2_tangent_space(covs)
#' dim(tg$S)
#' @export
map_2_tangent_space <- function(cov_matrices, epsilon = 1e-12, P_omega = NULL,
                                metric = c("euclid", "logeuclid", "riemann")) {
  metric <- match.arg(metric)
  if (!is.list(cov_matrices)) stop("cov_matrices must be a list.")
  C_arr <- .cov_array(cov_matrices)
  n_trials <- dim(C_arr)[3L]
  p <- dim(C_arr)[1L]
  d <- p * (p + 1) / 2

  if (is.null(P_omega)) {
    P_omega <- riemannian_mean(C_arr, epsilon = epsilon, metric = metric)
  }
  inv_sqrt <- .spd_roots(P_omega, epsilon)$inv_sqrt
  if (nrow(inv_sqrt) != p) stop("Tangent reference and covariance dimensions differ.")
  idx <- .tangent_index(p)
  for (i in seq_len(n_trials)) {
    C_arr[, , i] <- .regularize_cov(cov_matrices[[i]], epsilon)
  }

  # Batched two-sided whitening: compute W_i = inv_sqrt %*% C_i %*% inv_sqrt
  # across all trials using two large GEMM calls, then eigen-decompose each
  # whitened slice individually. This collapses 2 x n_trials small GEMMs
  # into 2 large ones, which BLAS handles much faster on ACM-sized matrices.
  C_left <- inv_sqrt %*% matrix(C_arr, p, p * n_trials)       # (p, p*n)
  C_left_arr <- array(C_left, c(p, p, n_trials))
  # Right multiply by inv_sqrt: reshape so each trial's rows become columns,
  # then another single GEMM completes the two-sided whitening.
  C_left_perm <- aperm(C_left_arr, c(2, 1, 3))                # (p, p, n)
  rhs_mat <- inv_sqrt %*% matrix(C_left_perm, p, p * n_trials)
  W_arr <- aperm(array(rhs_mat, c(p, p, n_trials)), c(2, 1, 3))

  S <- matrix(NA_real_, nrow = d, ncol = n_trials)
  for (i in seq_len(n_trials)) {
    L <- .whitened_log_matrix(matrix(C_arr[, , i], p, p), inv_sqrt,
                              matrix(W_arr[, , i], p, p))
    S[, i] <- L[idx$ij] * idx$scale
  }

  list(S = S, P_omega = P_omega)
}

#' Screen tangent coordinates with Benjamini-Hochberg adjusted p-values.
#'
#' A one-sample t-test compares each original coordinate's mean to zero.
#' Constant rows and rows with fewer than two observations receive p = 1.
#' This exploratory screen does not test differences between class labels.
#'
#' @param S Tangent feature matrix (d x n).
#' @param fdr_level Benjamini-Hochberg threshold.
#' @return List with filtered `S`, selected feature `indices`, and
#'   `adjusted_p` for every input coordinate.
#' @export
variable_selection <- function(S, fdr_level = .05) {
  if (!is.matrix(S) || !is.numeric(S) || !length(S) || any(!is.finite(S))) {
    stop("S must be a non-empty finite numeric matrix.")
  }
  if (!is.numeric(fdr_level) || length(fdr_level) != 1L || !is.finite(fdr_level) ||
      fdr_level < 0 || fdr_level > 1) stop("fdr_level must lie in [0, 1].")
  p_values <- apply(S, 1L, function(x) {
    if (length(x) < 2L || min(x) == max(x)) return(1)
    tryCatch(t.test(x)$p.value, error = function(e) 1)
  })
  adjusted_p <- p.adjust(p_values, method = "BH")
  selected_indices <- which(adjusted_p < fdr_level)
  list(S = S[selected_indices, , drop = FALSE], indices = selected_indices,
       adjusted_p = adjusted_p)
}

#' Screen manifold variables at a fixed threshold.
#'
#' @param cov_matrices List of SPD matrices.
#' @param fdr_level Threshold passed to [variable_selection()].
#' @param max_fdr Compatibility argument. The threshold is no longer increased.
#' @param min_features If fewer coordinates pass, leave all coordinates unchanged.
#' @param epsilon Minimum covariance eigenvalue relative to the largest one.
#' @param metric Mean metric used for the tangent reference.
#' @return List with reference `P_omega`, binary selector `W_tilde`, indices
#'   passing the screen (`indices`), and `fallback`, which is true when the
#'   filter passes all coordinates because too few passed the screen.
#' @export
riem_var_select <- function(cov_matrices, fdr_level = .05,
                            max_fdr = 0.9, min_features = 3,
                            epsilon = 1e-6,
                            metric = c("euclid", "logeuclid", "riemann")) {
  if (!is.numeric(min_features) || length(min_features) != 1L ||
      !is.finite(min_features) || min_features < 0 || min_features != floor(min_features)) {
    stop("min_features must be a non-negative integer.")
  }
  tg <- map_2_tangent_space(cov_matrices, epsilon = epsilon, metric = match.arg(metric))
  indices <- variable_selection(tg$S, fdr_level)$indices
  fallback <- length(indices) < min_features
  W_tilde <- numeric(nrow(tg$S))
  W_tilde[indices] <- 1
  if (fallback) W_tilde[] <- 1
  list(P_omega = tg$P_omega, W_tilde = W_tilde, indices = indices, fallback = fallback)
}
