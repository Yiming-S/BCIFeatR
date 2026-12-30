# Module: Markov-Switching VAR (MSVAR) estimation engine (vendored).
# Scope: EM estimation (Hamilton/Kim switching Kalman filter-smoother E-step,
# closed-form weighted-least-squares M-step) of Markov-switching vector
# autoregressions, plus initialization and Viterbi decoding. Powers the
# "MSVAR" feature and the msvar_train()/msvar_predict() classifier.
#
# Provenance: adapted from the Degras Lab 'msvar' source by David Degras,
# Chee-Ming Ting, and Hernando Ombao. Method reference:
#   D. Degras, C.-M. Ting, H. Ombao (2022). "Markov-switching state-space
#   models with applications to neuroimaging." Computational Statistics &
#   Data Analysis.
# Vendored changes: MASS::ginv replaced by an internal SVD pseudo-inverse
# (.ginv); the optional foreach/%dopar% parallel path removed (sequential
# only); an uninitialized `LLflag` initialized to 0; a stray `w` -> `weights`
# fix in init_msvar; control parameters extracted explicitly instead of via
# assign(). All functions here are package-internal except fit_var(), which is
# exported.

# Moore-Penrose pseudo-inverse via SVD (drop-in for MASS::ginv).
.ginv <- function(X, tol = sqrt(.Machine$double.eps)) {
  X <- as.matrix(X)
  s <- svd(X)
  pos <- s$d > max(tol * s$d[1], 0)
  if (!any(pos)) return(matrix(0, ncol(X), nrow(X)))
  s$v[, pos, drop = FALSE] %*% ((1 / s$d[pos]) * t(s$u[, pos, drop = FALSE]))
}

# Companion-matrix stability test for a VAR coefficient block.
check_stable_var <- function(A, p) {
  n <- nrow(A)
  companion_matrix <- matrix(0, n * p, n * p)
  companion_matrix[1:n, ] <- A
  if (p > 1) {
    companion_matrix[(n + 1):(n * p), 1:(n * (p - 1))] <- diag(n * (p - 1))
  }
  if (any(is.infinite(companion_matrix) | is.na(companion_matrix))) return(FALSE)
  eigenvalues <- eigen(companion_matrix, only.values = TRUE)$values
  all(Mod(eigenvalues) < 1)
}

# Random contiguous segments [start, end] within 1:tt (length-biased sampling).
rand_segments <- function(tt, minlen = 1, maxlen = tt, nsegments = 100) {
  tt <- as.integer(tt)
  minlen <- as.integer(minlen)
  maxlen <- as.integer(maxlen)
  prob <- (tt - minlen + 1):(tt - maxlen + 1)
  len <- if (minlen == maxlen) minlen else sample(minlen:maxlen, nsegments, TRUE, prob)
  start <- ceiling(runif(nsegments) * (tt - len + 1))
  start[start == 0] <- 1
  start <- as.integer(start)
  end <- start + len - 1
  cbind(start, end)
}

# Stratify the old sampling law over lengths (one vote per feasible interval).
# Each stratum contributes a representative length and windows at evenly
# spaced positions, including the two endpoints. Merge repeated lengths before
# placing windows so rounding cannot give a duplicate window extra votes.
.msvar_grid <- function(tt, minlen, maxlen, nsegments) {
  lengths <- minlen:maxlen
  count <- tt - lengths + 1
  strata <- min(length(lengths), floor(sqrt(nsegments)))
  q <- (seq_len(strata) - 0.5) / strata
  representative <- lengths[1L + findInterval(q, cumsum(count) / sum(count))]
  budget <- diff(round(seq(0, nsegments, length.out = strata + 1L)))
  windows <- lapply(unique(representative), function(len) {
    places <- tt - len + 1L
    k <- min(places, sum(budget[representative == len]))
    start <- as.integer(round(seq(1, places, length.out = k)))
    cbind(start = start, end = as.integer(start + len - 1L))
  })
  do.call(rbind, windows)
}

.msvar_no_segments <- function(reason) {
  stop(errorCondition(reason, class = "msvar_no_segments"))
}

#' Fit a least-squares vector autoregression VAR(p).
#'
#' Ordinary-least-squares VAR(p) estimate of the stacked coefficient matrix,
#' innovation covariance, and mean of a multivariate series, with a
#' pseudo-inverse fallback for rank-deficient designs and a scale-relative
#' eigenvalue floor on the innovation covariance.
#'
#' @param y Numeric matrix (`samples x channels`); a vector is treated as a
#'   single channel.
#' @param p Autoregressive order; a positive integer with `p < nrow(y)`.
#' @param subset Optional integer index of rows to use as regression targets;
#'   defaults to all rows after the first `p`.
#' @return List with `theta` (`mu` length-`n`, `A` `n x (n*p)` stacked
#'   coefficients, `Q` `n x n` innovation covariance), the log-likelihood `LL`,
#'   and pseudo-`R2`; with attributes `model = "var"` and `length = nrow(y)`.
#'   Returns `NULL` when the usable target set is empty.
#' @references D. Degras, C.-M. Ting, H. Ombao (2022). Markov-switching
#'   state-space models with applications to neuroimaging. CSDA.
#' @examples
#' set.seed(1)
#' y <- matrix(rnorm(500 * 2), 500, 2)
#' fit <- fit_var(y, p = 1)
#' fit$theta$A
#' @export
fit_var <- function(y, p, subset = NULL) {
  if (!.is_positive_intish_scalar(p) || p >= NROW(y)) {
    stop("`p` must be a positive integer smaller than the sample count.")
  }
  p <- as.integer(p)
  if (!is.matrix(y)) dim(y) <- c(length(y), 1)
  dimy <- dim(y)
  n <- dimy[2]

  if (is.null(subset)) {
    subset0 <- 1:p
    subset <- (p + 1):nrow(y)
  } else {
    subset <- as.integer(subset)
    subset <- subset[(subset > 0) & (subset <= nrow(y))]
    subset0 <- subset[subset <= p]
    subset <- subset[subset > p]
  }
  tt0 <- length(subset0)
  tt <- length(subset)
  if (tt == 0) return(NULL)

  x <- matrix(0, tt, n * p)
  for (l in 1:p) x[, ((l - 1) * n + 1):(l * n)] <- y[subset - l, ]
  y0 <- y[subset0, , drop = FALSE]
  y <- y[subset, , drop = FALSE]
  ybar <- colMeans(y)
  xbar <- colMeans(x)

  # Center before forming cross-products to avoid subtracting large offsets.
  xc <- sweep(x, 2, xbar, "-")
  yc <- sweep(y, 2, ybar, "-")
  xtx <- crossprod(xc) / tt
  xty <- crossprod(xc, yc) / tt
  A <- tryCatch(t(solve(xtx, xty)), error = function(e) NULL)
  if (is.null(A)) {
    eig <- eigen(xtx, TRUE)
    eigvals <- eig$values
    lb <- max(0, 1e-8 * eigvals[1])
    keep <- which(eigvals > lb)
    if (length(keep) == 0) {
      A <- matrix(0, n, n * p)
    } else {
      eigvals <- eigvals[keep]
      eigvecs <- eig$vectors[, keep, drop = FALSE]
      A <- crossprod(xty, eigvecs) %*% (t(eigvecs) / eigvals)
    }
  }

  # Working with the residuals directly also preserves small innovations
  # when a smooth signal is almost entirely explained by its lags.
  residuals <- yc - tcrossprod(xc, A)
  Q <- crossprod(residuals) / tt
  eig <- eigen(Q, TRUE)
  eigvals <- eig$values
  lb <- max(.Machine$double.xmin, 1e-8 * eigvals[1],
            .Machine$double.eps * max(colMeans(yc^2)))
  if (eigvals[n] < lb) {
    eigvals <- pmax(eigvals, lb)
    eigvecs <- eig$vectors
    Q <- eigvecs %*% (eigvals * t(eigvecs))
  }

  mu <- ybar - A %*% xbar
  logdetQ <- sum(log(eigvals))
  ss0 <- if (tt0 == 0) 0 else sum(y0^2)
  # The usual n * tt shortcut fails if Q was regularized.
  mahalanobis <- sum(backsolve(chol(Q), t(residuals), transpose = TRUE)^2)
  nLL <- (n * (tt + tt0) * log(2 * pi)) + ss0 + (tt * logdetQ) + mahalanobis
  sse <- ss0 + sum(residuals^2)
  if (tt0 == 0) {
    sst <- sum(y^2) - tt * sum(ybar^2)
  } else {
    ybar <- (tt0 / (tt0 + tt)) * colMeans(y0) + (tt / (tt0 + tt)) * ybar
    sst <- sum(y0^2, y^2) - (tt0 + tt) * sum(ybar^2)
  }

  out <- list(theta = list(mu = mu, A = A, Q = Q), LL = -nLL / 2, R2 = 1 - sse / sst)
  attr(out, "model") <- "var"
  attr(out, "length") <- dimy[1]
  out
}

# Multiplying lag l by c^l multiplies every companion root by c. This works
# even if the coefficient matrix has no invertible eigenvector basis.
.msvar_stabilize <- function(A, p, limit = 0.99) {
  if (!is.matrix(A) || !is.numeric(A) || !nrow(A) || any(!is.finite(A)) ||
      !.is_positive_intish_scalar(p) || ncol(A) != nrow(A) * p) {
    stop("Expected a finite n by (n * p) VAR coefficient matrix.")
  }
  if (!is.numeric(limit) || length(limit) != 1L || !is.finite(limit) ||
      limit <= 0 || limit >= 1) stop("limit must be strictly between 0 and 1.")
  n <- nrow(A)
  companion <- matrix(0, n * p, n * p)
  companion[seq_len(n), ] <- A
  if (p > 1L) {
    idx <- seq_len(n * (p - 1L))
    companion[cbind(n + idx, idx)] <- 1
  }
  radius <- max(Mod(eigen(companion, only.values = TRUE)$values))
  if (radius <= limit) return(A)
  sweep(A, 2L, rep((limit / radius)^seq_len(p), each = n), "*")
}

# M-step VAR stability regularizer. A mean of stable VAR coefficients need
# not be stable, so a pooled initial value must also pass the stability test.
regularize_A <- function(A, eigvals, sum_MPb, sum_MCP, A_old, Q_old) {
  n <- nrow(A)
  p <- ncol(A) / n
  Q_old <- matrix(Q_old, n, n)
  A_best <- if (check_stable_var(A_old, p)) A_old else .msvar_stabilize(A_old, p)
  invQA <- solve(Q_old, A_best)
  objective_best <- sum(invQA * (A_best %*% sum_MPb)) - 2 * sum(invQA * sum_MCP)

  cc <- .99 / max(abs(eigvals))
  Aj <- A
  dim(Aj) <- c(n, n, p)
  for (l in 1:p) Aj[, , l] <- cc^l * Aj[, , l]
  dim(Aj) <- c(n, n * p)
  invQA <- solve(Q_old, Aj)
  objective <- sum(invQA * (Aj %*% sum_MPb)) - 2 * sum(invQA * sum_MCP)
  if (objective < objective_best) {
    objective_best <- objective
    A_best <- Aj
  }

  if (p == 1) {
    eigA <- eigen(A)
    nrm <- abs(eigA$values)
    shrink <- (nrm > .99)
    eigA$values[shrink] <- eigA$values[shrink] * (.99 / nrm[shrink])
    # With repeated or nearly defective roots, retain the stable candidate
    # above rather than inverting a numerically singular basis.
    invV <- tryCatch({
      if (rcond(eigA$vectors) > sqrt(.Machine$double.eps)) solve(eigA$vectors)
    }, error = function(e) NULL)
    if (is.null(invV)) return(A_best)
    Aj <- Re(eigA$vectors %*% diag(eigA$values, n) %*% invV)
    if (!check_stable_var(Aj, p)) return(A_best)
    invQA <- solve(Q_old, Aj)
    objective <- sum(invQA * (Aj %*% sum_MPb)) - 2 * sum(invQA * sum_MCP)
    if (objective < objective_best) {
      objective_best <- objective
      A_best <- Aj
    }
  }
  A_best
}

# M-step: closed-form regime-wise updates of (mu, A, Q, Pi, Z) from the
# weighted sufficient statistics accumulated in the E-step.
M_var <- function(Ms, sum_MCP, sum_MP, sum_MPb, sum_Ms2, xbar, ybar,
                  theta_prev = NULL, fixed, init, verbose) {
  M <- ncol(Ms)
  tt <- nrow(Ms)
  n <- nrow(sum_MP)
  p <- ncol(sum_MCP) / n
  sum_M <- colSums(Ms[(p + 1):tt, , drop = FALSE])

  # The caller centers both X and Y by regime. For a fixed intercept b,
  # regression instead uses X and Y - b without estimating another offset.
  # Restore the mean terms in all three weighted cross-products, including
  # the response moment needed for Q when both b and A are fixed.
  if (!is.null(fixed$mu) && (is.null(fixed$A) || is.null(fixed$Q))) {
    for (j in seq_len(M)) {
      dx <- xbar[, j]
      dy <- ybar[, j] - fixed$mu[, j]
      sum_MPb[, , j] <- sum_MPb[, , j] + sum_M[j] * tcrossprod(dx)
      sum_MCP[, , j] <- sum_MCP[, , j] + sum_M[j] * tcrossprod(dy, dx)
      sum_MP[, , j] <- sum_MP[, , j] + sum_M[j] * tcrossprod(dy)
    }
  }

  if (is.null(theta_prev)) {
    Abig <- array(0, dim = c(n, n, p, M))
    Abig[, , 1, ] <- rep(diag(.99, n), M)
    theta_prev <- list(A = Abig,
                       Q = array(rep(diag(n), M), c(n, n, M)),
                       mu = matrix(0, n, M), Pi = rep(1 / M, M),
                       Z = matrix(1 / M, M, M))
  }

  if (is.null(fixed$A)) {
    A <- array(0, dim = c(n, n * p, M))
    for (j in 1:M) {
      yx <- matrix(sum_MCP[, , j], n, n * p)
      xx <- matrix(sum_MPb[, , j], n * p, n * p)
      Aj <- tryCatch(t(solve(xx, t(yx))),
                     error = function(e) NULL)
      if (is.null(Aj) || any(is.nan(Aj) | is.infinite(Aj)))
        Aj <- yx %*% .ginv(xx)
      Aj[!is.finite(Aj)] <- 0          # empty/degenerate regime -> zero coefficients
      A[, , j] <- Aj
    }
    Abig <- matrix(0, n * p, n * p)
    if (p > 1) Abig[cbind((n + 1):(n * p), 1:(n * (p - 1)))] <- 1
    for (j in 1:M) {
      Abig[1:n, ] <- A[, , j]
      eigvals <- abs(eigen(Abig, FALSE, TRUE)$values)
      if (any(abs(eigvals) > .99)) {
        if (verbose) {
          warning(paste0("Eigenvalues of A", j, " greater than 0.99. Regularizing."),
                  immediate. = TRUE)
        }
        A_old <- matrix(theta_prev$A[, , , j], n, n * p)
        Q_old <- theta_prev$Q[, , j]
        A[, , j] <- regularize_A(matrix(A[, , j], n), eigvals, sum_MPb[, , j],
                                 matrix(sum_MCP[, , j], n), A_old, Q_old)
      }
    }
  } else {
    A <- fixed$A
    dim(A) <- c(n, n * p, M)
  }

  if (is.null(fixed$Q)) {
    Q <- array(0, dim = c(n, n, M))
    for (j in 1:M) {
      if (!is.finite(sum_M[j]) || sum_M[j] <= 1e-12) { Q[, , j] <- diag(n); next }
      Aj <- matrix(A[, , j], n)
      yx <- matrix(sum_MCP[, , j], n)
      Qj <- (sum_MP[, , j] - tcrossprod(yx, Aj) -
               tcrossprod(Aj, yx) +
               Aj %*% sum_MPb[, , j] %*% t(Aj)) / sum_M[j]
      Q[, , j] <- 0.5 * (Qj + t(Qj))
    }
    for (j in 1:M) {
      eig <- eigen(Q[, , j], TRUE)
      eigvals <- eig$values
      lb <- 1e-8 * max(1, abs(eigvals))
      if (min(eigvals) < lb) {
        eigvals[eigvals < lb] <- lb
        Q[, , j] <- eig$vectors %*% (eigvals * t(eig$vectors))
      }
    }
  } else {
    Q <- fixed$Q
  }

  if (is.null(fixed$mu)) {
    mu <- matrix(0, n, M)
    for (j in 1:M) mu[, j] <- ybar[, j] - matrix(A[, , j], n, n * p) %*% xbar[, j]
  } else {
    mu <- fixed$mu
  }

  t0 <- switch(init, mvn = 1, conditional = p + 1)
  Pi <- if (is.null(fixed$Pi)) Ms[t0, ] else fixed$Pi

  if (is.null(fixed$Z)) {
    Z <- sum_Ms2 / rowSums(sum_Ms2)
    Z[is.nan(Z)] <- 1 / M
  } else {
    Z <- fixed$Z
  }

  dim(A) <- c(n, n, p, M)
  list(mu = mu, A = A, Q = Q, Pi = Pi, Z = Z)
}

# Cluster local VAR fits into M regimes, then assemble a starting theta.
init_msvar <- function(y, M, p, minlen = NULL, maxlen = NULL,
                       nseg = 100L, minclustsize = 1L, cluster = c("mu", "A", "Q"),
                       rmv_outliers = TRUE, init = "mvn",
                       segments = c("random", "deterministic")) {
  init <- match.arg(init, c("mvn", "conditional"))
  method <- match.arg(segments)
  cluster <- match.arg(cluster, several.ok = TRUE)
  if (!is.matrix(y)) dim(y) <- c(length(y), 1)
  tt <- nrow(y)
  n <- ncol(y)

  if (!is.numeric(y) || n < 1L || any(!is.finite(y))) {
    stop("MSVAR initialization requires finite numeric input.")
  }
  if (!.is_positive_intish_scalar(M) || M < 2L) {
    stop("`M` must be an integer >= 2.")
  }
  if (!.is_positive_intish_scalar(p) || tt < p + 2) {
    stop("MSVAR requires a positive integer `p` and at least p + 2 samples.")
  }
  if (!.is_positive_intish_scalar(nseg) || !.is_positive_intish_scalar(minclustsize)) {
    stop("`nseg` and `minclustsize` must be positive integers.")
  }
  if (!isTRUE(rmv_outliers) && !isFALSE(rmv_outliers)) {
    stop("`rmv_outliers` must be TRUE or FALSE.")
  }
  if (is.null(maxlen)) maxlen <- tt
  if (!.is_positive_intish_scalar(maxlen) || maxlen > tt || maxlen <= p) {
    stop("`maxlen` must be an integer greater than p and at most the trial length.")
  }
  if (is.null(minlen)) minlen <- min(5 * n * p, maxlen)
  # A segment starting at the first row needs at least one target after lag p.
  if (!.is_positive_intish_scalar(minlen) || minlen <= p || minlen > maxlen) {
    stop("`minlen` must be an integer satisfying p < minlen <= maxlen.")
  }

  nseg <- max(nseg, 2 * M)
  segments <- if (method == "random") {
    rand_segments(tt, minlen, maxlen, nseg)
  } else {
    .msvar_grid(tt, minlen, maxlen, nseg)
  }
  nseg <- nrow(segments)
  if (nseg < M) .msvar_no_segments("Fewer distinct windows than regimes.")

  mu <- A <- Q <- matrix(, nseg, n)
  mask <- seq(0, by = n, len = n) + (1:n)
  stable <- logical(nseg)
  for (k in 1:nseg) {
    idx <- segments[k, 1]:segments[k, 2]
    thetak <- fit_var(y, p, idx)$theta
    if (rmv_outliers) stable[k] <- check_stable_var(thetak$A, p)
    mu[k, ] <- thetak$mu
    A[k, ] <- thetak$A[mask]
    Q[k, ] <- thetak$Q[mask]
  }

  if (rmv_outliers) {
    err <- paste("Too few (less than 'M') segments to cluster",
                 "after removing those with unstable or outlying estimates.",
                 "\nConsider increasing 'minlen', decreasing 'M' or 'p',",
                 "or setting rmv_outliers = FALSE.")
    keep <- which(stable)
    if (length(keep) < M) .msvar_no_segments(err)
    Amax <- apply(abs(A[keep, , drop = FALSE]), 1, max)
    keep <- keep[Amax <= 3 * median(Amax)]
    if (length(keep) < M) .msvar_no_segments(err)
    Qmax <- apply(abs(Q[keep, , drop = FALSE]), 1, max)
    keep <- keep[Qmax <= 3 * median(Qmax)]
    if (length(keep) < M) .msvar_no_segments(err)
    mu <- mu[keep, , drop = FALSE]
    A <- A[keep, , drop = FALSE]
    Q <- Q[keep, , drop = FALSE]
    segments <- segments[keep, , drop = FALSE]
  }

  xclust <- NULL
  if ("mu" %in% cluster) xclust <- cbind(xclust, mu)
  if ("A" %in% cluster) xclust <- cbind(xclust, A)
  if ("Q" %in% cluster) xclust <- cbind(xclust, Q)
  diss <- dist(xclust, "manhattan")
  dendro <- hclust(diss)
  success <- FALSE
  idx <- NULL
  for (k in M:nrow(segments)) {
    cluster <- cutree(dendro, k)
    freq <- table(cluster)
    idx <- which(freq >= minclustsize)
    if (length(idx) == M) {
      cluster[!is.element(cluster, idx)] <- NA
      success <- TRUE
      break
    }
  }
  if (!success) {
    warning("Could not obtain 'M' clusters with size at least 'minclustsize' ",
            "by hierarchical clustering. Using all M clusters without a size cutoff.")
    # The indices from the last unsuccessful cut do not label this new cut.
    cluster <- cutree(dendro, M)
  }

  segments <- segments[!is.na(cluster), , drop = FALSE]
  cluster <- cluster[!is.na(cluster)]
  cluster <- match(cluster, unique(cluster))
  weights <- matrix(0, tt, M)
  for (j in seq_len(M)) {
    # Each segment contributes one vote from its first through its last sample.
    votes <- segments[cluster == j, , drop = FALSE]
    weights[, j] <- cumsum(tabulate(votes[, 1L], tt) - tabulate(votes[, 2L] + 1L, tt))
  }
  # A small symmetric count keeps every state reachable. It also gives
  # uncovered samples a uniform distribution, including gaps between segments.
  weights <- weights + 1e-6 / M
  weights <- weights / rowSums(weights)
  t0 <- if (init == "conditional") p + 1L else 1L
  sum_Ms2 <- crossprod(weights[t0:(tt - 1L), , drop = FALSE],
                       weights[(t0 + 1L):tt, , drop = FALSE])
  xmat <- matrix(0, tt - p, n * p)
  for (k in 1:p) xmat[, ((k - 1) * n + 1):(k * n)] <- y[(p + 1 - k):(tt - k), ]
  yy <- y[(p + 1):tt, , drop = FALSE]
  yty <- array(dim = c(n, n, M))
  xtx <- array(dim = c(n * p, n * p, M))
  ytx <- array(dim = c(n, n * p, M))
  xbar <- matrix(, n * p, M)
  ybar <- matrix(, n, M)
  for (j in 1:M) {
    wj <- weights[(p + 1):tt, j]
    xbar[, j] <- crossprod(xmat, wj) / sum(wj)
    ybar[, j] <- crossprod(yy, wj) / sum(wj)
    xj <- (xmat - matrix(xbar[, j], tt - p, n * p, byrow = TRUE)) * sqrt(wj)
    yj <- (yy - matrix(ybar[, j], tt - p, n, byrow = TRUE)) * sqrt(wj)
    yty[, , j] <- crossprod(yj)
    xtx[, , j] <- crossprod(xj)
    ytx[, , j] <- crossprod(yj, xj)
  }
  theta <- M_var(Ms = weights, sum_MCP = ytx, sum_MP = yty,
                 sum_MPb = xtx, sum_Ms2 = sum_Ms2, xbar = xbar, ybar = ybar,
                 fixed = NULL, init = init, verbose = FALSE)
  dim(theta$A) <- c(n, n, p, M)
  c(theta, list(weights = weights, clustsize = table(cluster)))
}

# E-step: Kim/Hamilton switching Kalman filter + smoother for one series.
skfs_var <- function(y, M, p, theta, init, smooth = TRUE) {
  tt <- nrow(y)
  n <- ncol(y)
  mu <- theta$mu; A <- theta$A; Q <- theta$Q; Pi <- theta$Pi; Z <- theta$Z

  Mf <- matrix(0, tt, M)
  Ms <- matrix(0, tt, M)
  sum_Ms2 <- matrix(0, M, M)
  Lp <- matrix(0, tt, M)
  LL <- numeric(tt)

  invSqrtQ <- apply(Q, 3, function(x) solve(chol(x)))
  dim(invSqrtQ) <- c(n, n, M)
  logDetInvSqrtQ <- apply(invSqrtQ, 3, function(x) sum(log(diag(x))))
  logDetInvSqrtQ <- logDetInvSqrtQ - (n / 2) * log(2 * pi)

  for (j in 1:M) {
    ej <- y[1:p, , drop = FALSE]
    Lp[1:p, j] <- -0.5 * rowSums(ej^2) - (n / 2) * log(2 * pi)
    ej <- y[(p + 1):tt, ] - matrix(mu[, j], tt - p, n, byrow = TRUE)
    for (k in 1:p) ej <- ej - tcrossprod(y[(p + 1 - k):(tt - k), ], A[, , k, j])
    ej <- ej %*% invSqrtQ[, , j]
    Lp[(p + 1):tt, j] <- -0.5 * rowSums(ej^2) + logDetInvSqrtQ[j]
  }

  # Normalize log forward messages at every time. A state with a very small
  # posterior can become the most likely one later, even with Z = I.
  t0 <- switch(init, mvn = 1L, conditional = p + 1L)
  logZ <- log(Z)
  # Remove common emission offsets first so extreme observations do not
  # round away differences in predicted state probabilities.
  offset <- Lp[, 1L]
  for (j in 2:M) offset <- pmax.int(offset, Lp[, j])
  if (any(!is.finite(offset))) stop("Non-finite MSVAR emission density.")
  emissions <- Lp - offset
  acc <- log(Pi) + emissions[t0, ]
  peak <- max(acc)
  if (!is.finite(peak)) stop("MSVAR has no finite predictive log-density.")
  adjust <- log(sum(exp(acc - peak)))
  LL[t0] <- offset[t0] + (peak + adjust)
  Mf[t0, ] <- (acc - peak) - adjust
  if (M == 2L) {
    # Two log-sums per step, retaining exact zeros as -Inf.
    for (i in (t0 + 1L):tt) {
      a <- Mf[i - 1L, 1L] + logZ[1L, ]
      b <- Mf[i - 1L, 2L] + logZ[2L, ]
      top <- c(max(a[1L], b[1L]), max(a[2L], b[2L]))
      gap <- abs(a - b)
      gap[is.nan(gap)] <- Inf  # both paths into this state are impossible
      acc <- top + log1p(exp(-gap)) + emissions[i, ]
      peak <- max(acc)
      if (!is.finite(peak)) stop("MSVAR has no finite predictive log-density.")
      adjust <- log(sum(exp(acc - peak)))
      LL[i] <- offset[i] + (peak + adjust)
      Mf[i, ] <- (acc - peak) - adjust
    }
  } else {
    for (i in (t0 + 1L):tt) {
      for (j in seq_len(M)) {
        paths <- Mf[i - 1L, ] + logZ[, j]
        peak <- max(paths)
        acc[j] <- if (is.finite(peak)) {
          emissions[i, j] + peak + log(sum(exp(paths - peak)))
        } else -Inf
      }
      peak <- max(acc)
      if (!is.finite(peak)) stop("MSVAR has no finite predictive log-density.")
      adjust <- log(sum(exp(acc - peak)))
      LL[i] <- offset[i] + (peak + adjust)
      Mf[i, ] <- (acc - peak) - adjust
    }
  }
  if (!smooth) return(list(LL = sum(LL)))

  # P(S_t = i | S_{t+1} = j, y_{1:t}) from log forward messages. Normalize
  # before exponentiating. No posterior mass goes to an unreachable state.
  prev <- t0:(tt - 1L)
  next_t <- prev + 1L
  Ms[tt, ] <- exp(Mf[tt, ])
  if (M == 2L) {
    # Vectorize the two conditional distributions across time.
    diff_f <- Mf[prev, 1L] - Mf[prev, 2L]
    odds1 <- diff_f + (logZ[1L, 1L] - logZ[2L, 1L])
    odds2 <- diff_f + (logZ[1L, 2L] - logZ[2L, 2L])
    odds1[is.nan(odds1)] <- 0
    odds2[is.nan(odds2)] <- 0
    b11 <- stats::plogis(odds1)
    b21 <- stats::plogis(-odds1)
    b12 <- stats::plogis(odds2)
    b22 <- stats::plogis(-odds2)
    for (k in rev(seq_along(prev))) {
      i <- prev[k]
      Ms[i, 1L] <- b11[k] * Ms[i + 1L, 1L] + b12[k] * Ms[i + 1L, 2L]
      Ms[i, 2L] <- b21[k] * Ms[i + 1L, 1L] + b22[k] * Ms[i + 1L, 2L]
    }
    sum_Ms2[, 1L] <- crossprod(cbind(b11, b21), Ms[next_t, 1L])
    sum_Ms2[, 2L] <- crossprod(cbind(b12, b22), Ms[next_t, 2L])
  } else {
    for (i in rev(prev)) {
      joint <- Mf[i, ] + logZ
      for (j in seq_len(M)) {
        peak <- max(joint[, j])
        if (is.finite(peak)) {
          w <- exp(joint[, j] - peak)
          joint[, j] <- (w / sum(w)) * Ms[i + 1L, j]
        } else joint[, j] <- 0
      }
      sum_Ms2 <- sum_Ms2 + joint
      Ms[i, ] <- rowSums(joint)
    }
  }

  list(Ms = Ms, LL = sum(LL), sum_Ms2 = sum_Ms2, Lp = Lp)
}

# Decode the modeled time points using log-emissions from skfs_var.
# In conditional mode the first p observations are only lagged inputs.
Viterbi <- function(Pi, Lp, Z, t0 = 1L) {
  lLp <- Lp[t0:nrow(Lp), , drop = FALSE]
  T <- nrow(lLp)
  M <- ncol(Lp)
  lLp <- lLp - apply(lLp, 1L, max)
  logsafe <- function(v) { r <- suppressWarnings(log(v)); r[!is.finite(r)] <- -Inf; r }
  lPi <- logsafe(Pi); lZ <- logsafe(Z)
  delta <- matrix(-Inf, T, M)
  psi <- matrix(1L, T, M)
  delta[1, ] <- lPi + lLp[1, ]
  if (T >= 2) {
    for (t in 2:T) {
      for (j in 1:M) {
        cand <- delta[t - 1, ] + lZ[, j]        # log P(path to i) + log P(i->j)
        cand[is.na(cand)] <- -Inf
        i <- which.max(cand)
        delta[t, j] <- cand[i] + lLp[t, j]
        psi[t, j] <- i
      }
    }
  }
  states <- integer(T)
  states[T] <- which.max(delta[T, ])
  if (T >= 2) for (t in (T - 1):1) states[t] <- psi[t + 1, states[t + 1]]
  c(rep.int(NA_integer_, t0 - 1L), states)
}

# Single-series MSVAR EM. Returns the best-LL iterate's parameters, smoothed
# regime posteriors Ms, Viterbi path x, and log-likelihood LL.
fit_msvar <- function(y, M, p = 1, theta = NULL, control = list()) {
  if (!is.matrix(y)) dim(y) <- c(length(y), 1)
  M <- as.integer(M); stopifnot(M > 0)
  p <- as.integer(p); stopifnot(p > 0); stopifnot(p < nrow(y))

  con <- list(maxit = 1000L, tol = 1e-6, verbose = FALSE, fixed = NULL, init = "mvn")
  idx <- intersect(names(control), names(con))
  if (length(idx) > 0) con[idx] <- control[idx]
  maxit <- con$maxit; tol <- con$tol; verbose <- con$verbose
  fixed <- con$fixed; init <- con$init
  choices <- c("mvn", "conditional")
  idx <- pmatch(init, choices)
  if (is.na(idx)) stop("Please specify 'init' as 'mvn' or 'conditional'.")
  init <- choices[idx]

  tt <- nrow(y); n <- ncol(y)
  LL_best <- LL <- -Inf

  X <- matrix(0, tt - p, p * n)
  for (k in 1:p) X[, ((k - 1) * n + 1):(k * n)] <- y[(p + 1 - k):(tt - k), ]
  sum_MP <- array(0, c(n, n, M))
  sum_MPb <- array(0, c(n * p, n * p, M))
  sum_MCP <- array(0, c(n, n * p, M))

  parnames <- c("mu", "A", "Q", "Pi", "Z")
  if (is.null(theta) && !(all(parnames %in% names(fixed)))) {
    args <- c("minlen", "maxlen", "nseg", "minclustsize", "cluster", "rmv_outliers")
    args <- intersect(args, names(control))
    theta <- if (length(args) == 0) {
      init_msvar(y, M, p, rmv_outliers = FALSE, init = init)
    } else {
      do.call(init_msvar, c(list(y = y, M = M, p = p, init = init), control[args]))
    }
  }
  parnames <- intersect(parnames, names(fixed))
  if (length(parnames) > 0) theta[parnames] <- fixed[parnames]
  theta_best <- theta
  Ms_best <- NULL
  Lp <- NULL

  LLflag <- 0L
  for (it in 1:maxit) {
    LL_prev <- LL
    filtsmooth <- skfs_var(y, M, p, theta, init)
    Ms <- filtsmooth$Ms
    LL <- filtsmooth$LL
    sum_Ms2 <- filtsmooth$sum_Ms2
    if (verbose) cat("Iteration", it, "LL = ", LL, "\n")

    if (LL > LL_best) {
      LL_best <- LL
      theta_best <- theta
      Ms_best <- Ms
      Lp <- filtsmooth$Lp
    }

    progress <- it == 1L || tol == 0 || (LL - LL_prev) >= tol * abs(LL_prev)
    LLflag <- ifelse(progress, 0, LLflag + 1)
    if (LLflag == 5 || it == maxit) break

    sum_Ms <- colSums(Ms[(p + 1):tt, ])
    # Floor the responsibility totals so an empty/collapsed regime (sum_Ms[j] ~ 0)
    # does not produce NaN means; the resulting sufficient statistics then vanish
    # for that regime and M_var falls back to a benign (A = 0, Q = I) update.
    sum_Ms_div <- pmax(sum_Ms, .Machine$double.eps)
    xbar <- crossprod(X, Ms[(p + 1):tt, ]) / matrix(sum_Ms_div, n * p, M, byrow = TRUE)
    ybar <- crossprod(y[(p + 1):tt, ], Ms[(p + 1):tt, ]) / matrix(sum_Ms_div, n, M, byrow = TRUE)
    for (j in 1:M) {
      sqrtwj <- sqrt(Ms[(p + 1):tt, j])
      Xj <- X * sqrtwj
      yj <- y[(p + 1):tt, ] * sqrtwj
      sum_MP[, , j] <- crossprod(yj) - sum_Ms[j] * tcrossprod(ybar[, j])
      sum_MPb[, , j] <- crossprod(Xj) - sum_Ms[j] * tcrossprod(xbar[, j])
      sum_MCP[, , j] <- crossprod(yj, Xj) - sum_Ms[j] * tcrossprod(ybar[, j], xbar[, j])
    }
    # Defensive: never hand non-finite statistics to the M-step solver.
    xbar[!is.finite(xbar)] <- 0; ybar[!is.finite(ybar)] <- 0
    sum_MP[!is.finite(sum_MP)] <- 0
    sum_MPb[!is.finite(sum_MPb)] <- 0
    sum_MCP[!is.finite(sum_MCP)] <- 0
    theta <- M_var(Ms, sum_MCP, sum_MP, sum_MPb, sum_Ms2, xbar, ybar,
                   theta, fixed, init, verbose)
  }

  if (is.null(Ms_best)) Ms_best <- Ms
  if (is.null(Lp)) Lp <- skfs_var(y, M, p, theta_best, init)$Lp
  dim(theta_best$A) <- c(n, n, p, M)
  x <- Viterbi(theta_best$Pi, Lp, theta_best$Z, if (init == "conditional") p + 1L else 1L)
  out <- list(theta = theta_best, x = x, Ms = Ms_best, LL = LL_best, iters = it)
  attr(out, "model") <- "msvar"
  attr(out, "length") <- tt
  out
}

# Multi-series MSVAR EM with a shared model across trials (sequential E-step).
fit_msvar_multi <- function(y, M, p, theta, control = list(),
                            center = TRUE, scale = TRUE, decode = TRUE) {
  stopifnot(is.numeric(y) || is.list(y))
  if (is.list(y)) {
    test <- sapply(y, is.vector) | sapply(y, is.matrix)
    if (!all(test)) stop("All components of list 'y' must be vectors/matrices.")
    test <- sapply(y, NCOL)
    if (!all(test == test[1])) stop("All components of 'y' must share NCOL.")
  }
  M <- as.integer(M); p <- as.integer(p)
  stopifnot(M > 0); stopifnot(p > 0)

  if (is.list(y) && length(y) == 1) return(fit_msvar(y[[1]], M, p, theta, control))
  if (is.numeric(y) && NCOL(y) == 1) return(fit_msvar(y, M, p, theta, control))

  if (is.numeric(y)) {
    ndims <- length(dim(y))
    y <- apply(y, ndims, as.matrix, simplify = FALSE)
  } else {
    test <- sapply(y, is.matrix)
    if (!all(test)) y[!test] <- lapply(y[!test], as.matrix)
  }

  nsubs <- length(y)
  nvars <- NCOL(y[[1]])
  nvols <- sapply(y, NROW)

  if (center || scale) {
    y <- lapply(y, .msvar_scale_trial, center = center, scale = scale)
  }

  con <- list(maxit = 1000L, tol = 1e-6, verbose = FALSE, fixed = NULL, init = "mvn")
  idx <- intersect(names(control), names(con))
  if (length(idx) > 0) con[idx] <- control[idx]
  maxit <- con$maxit; tol <- con$tol; verbose <- con$verbose
  fixed <- con$fixed; init <- con$init
  choices <- c("mvn", "conditional")
  idx <- pmatch(init, choices)
  if (is.na(idx)) stop("Please specify 'init' as 'mvn' or 'conditional'.")
  init <- choices[idx]

  LLbest <- LL <- -Inf
  LLsub <- numeric(nsubs)
  singlePiZ <- (length(theta$Pi) == M)
  t0 <- switch(init, mvn = 1, conditional = p + 1)

  parnames <- intersect(c("A", "Q", "mu", "Pi", "Z"), names(fixed))
  if (length(parnames) > 0) theta[parnames] <- fixed[parnames]
  thetabest <- theta
  best_iteration <- 0L
  Msbest <- NULL; LLsubbest <- LLsub; Lp <- NULL

  LLflag <- 0L
  for (it in 1:maxit) {
    LLprev <- LL
    theta_prev <- theta

    filtsmooth <- vector("list", nsubs)
    for (i in 1:nsubs) {
      thetai <- theta
      if (!singlePiZ) { thetai$Pi <- thetai$Pi[, i]; thetai$Z <- thetai$Z[, , i] }
      filtsmooth[[i]] <- skfs_var(y[[i]], M, p, thetai, init)
    }
    LLsub <- sapply(filtsmooth, "[[", "LL")
    LL <- sum(LLsub)
    Ms <- lapply(filtsmooth, "[[", "Ms")
    if (verbose) cat("\nIteration", it, "LL = ", LL)

    if (LL > LLbest) {
      LLsubbest <- LLsub; LLbest <- LL; thetabest <- theta
      best_iteration <- it
      Msbest <- Ms
      if (decode) Lp <- lapply(filtsmooth, "[[", "Lp")
    }

    progress <- it == 1L || tol == 0 || (LL - LLprev) >= tol * abs(LLprev)
    LLflag <- ifelse(progress, 0, LLflag + 1)
    if (LLflag == 5 || it == maxit) break

    sum_Ms <- numeric(M)
    sum_MP <- array(0, c(nvars, nvars, M))
    sum_MPb <- array(0, c(nvars * p, nvars * p, M))
    sum_MCP <- array(0, c(nvars, nvars * p, M))
    if (singlePiZ) { Pi <- numeric(M); Z <- matrix(0, M, M) }
    else { Pi <- matrix(0, M, nsubs); Z <- array(0, c(M, M, nsubs)) }
    xbar <- matrix(0, nvars * p, M)
    ybar <- matrix(0, nvars, M)

    for (i in 1:nsubs) {
      Msi <- Ms[[i]]
      sum_Ms2i <- filtsmooth[[i]]$sum_Ms2
      if (singlePiZ) { Pi <- Pi + Msi[t0, ]; Z <- Z + sum_Ms2i }
      else { Pi[, i] <- Msi[t0, ]; Z[, , i] <- sum_Ms2i / rowSums(sum_Ms2i) }

      tt <- nrow(y[[i]])
      X <- matrix(0, tt - p, p * nvars)
      for (l in 1:p) X[, ((l - 1) * nvars + 1):(l * nvars)] <- y[[i]][(p + 1 - l):(tt - l), ]
      Msi <- Msi[-(1:p), ]
      sum_Ms <- sum_Ms + colSums(Msi)
      xbar <- xbar + crossprod(X, Msi)
      ybar <- ybar + crossprod(y[[i]][-(1:p), ], Msi)
      for (j in 1:M) {
        yj <- y[[i]][-(1:p), ] * sqrt(Msi[, j])
        sum_MP[, , j] <- sum_MP[, , j] + crossprod(yj)
        Xj <- X * sqrt(Msi[, j])
        sum_MPb[, , j] <- sum_MPb[, , j] + crossprod(Xj)
        sum_MCP[, , j] <- sum_MCP[, , j] + crossprod(yj, Xj)
      }
    }
    for (j in 1:M) {
      denom <- max(sum_Ms[j], .Machine$double.eps)   # guard empty/collapsed regimes
      xbar[, j] <- xbar[, j] / denom
      ybar[, j] <- ybar[, j] / denom
      sum_MP[, , j] <- sum_MP[, , j] - sum_Ms[j] * tcrossprod(ybar[, j])
      sum_MPb[, , j] <- sum_MPb[, , j] - sum_Ms[j] * tcrossprod(xbar[, j])
      sum_MCP[, , j] <- sum_MCP[, , j] - sum_Ms[j] * tcrossprod(ybar[, j], xbar[, j])
    }
    xbar[!is.finite(xbar)] <- 0; ybar[!is.finite(ybar)] <- 0
    sum_MP[!is.finite(sum_MP)] <- 0
    sum_MPb[!is.finite(sum_MPb)] <- 0
    sum_MCP[!is.finite(sum_MCP)] <- 0

    Ms <- matrix(0, p + 2, M)
    Ms[p + 1, ] <- sum_Ms
    sum_Ms2 <- matrix(0, M, M)
    theta <- M_var(Ms, sum_MCP, sum_MP, sum_MPb, sum_Ms2, xbar, ybar,
                   theta_prev, fixed, init, verbose)

    if (singlePiZ) { Pi <- Pi / sum(Pi); Z <- Z / rowSums(Z) }
    Z[is.nan(Z)] <- 1 / M
    if (is.null(fixed$Pi)) theta$Pi <- Pi
    if (is.null(fixed$Z)) theta$Z <- Z
  }

  if (is.null(Msbest)) Msbest <- Ms
  x <- vector("list", nsubs)
  if (!is.null(Lp)) {
    for (i in 1:nsubs) {
      if (singlePiZ) { Pi <- thetabest$Pi; Z <- thetabest$Z }
      else { Pi <- thetabest$Pi[, i]; Z <- thetabest$Z[, , i] }
      x[[i]] <- Viterbi(Pi, Lp[[i]], Z, t0)
    }
  }
  out <- list(theta = thetabest, x = x, Ms = Msbest, LL = LLbest,
              LLsub = LLsubbest, iters = it, best_iteration = best_iteration)
  attr(out, "model") <- "msvar"
  attr(out, "length") <- nvols
  out
}

# No lag or transition can cross a trial boundary. Each row represents
# one modeled sample paired with its own within-trial history.
.msvar_design <- function(y, p) {
  rows <- vapply(y, nrow, integer(1)) - p
  history <- lapply(y, function(z) {
    i <- (p + 1L):nrow(z)
    do.call(cbind, lapply(seq_len(p), function(l) z[i - l, , drop = FALSE]))
  })
  target <- lapply(y, function(z) z[-seq_len(p), , drop = FALSE])
  list(X = do.call(rbind, history), Y = do.call(rbind, target), rows = rows)
}

# Fit from pooled, weighted observations. An almost empty regime in one
# trial must not receive the same weight as a well-estimated regime.
.msvar_group_start <- function(design, weights, p, init) {
  X <- design$X
  Y <- design$Y
  n <- ncol(Y)
  M <- ncol(weights[[1L]])
  first <- if (init == "conditional") p + 1L else 1L
  Pi <- numeric(M)
  counts <- matrix(0, M, M)
  for (w in weights) {
    Pi <- Pi + w[first, ]
    i <- first:(nrow(w) - 1L)
    counts <- counts + crossprod(w[i, , drop = FALSE], w[i + 1L, , drop = FALSE])
  }
  prob <- do.call(rbind, lapply(weights, function(w) w[-seq_len(p), , drop = FALSE]))
  mass <- colSums(prob)
  if (any(mass <= 0)) stop("An MSVAR starting regime has no observations.")
  xbar <- sweep(crossprod(X, prob), 2L, mass, "/")
  ybar <- sweep(crossprod(Y, prob), 2L, mass, "/")
  xx <- array(0, c(n * p, n * p, M))
  yx <- array(0, c(n, n * p, M))
  yy <- array(0, c(n, n, M))
  for (j in seq_len(M)) {
    root <- sqrt(prob[, j])
    xj <- sweep(X, 2L, xbar[, j], "-") * root
    yj <- sweep(Y, 2L, ybar[, j], "-") * root
    xx[, , j] <- crossprod(xj)
    yx[, , j] <- crossprod(yj, xj)
    yy[, , j] <- crossprod(yj)
  }
  # M_var uses the total mass in rows p+1 onward. Initial probabilities
  # and transition counts are aggregated separately at trial boundaries.
  totals <- matrix(0, p + 2L, M)
  totals[p + 1L, ] <- mass
  theta <- M_var(totals, yx, yy, xx, counts, xbar, ybar,
                 fixed = NULL, init = init, verbose = FALSE)
  theta$Pi <- Pi / sum(Pi)
  theta
}

# Share a quantile boundary across tied observations. Assigning tied powers
# in row order would make the state weights depend on the order of trials.
.msvar_power_groups <- function(energy, M) {
  N <- length(energy)
  ord <- order(energy)
  bins <- 1L + floor((seq_len(N) - 1L) * M / N)
  w <- diag(M)[bins, , drop = FALSE]
  if (anyDuplicated(energy)) {
    runs <- rle(energy[ord])$lengths
    last <- cumsum(runs)
    first <- last - runs + 1L
    for (i in which(bins[first] != bins[last])) {
      ix <- first[i]:last[i]
      w[ix, ] <- rep(colMeans(w[ix, , drop = FALSE]), each = length(ix))
    }
  }
  w[ord, ] <- w
  (w + 1 / N) / (1 + M / N)
}

# Start with a shared VAR, then split by quantiles of whitened residual power.
# A symmetric count of one observation per regime keeps all states reachable.
.msvar_energy_weights <- function(design, M, p) {
  residuals <- stats::lm.fit(cbind(1, design$X), design$Y)$residuals
  residuals <- as.matrix(residuals)
  ev <- eigen(crossprod(residuals), symmetric = TRUE)
  keep <- ev$values > max(ev$values) * sqrt(.Machine$double.eps)
  energy <- if (any(keep) && sum(ev$values) > .Machine$double.eps * sum(design$Y^2)) {
    whitened <- sweep(residuals %*% ev$vectors[, keep, drop = FALSE],
                      2L, sqrt(ev$values[keep]), "/")
    rowSums(whitened^2)
  } else numeric(nrow(residuals))
  w <- .msvar_power_groups(energy, M)
  ends <- cumsum(design$rows)
  lapply(seq_along(ends), function(i) {
    ix <- (ends[i] - design$rows[i] + 1L):ends[i]
    rbind(matrix(1 / M, p, M), w[ix, , drop = FALSE])
  })
}

# Local labels are arbitrary. Order by innovation variance, with deterministic
# tie breaks from the remaining emission parameters. Permute every weight
# column consistently before pooling observations across the class.
.msvar_align <- function(local) {
  M <- ncol(local$weights)
  power <- vapply(seq_len(M), function(j) {
    sum(diag(matrix(local$Q[, , j], nrow(local$Q))))
  }, numeric(1))
  keys <- rbind(power, local$mu, matrix(local$A, ncol = M), matrix(local$Q, ncol = M))
  ord <- do.call(order, unname(as.list(as.data.frame(t(keys)))))
  local$weights[, ord, drop = FALSE]
}

.train_msvar <- function(train_data, M, p, control) {
  design <- .msvar_design(train_data, p)
  opts <- control[intersect(names(control), c("minlen", "maxlen", "nseg", "segments",
                                              "minclustsize", "cluster", "rmv_outliers"))]
  if (is.null(opts$rmv_outliers)) opts$rmv_outliers <- FALSE
  # Only an infeasible set of windows disables this start. Invalid arguments
  # and other errors should still reach the caller.
  segment <- tryCatch(lapply(train_data, function(y) {
    local <- do.call(init_msvar, c(list(y = y, M = M, p = p, init = control$init), opts))
    .msvar_align(local)
  }), msvar_no_segments = identity)
  starts <- list(energy = .msvar_energy_weights(design, M, p))
  failures <- character()
  if (inherits(segment, "msvar_no_segments")) {
    failures <- c(segment = conditionMessage(segment))
  } else {
    starts$segment <- segment
  }
  # Both starts have the same iteration budget. Only training likelihood
  # determines which parameter set is returned for each class.
  likelihood <- stats::setNames(numeric(length(starts)), names(starts))
  best <- NULL
  for (name in names(starts)) {
    theta <- .msvar_group_start(design, starts[[name]], p, control$init)
    candidate <- fit_msvar_multi(train_data, M, p, theta, control = control,
                                 center = FALSE, scale = FALSE, decode = FALSE)
    likelihood[name] <- candidate$LL
    if (!is.finite(candidate$LL)) {
      failures[name] <- "Non-finite training log-likelihood."
      next
    }
    if (is.null(best) || candidate$LL > best$LL) {
      best <- candidate
      selected <- name
    }
  }
  if (is.null(best)) stop("No MSVAR start produced a finite training log-likelihood.")
  mass <- Reduce("+", lapply(best$Ms, function(w) colSums(w[-seq_len(p), , drop = FALSE])))
  list(theta = best$theta,
       diagnostics = list(loglik = likelihood, selected = selected,
                          iterations = best$iters, best_iteration = best$best_iteration,
                          failures = failures, occupancy = mass / sum(mass)))
}
