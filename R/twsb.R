# Temporal window and spectral band selection, Li et al. (2024), section 2.6
# and equation (14), doi:10.1007/s11517-024-03103-1.

.twsb_labels <- function(y, n) {
  .validate_labels(y, n)
  if (!is.atomic(y) || !is.null(dim(y)) || (is.numeric(y) && any(!is.finite(y)))) {
    stop("TWSB labels must be a vector of finite class labels.")
  }
  unique(y)
}

.twsb_folds <- function(y, params = list()) {
  n <- length(y)
  classes <- .twsb_labels(y, n)
  if (length(classes) < 2L) stop("TWSB needs at least two observed classes.")
  ids <- match(y, classes)
  f <- params[["folds"]]
  if (is.null(f)) f <- 5L
  if (!is.numeric(f) || !is.null(dim(f)) || !length(f) || any(!is.finite(f)) ||
      any(f < 1 | f > n | f != floor(f))) {
    stop("TWSB folds must be an integer count or a vector of integer fold IDs.")
  }
  if (length(f) == 1L) {
    k <- as.integer(f)
    # Cycle through rows within each class, continuing where the previous
    # class left off so that the total fold sizes differ by at most one.
    f <- integer(n)
    f[order(ids, seq_len(n))] <- rep_len(seq_len(k), n)
  } else {
    if (length(f) != n) stop("Supply one TWSB fold ID per training trial.")
    f <- as.integer(f)
    k <- max(f)
  }
  if (k < 2L || any(tabulate(f, nbins = k) == 0L)) {
    stop("TWSB needs at least two nonempty folds numbered 1 through k.")
  }
  if (any(vapply(split(f, ids), function(z) all(z == z[1L]), logical(1)))) {
    stop("Every TWSB training split must contain all observed classes.")
  }
  f
}

.twsb_penalty <- function(params) {
  penalty <- params[["penalty"]]
  if (is.null(penalty)) penalty <- 1
  if (!is.numeric(penalty) || length(penalty) != 1L || !is.finite(penalty) ||
      penalty <= 0) stop("TWSB penalty must be a positive finite number.")
  penalty
}

# Sum of multinomial cross-entropies and the L2 penalty, with no intercept.
# The response is a two-column matrix of (row, true class) indices.
.twsb_loss <- function(par, X, response, penalty) {
  W <- matrix(par, nrow = ncol(X))
  logits <- X %*% W
  maxima <- max.col(logits, ties.method = "first")
  logits <- logits - logits[cbind(seq_len(nrow(X)), maxima)]
  prob <- exp(logits)
  totals <- rowSums(prob)
  loss <- sum(log(totals) - logits[response]) + sum(penalty * W^2) / 2
  prob <- prob / totals
  prob[response] <- prob[response] - 1
  list(value = loss, gradient = as.vector(crossprod(X, prob) + penalty * W))
}

.twsb_score <- function(X, y, Xval, yval, params = list()) {
  if (!is.matrix(X) || !is.matrix(Xval) || !is.numeric(X) || !is.numeric(Xval) ||
      !nrow(X) || !nrow(Xval) || !ncol(X) || ncol(X) != ncol(Xval) ||
      any(!is.finite(X)) || any(!is.finite(Xval))) {
    stop("TWSB needs nonempty finite training and validation matrices of equal width.")
  }
  classes <- .twsb_labels(y, nrow(X))
  if (length(classes) < 2L) stop("TWSB needs at least two observed classes.")
  .twsb_labels(yval, nrow(Xval))
  actual <- match(yval, classes)
  if (anyNA(actual)) stop("TWSB validation labels contain an unseen class.")
  response <- cbind(seq_len(nrow(X)), match(y, classes))
  delta <- .twsb_penalty(params)

  # Rotate into the right singular basis of X. For wide X the coefficients
  # in the omitted null space have optimum zero since delta > 0. Scale each
  # direction by sqrt(d_j^2 + delta), adjusting the L2 penalty to preserve
  # Eq. (14) in original units. Normalize before squaring to avoid overflow.
  amplitude <- max(abs(X), sqrt(delta))
  decomp <- svd(X / amplitude)
  ridge <- sqrt(delta) / amplitude
  norm <- pmax(decomp$d, ridge)
  scale <- norm * sqrt((decomp$d / norm)^2 + (ridge / norm)^2)
  Z <- sweep(decomp$u, 2L, decomp$d / scale, "*")
  penalty <- (ridge / scale)^2

  # optim requests the value and gradient separately at the same point.
  last <- result <- NULL
  evaluate <- function(par) {
    if (!identical(last, par)) {
      result <<- .twsb_loss(par, Z, response, penalty)
      last <<- par
    }
    result
  }
  objective <- function(par) evaluate(par)$value
  gradient <- function(par) evaluate(par)$gradient
  initial <- numeric(ncol(Z) * length(classes))
  tolerance <- 1e-7
  # Small feature units can satisfy the stopping rule at zero before any
  # update. Take a descent step only in that case. The transformed loss
  # has gradient Lipschitz constant at most one by construction.
  g0 <- gradient(initial)
  if (max(abs(g0)) <= tolerance) initial <- -g0
  fit <- stats::optim(initial, objective, gradient, method = "L-BFGS-B",
                      control = list(factr = 500, pgtol = tolerance,
                                     maxit = 2000L, lmm = 12L))
  if (fit$convergence != 0L && all(is.finite(fit$par))) {
    # A line search may stop at machine precision for small feature values.
    fit <- stats::optim(fit$par, objective, gradient, method = "BFGS",
                        control = list(reltol = 1e-12, maxit = 150L))
  }
  if (fit$convergence != 0L || !is.finite(fit$value)) {
    stop("TWSB softmax optimization did not converge.")
  }
  W <- decomp$v %*% (matrix(fit$par, nrow = ncol(Z)) / scale / amplitude)
  logits <- Xval %*% W
  if (any(!is.finite(logits))) stop("TWSB validation logits are nonfinite.")
  mean(max.col(logits, ties.method = "first") == actual)
}

.twsb_select <- function(scores, params = list()) {
  if (!is.matrix(scores) || !is.numeric(scores) || !nrow(scores) ||
      ncol(scores) < 2L || any(!is.finite(scores)) || any(scores < 0 | scores > 1)) {
    stop("TWSB needs a block-by-fold accuracy matrix in [0, 1] with at least two folds.")
  }
  k <- nrow(scores)
  keep <- params[["keep_blocks"]]
  if (is.null(keep)) keep <- ceiling(k / 2)
  if (!is.numeric(keep) || length(keep) != 1L || !is.finite(keep) ||
      keep < 1 || keep > k || keep != floor(keep)) {
    stop("TWSB keep_blocks must be an integer between 1 and the number of blocks.")
  }
  means <- rowMeans(scores)
  ranking <- order(-means, seq_len(k))
  list(scores = means, selected_blocks = ranking[seq_len(keep)],
       fold_scores = scores, ranking = ranking, keep_blocks = as.integer(keep),
       penalty = .twsb_penalty(params))
}
