# Riemannian means field (MF). Covariances are regularized once per trial,
# before whitening. The classifier uses every squared distance in the field.

.mf_covariances <- function(x, cov_type, epsilon) {
  estimate <- .mdm_cov_fun(cov_type)
  lapply(x, function(trial) .regularize_cov(estimate(trial), epsilon))
}

# Evaluate the power-mean equation in the whitened frame of M. Subtract
# identity before averaging to retain precision for custom powers near zero.
.mf_moment <- function(covs, M, h, epsilon) {
  roots <- .spd_roots(M, epsilon)
  W <- roots$inv_sqrt
  S <- matrix(0, nrow(M), ncol(M))
  distances <- numeric(length(covs))
  for (i in seq_along(covs)) {
    e <- .whitened_log_eigen(covs[[i]], W)
    logs <- e$logs
    distances[i] <- sqrt(sum(logs^2))
    v <- if (h == 0) logs else expm1(h * logs) / h
    S <- S + e$vectors %*% (t(e$vectors) * v)
  }
  S <- (S + t(S)) / (2 * length(covs))
  list(roots = roots, S = S, residual = sqrt(sum(S^2) / nrow(M)),
       distances = distances)
}

# The multiplicative update X <- H^(-0.375/abs(h)) X on whiteners is
# equivalent to M <- sqrt(M) H^(0.75/h) sqrt(M) with signed h. For h < 0
# this uses (W C W)^(-1) = sqrt(M) C^(-1) sqrt(M) without inverting C.
.mf_power_mean <- function(covs, h, init, epsilon, tol, max_iterations) {
  if (abs(h) == 1 || length(covs) == 1L) {
    M <- if (h == -1) {
      inv <- function(A) chol2inv(chol(A))
      inv(Reduce(`+`, lapply(covs, inv)) / length(covs))
    } else {
      Reduce(`+`, covs) / length(covs)
    }
    W <- .spd_roots(M, epsilon)$inv_sqrt
    distances <- vapply(covs, .distance_to_reference, numeric(1), inv_sqrt_B = W)
    return(list(mean = M, distances = distances, iterations = 0L,
                residual = 0, converged = TRUE))
  }
  M <- if (is.null(init)) Reduce(`+`, covs) / length(covs) else init
  current <- .mf_moment(covs, M, h, epsilon)
  iterations <- 0L
  step <- 1
  while (current$residual > tol && iterations < max_iterations) {
    direction <- current$S
    if (h != 0) {
      e <- eigen(direction, symmetric = TRUE)
      # H = I + h*S is SPD. The lower bound only guards roundoff.
      d <- log1p(pmax(h * e$values, -1 + .Machine$double.eps)) / h
      direction <- e$vectors %*% (t(e$vectors) * (0.75 * d))
    }
    # Damp an oscillating update for strongly anisotropic trial matrices.
    repeat {
      candidate <- exp_map(current$roots, step * direction)
      next_moment <- .mf_moment(covs, candidate, h, epsilon)
      if (next_moment$residual <= tol ||
          next_moment$residual <= (1 - step / 2) * current$residual) break
      step <- step / 2
      if (step < sqrt(.Machine$double.eps)) break
    }
    if (step < sqrt(.Machine$double.eps)) break
    M <- candidate
    current <- next_moment
    iterations <- iterations + 1L
    step <- min(1, step * 1.5)
  }
  list(mean = M, distances = current$distances, iterations = iterations,
       residual = current$residual, converged = current$residual <= tol)
}

# Robust power mean estimation (RPME). Start each power with the full
# class. Trim only for this centre, then refit even on the final pass.
.mf_robust_mean <- function(covs, h, init, passes, threshold, epsilon, tol,
                            max_iterations) {
  n <- length(covs)
  iterations <- 0L
  rounds <- 0L
  converged <- TRUE
  repeat {
    fit <- .mf_power_mean(covs, h, init, epsilon, tol, max_iterations)
    iterations <- iterations + fit$iterations
    converged <- converged && fit$converged
    if (rounds >= passes) break
    log_d <- log(pmax(fit$distances, .Machine$double.eps))
    centered <- log_d - mean(log_d)
    sigma <- sqrt(mean(centered^2))
    if (sigma <= sqrt(.Machine$double.eps)) break
    keep <- centered <= threshold * sigma
    # The authors' reference implementation requires total removal < 30%.
    if (all(keep) || 10 * sum(keep) <= 7 * n) break
    covs <- covs[keep]
    init <- fit$mean
    rounds <- rounds + 1L
  }
  list(mean = fit$mean, iterations = iterations, residual = fit$residual,
       converged = converged, removed = n - length(covs), rounds = rounds)
}

.mf_features <- function(covs, means, epsilon) {
  out <- matrix(0, length(covs), length(means), dimnames = list(NULL, names(means)))
  for (j in seq_along(means)) {
    W <- .spd_roots(means[[j]], epsilon)$inv_sqrt
    out[, j] <- vapply(covs, .distance_to_reference, numeric(1), inv_sqrt_B = W)^2
  }
  out
}

# Pooled within-class covariance via an SVD on standardized residuals.
# Neighbouring powers can yield nearly collinear feature columns.
.mf_lda <- function(features, y) {
  nk <- tabulate(as.integer(y))
  n <- nrow(features)
  center <- colMeans(features)
  Z <- sweep(features, 2L, center)
  mu <- rowsum(Z, as.integer(y)) / nk
  residuals <- Z - mu[as.integer(y), , drop = FALSE]
  scale <- sqrt(colMeans(residuals^2))
  scale[scale == 0] <- 1
  s <- svd(sweep(residuals, 2L, scale, "/") / sqrt(n - length(nk)), nu = 0L)
  keep <- s$d > 1e-4
  if (!any(keep)) stop("MF needs within-class variation for LDA.")
  basis <- sweep(s$v[, keep, drop = FALSE], 2L, s$d[keep], "/") / scale
  coefficients <- basis %*% t(mu %*% basis)
  colnames(coefficients) <- levels(y)
  intercept <- log(nk / n) - rowSums(mu * t(coefficients)) / 2
  list(center = center, coefficients = coefficients, intercept = intercept,
       rank = sum(keep), counts = stats::setNames(nk, levels(y)))
}

#' Train a Riemannian means field classifier
#'
#' Each class contributes one SPD matrix per power. The default field contains
#' 11 means per class, from harmonic (`-1`) through affine-invariant geometric
#' (`0`) to arithmetic (`1`). Each trial contributes its squared affine-invariant
#' distances to all means. A pooled linear discriminant analysis (LDA) learns
#' from these features and the empirical class frequencies.
#'
#' @details This implements the MF pipeline without ADCSP. Supply trials after
#'   the desired temporal filtering. For each class, powers are fitted in
#'   ascending order with the previous estimate as the starting point. Robust
#'   power mean estimation (RPME) uses upper-tail population z-scores of log
#'   distances separately for each class and power. A round is skipped if
#'   cumulative removal would reach 30 percent. LDA uses all training trials
#'   and truncates standardized within-class singular values at `1e-4`.
#' @param x Nonempty list of numeric trial matrices (samples by channels).
#' @param y Label vector with at least two classes and one label per trial.
#'   LDA requires more trials than classes and within-class variation.
#' @param cov_type Per-trial covariance estimator, one of `"oas"`, `"lw"` or `"cov"`.
#' @param powers Distinct real powers in the closed interval from -1 to 1.
#' @param outlier_iterations Maximum number of RPME removal rounds per mean.
#'   Set to zero to disable trimming.
#' @param outlier_threshold Positive upper z-score threshold for RPME.
#' @param epsilon Minimum covariance eigenvalue relative to the largest one.
#' @param tol Convergence threshold for the Frobenius norm of the whitened
#'   mean equation divided by the square root of the channel count. For
#'   nonzero powers the equation is scaled by the reciprocal power.
#' @param max_iterations Maximum fixed-point updates per mean fit or refit.
#' @return An `"mf"` model with `means`, `classes`, `powers`, `lda`, channel
#'   schema and fit settings. The rows of `diagnostics` follow the feature
#'   column order (power, then class). Each reports total updates, final
#'   residual, convergence across refits, removal rounds and trial count removed.
#' @references Andreev, A., Cattan, G. and Congedo, M. (2025).
#'   The Riemannian Means Field Classifier for EEG-Based BCI Data.
#'   Sensors 25(7), 2305. \doi{10.3390/s25072305}
#'
#'   Congedo, M., Barachant, A. and Kharati Koopaei, E. (2017). Fixed Point Algorithms
#'   for Estimating Power Means of Positive Definite Matrices.
#'   IEEE Transactions on Signal Processing 65(9), 2211-2220.
#'   \doi{10.1109/TSP.2017.2649483}
#' @seealso [predict.mf()], [mdm_train()]
#' @examples
#' set.seed(42)
#' x <- lapply(1:22, function(i) matrix(rnorm(200), 100, 2))
#' y <- rep(c("left", "right"), each = 10)
#' fit <- mf_train(x[1:20], y)
#' predict(fit, x[21:22])
#' dim(predict(fit, x[21:22], type = "features"))
#' @export
mf_train <- function(x, y, cov_type = c("oas", "lw", "cov"),
                     powers = c(-1, -0.75, -0.5, -0.25, -0.1, 0,
                                0.1, 0.25, 0.5, 0.75, 1),
                     outlier_iterations = 4L, outlier_threshold = 2.5,
                     epsilon = 1e-6, tol = 1e-7, max_iterations = 150L) {
  cov_type <- match.arg(cov_type)
  .check_spd_epsilon(epsilon)
  .validate_mdm_trials(x, cov_type)
  schema <- .channel_schema(x)
  .validate_labels(y, length(x))
  if (!is.atomic(y) || !is.null(dim(y)) || (is.numeric(y) && any(!is.finite(y)))) {
    stop("y must be a vector of finite class labels.")
  }
  y <- factor(y)
  if (anyNA(y)) stop("y contains NA labels.")
  classes <- levels(y)
  if (length(classes) < 2L) stop("MF requires at least two classes.")
  if (length(y) <= length(classes)) stop("MF requires more trials than classes.")
  if (!is.numeric(powers) || !length(powers) || !is.null(dim(powers)) ||
      any(!is.finite(powers)) || any(abs(powers) > 1) || anyDuplicated(powers)) {
    stop("powers must be a vector of distinct numbers between -1 and 1.")
  }
  positive <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v) && v > 0
  if (!positive(tol) || !positive(outlier_threshold)) {
    stop("tol and outlier_threshold must be positive finite numbers.")
  }
  if (!positive(max_iterations) || max_iterations > .Machine$integer.max ||
      max_iterations != floor(max_iterations)) {
    stop("max_iterations must be a positive integer.")
  }
  if (!is.numeric(outlier_iterations) || length(outlier_iterations) != 1L ||
      !is.finite(outlier_iterations) || outlier_iterations < 0 ||
      outlier_iterations > .Machine$integer.max ||
      outlier_iterations != floor(outlier_iterations)) {
    stop("outlier_iterations must be a nonnegative integer.")
  }

  covs <- .mf_covariances(x, cov_type, epsilon)
  field <- expand.grid(class = classes, power = powers, KEEP.OUT.ATTRS = FALSE,
                       stringsAsFactors = FALSE)
  keys <- make.unique(paste0("h=", field$power, "|", field$class))
  means <- stats::setNames(vector("list", nrow(field)), keys)
  field$iterations <- field$removed <- field$rounds <- 0L
  field$residual <- 0
  field$converged <- FALSE
  for (k in seq_along(classes)) {
    group <- covs[y == classes[k]]
    init <- NULL
    for (j in order(powers)) {
      i <- (j - 1L) * length(classes) + k
      fit <- .mf_robust_mean(group, powers[j], init, outlier_iterations,
                             outlier_threshold, epsilon, tol, max_iterations)
      means[[i]] <- init <- fit$mean
      field$iterations[i] <- fit$iterations
      field$residual[i] <- fit$residual
      field$converged[i] <- fit$converged
      field$removed[i] <- fit$removed
      field$rounds[i] <- fit$rounds
    }
  }
  if (any(!field$converged)) {
    warning("MF power means did not converge to tol for ",
            paste(keys[!field$converged], collapse = ", "), ". See diagnostics.")
  }
  lda <- .mf_lda(.mf_features(covs, means, epsilon), y)
  structure(list(means = means, classes = classes, powers = powers, lda = lda,
                 diagnostics = field, channel_schema = schema,
                 cov_type = cov_type, epsilon = epsilon, tol = tol,
                 max_iterations = max_iterations, outlier_iterations = outlier_iterations,
                 outlier_threshold = outlier_threshold), class = "mf")
}

#' Predict classes or extract distances from a Riemannian means field
#'
#' @param object An `"mf"` model from [mf_train()].
#' @param x Trial list or a single trial matrix with the training channel order.
#' @param type Return predicted labels (`"class"`), squared distances
#'   (`"features"`), LDA discriminant values (`"score"`) or affine-invariant
#'   distances (`"distance"`).
#' @param ... Unused.
#' @return A factor with training levels, or a matrix with one row per trial
#'   and one column per class (scores) or field mean (features and distances).
#' @examples
#' set.seed(1)
#' x <- lapply(1:12, function(i) matrix(rnorm(120), 60, 2))
#' m <- mf_train(x[1:10], rep(c("a", "b"), 5), powers = c(-1, 0, 1))
#' predict(m, x[[11]], type = "score")
#' @export
predict.mf <- function(object, x, type = c("class", "features", "score", "distance"), ...) {
  type <- match.arg(type)
  if (!is.list(x)) x <- list(x)
  .validate_mdm_trials(x, object$cov_type)
  .check_channels(x, object$channel_schema)
  covs <- .mf_covariances(x, object$cov_type, object$epsilon)
  Z <- .mf_features(covs, object$means, object$epsilon)
  if (type == "features") return(Z)
  if (type == "distance") return(sqrt(Z))
  lda <- object$lda
  scores <- sweep(sweep(Z, 2L, lda$center) %*% lda$coefficients, 2L, lda$intercept, "+")
  if (type == "score") return(scores)
  factor(object$classes[max.col(scores, ties.method = "first")], levels = object$classes)
}
