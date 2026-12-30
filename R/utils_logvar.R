# Module: Log-variance feature utilities.
# Scope: Computes log-variance features directly and with optional PCA projection.

#' Compute column-wise sample variance without `apply()` overhead.
#'
#' Subtract the mean before squaring to avoid integer overflow and
#' cancellation when the signal has a large baseline.
#'
#' @param X Numeric matrix with observations in rows.
#' @return Numeric vector of unbiased column variances (NA when n < 2).
#' @keywords internal
.col_vars <- function(X) {
  n <- nrow(X)
  if (n < 2L) return(rep(NA_real_, ncol(X)))
  centered <- X - rep(unname(colMeans(X)), each = n)
  colSums(centered * centered) / (n - 1L)
}

# Use the finite sentinel only for exact zeros. A change of units can make
# valid positive powers arbitrarily small without erasing their differences.
.log_power <- function(power) {
  power[power == 0] <- 1e-16
  log(power)
}

#' Compute log-variance features for vector, matrix, or trial-list inputs.
#'
#' @param data Numeric vector, numeric matrix, or list of numeric matrices.
#' @return Numeric scalar/vector/matrix of log-variance values.
#' @examples
#' x <- lapply(1:5, function(i) matrix(rnorm(128 * 4), 128, 4))
#' log_var(x)
#' @export
log_var <- function(data) {
  if (is.numeric(data) && is.vector(data)) {
    out <- log(var(data))
  } else if (is.matrix(data)) {
    out <- log(.col_vars(data))
    p <- ncol(data)
    names(out) <- if (is.null(colnames(data))) paste0("x", 1:p) else colnames(data)
  } else {
    n <- length(data)
    p <- ncol(data[[1]])
    out <- matrix(, n, p)
    colnames(out) <- if (is.null(colnames(data[[1]]))) {
      paste0("x", 1:p)
    } else {
      colnames(data[[1]])
    }
    for (i in 1:n) {
      out[i, ] <- log(.col_vars(data[[i]]))
    }
  }
  # Clamp `-Inf` from zero-variance channels to a finite floor.
  out[is.infinite(out) & out < 0] <- log(1e-16)
  out
}

#' Compute log-variance after optional PCA fit/apply step.
#'
#' @param data Numeric matrix where rows are observations.
#' @param pca_model Optional trained PCA model when `apply_pca = TRUE`.
#' @param apply_pca Whether to apply a provided PCA model.
#' @param n_components Optional number of principal components to keep.
#' @return List with `logvar` vector and possibly fitted `pca_model`.
#' @export
logvar_transform <- function(data, 
                             pca_model = NULL, 
                             apply_pca = FALSE, 
                             n_components = NULL) {
  if (apply_pca) {
    if (is.null(pca_model)) {
      stop("A trained pca_model must be provided to apply PCA transformation to test data.")
    }
    data <- scale(data, center = pca_model$center, scale = pca_model$scale)
    data <- data %*% pca_model$rotation
    if (!is.null(n_components)) {
      data <- data[, 1:n_components, drop = FALSE]
    }
  } else {
    if (!is.null(n_components)) {
      # Fit PCA on training matrix and keep leading components. Floor the
      # per-column scale so a constant/dead channel (zero variance) does not
      # crash prcomp(scale. = TRUE) -- mirrors the preprocessor's sd flooring.
      scalev <- apply(data, 2, stats::sd)
      scalev[!is.finite(scalev) | scalev <= 0] <- 1
      pca_model <- prcomp(data, center = TRUE, scale. = scalev)
      data <- pca_model$x[, 1:n_components, drop = FALSE]
    }
  }
  log_variances <- log(.col_vars(data) + 1e-10)

  return(list(logvar = log_variances, pca_model = pca_model))
}
