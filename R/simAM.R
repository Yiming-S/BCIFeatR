# Module: SimAM parameter-free attention re-weighting for EEG trials.
# Scope: Per-trial, per-sample attention weights derived from a local energy
# function, used as an optional conditioning step before feature extraction.

#' Re-weight EEG trials with the parameter-free SimAM attention module.
#'
#' Computes per-element attention weights from a local energy function and
#' multiplies the signal by `1 / (1 + energy)`. The transform carries no fitted
#' state, so train and test trials can be re-weighted independently.
#'
#' Reference: Yang, Zhang, Li & Xie (2021), "SimAM: A Simple, Parameter-Free
#' Attention Module for Convolutional Neural Networks", ICML.
#'
#' @param x A numeric trial matrix (`samples x channels`) or a list of such
#'   matrices.
#' @param method Energy variant: `"vanilla"` (mean/variance), `"robust"`
#'   (median/MAD), or `"corr"` (correlation-aware, a.k.a. Co-SimAM).
#' @param lambda Tuning parameter; if `NULL` a per-method default is used. For
#'   `"robust"` it is a scale-invariant relative bandwidth on the data's robust
#'   spread (default `1`; the spread auto-adapts to the data scale, so the
#'   energy is `O(1)` for ordinary samples as in the vanilla variant). For
#'   `"corr"` it is the cross-channel coupling strength (default `0.1`; `0`
#'   reduces to vanilla). Ignored by `"vanilla"`.
#' @param eps Positive regularization relative to the mean squared deviation
#'   about the trial center. The robust variant uses the median as its center.
#' @return The re-weighted input, matching the input structure (matrix or list).
#' @examples
#' M <- matrix(rnorm(256 * 4), 256, 4)
#' W <- simAM(M, method = "vanilla")
#' dim(W)
#' @export
simAM <- function(x,
                  method = c("vanilla", "robust", "corr"),
                  lambda = NULL,
                  eps = 1e-4) {
  method <- match.arg(method)
  if (is.null(lambda)) lambda <- if (method == "corr") 0.1 else 1
  if (!is.numeric(eps) || length(eps) != 1L || !is.finite(eps) || eps <= 0) {
    stop("`eps` must be a positive finite scalar.")
  }
  is_single_mat <- is.matrix(x)
  if (is_single_mat) x <- list(x)
  stopifnot(is.list(x), all(vapply(x, is.matrix, logical(1))))

  out <- lapply(x, function(mat) {
    center <- if (method == "robust") stats::median(mat) else mean(mat)
    squared <- (mat - center)^2
    v <- mean(squared)
    if (v == 0) return(mat)
    spread2 <- if (method == "robust") (stats::mad(mat, center) * lambda)^2 else v
    energy <- squared / (4 * spread2 + eps * v)
    if (method == "corr") {
      R <- suppressWarnings(stats::cor(mat))
      R[!is.finite(R)] <- 0
      diag(R) <- 0
      # Negative correlations can reduce the penalty to zero.
      energy <- pmax(energy + lambda * (energy %*% R), 0)
    }

    weight <- 1 / (1 + energy)
    weighted <- mat * weight
    dimnames(weighted) <- dimnames(mat)
    weighted
  })

  if (is_single_mat) out[[1]] else out
}
