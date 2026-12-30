# Module: Hjorth-parameter feature extraction.
# Scope: Per-channel Hjorth activity, mobility, and complexity descriptors,
# a classic low-cost time-domain feature family for EEG.

#' Extract Hjorth parameters (activity, mobility, complexity) per channel.
#'
#' Activity is the signal variance, mobility the square-root ratio of the
#' first-difference variance to the signal variance, and complexity the ratio of
#' the first-difference mobility to the signal mobility. A relative floor
#' keeps the ratios finite under changes in signal units. For a flat
#' channel, both ratios are defined to be one.
#'
#' @param data List of trial matrices (`samples x channels`).
#' @param log_activity When `TRUE`, return log activity instead of raw variance
#'   so the activity term shares the scale of the mobility/complexity terms.
#' @param epsilon Positive floor relative to the largest of the three variances
#'   in each channel.
#' @return Numeric matrix (`n_trials x (3 * n_channels)`): the activity block,
#'   then the mobility block, then the complexity block.
#' @examples
#' x <- lapply(1:6, function(i) matrix(rnorm(256 * 4), 256, 4))
#' hj <- hjorth_parameters(x)
#' dim(hj)
#' @export
hjorth_parameters <- function(data, log_activity = FALSE, epsilon = 1e-12) {
  if (!is.list(data) || length(data) == 0L) {
    stop("`data` must be a non-empty trial list.")
  }
  if (!is.numeric(epsilon) || length(epsilon) != 1L ||
      !is.finite(epsilon) || epsilon <= 0) stop("`epsilon` must be positive.")
  M1 <- as.matrix(data[[1]])
  nch <- ncol(M1)
  ch_names <- colnames(M1)
  if (is.null(ch_names)) ch_names <- paste0("ch", seq_len(nch))

  feats <- t(vapply(data, function(tr) {
    M  <- as.matrix(tr)
    if (nrow(M) < 2L || ncol(M) != nch) {
      stop("Hjorth trials need at least two samples and the same number of channels.")
    }
    d1 <- diff(M)
    var0 <- .col_vars(M)
    var1 <- .col_vars(d1)
    var2 <- if (nrow(M) >= 4L) .col_vars(diff(d1)) else numeric(nch)
    # Short trials (few rows) can yield NA differences; treat them as flat.
    var0[!is.finite(var0)] <- 0
    var1[!is.finite(var1)] <- 0
    var2[!is.finite(var2)] <- 0
    floor_var <- pmax(epsilon * pmax(var0, var1, var2), .Machine$double.xmin)
    var0s <- pmax(var0, floor_var)
    var1s <- pmax(var1, floor_var)
    mobility   <- sqrt(var1s / var0s)
    complexity <- sqrt(pmax(var2, floor_var) / var1s) / mobility
    activity   <- if (isTRUE(log_activity)) log(pmax(var0, .Machine$double.xmin)) else var0
    c(activity, mobility, complexity)
  }, numeric(3 * nch)))

  colnames(feats) <- c(paste0("hjorth_activity_", ch_names),
                       paste0("hjorth_mobility_", ch_names),
                       paste0("hjorth_complexity_", ch_names))
  feats
}
