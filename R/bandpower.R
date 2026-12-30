# Module: Band-power feature extraction.
# Scope: Per-channel log band power (or within-channel relative band power)
# computed over a Butterworth filter bank, with one filter design reused
# across all trials on the hot path.

#' Extract per-channel band-power features over a frequency-band bank.
#'
#' Each band is band-pass filtered and the per-channel variance is taken as a
#' band-power estimate (Parseval's relation). The log band power is returned by
#' default, or the within-channel relative band power (fraction of total power
#' across the bank) when `relative = TRUE`.
#'
#' @param data List of trial matrices (`samples x channels`).
#' @param fs Sampling rate in Hz.
#' @param frequency_bands Non-empty list of `c(low, high)` bands in Hz.
#' @param order Butterworth filter order.
#' @param relative When `TRUE`, divide each channel's per-band powers by their
#'   sum across the bank (per trial) and return fractions in `[0, 1]`.
#'   A flat channel or a channel with zero power across the bank returns zeros.
#'   When `FALSE`, return log band power.
#' @param filters Optional pre-built filter bank from `build_bandpass_bank()`;
#'   when supplied, `fs` and `order` are ignored. Use this to avoid redesigning
#'   identical filters once per trial.
#' @return Numeric matrix (`n_trials x (n_bands * n_channels)`) in band-major
#'   order: all channels of band 1, then band 2, and so on.
#' @examples
#' x <- lapply(1:6, function(i) matrix(rnorm(256 * 4), 256, 4))
#' bp <- extract_bandpower(x, fs = 128, frequency_bands = list(c(8, 13), c(13, 30)))
#' dim(bp)
#' @export
extract_bandpower <- function(data, fs, frequency_bands,
                              order = 3, relative = FALSE, filters = NULL) {
  if (!is.list(data) || length(data) == 0L) {
    stop("`data` must be a non-empty trial list.")
  }
  if (is.null(filters)) filters <- build_bandpass_bank(fs, frequency_bands, order)
  nbands <- length(filters)
  if (!is.list(filters) || !nbands) stop("`filters` must be a non-empty filter bank.")
  if (!is.logical(relative) || length(relative) != 1L || is.na(relative)) {
    stop("`relative` must be TRUE or FALSE.")
  }
  M1 <- as.matrix(data[[1]])
  nch <- ncol(M1)
  ch_names <- colnames(M1)
  if (is.null(ch_names)) ch_names <- paste0("ch", seq_len(nch))

  feats <- .trial_rows(data, function(tr) {
    M <- as.matrix(tr)
    # Per-band power = variance of the band-pass filtered signal (nch x nbands).
    pw <- vapply(filters, function(f) .col_vars(gsignal::filtfilt(f, M)),
                 numeric(nch))
    # vapply drops the leading dimension when the result length is one.
    dim(pw) <- c(nch, nbands)
    # Filtering a constant signal can leave roundoff-sized residuals whose
    # ratios would otherwise look like genuine relative band power.
    pw[.col_vars(M) == 0, ] <- 0
    if (isTRUE(relative)) {
      denom <- rowSums(pw)
      denom[!is.finite(denom) | denom <= 0] <- 1
      val <- pw / denom
    } else {
      val <- .log_power(pw)
    }
    as.vector(val)
  }, nch * nbands)

  colnames(feats) <- paste0("bp_b", rep(seq_len(nbands), each = nch),
                            "_", rep(ch_names, times = nbands))
  feats
}
