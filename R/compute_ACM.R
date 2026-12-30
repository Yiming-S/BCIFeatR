# Module: Augmented covariance matrix construction for time-delay embeddings.
# Scope: Expands each trial with delayed channel copies and returns covariance
# matrices with optional shrinkage estimators.

#' Compute augmented covariance matrices from delayed embeddings.
#'
#' @param x Trial matrix or list of trial matrices (`samples x channels`).
#' @param order Embedding order (number of delayed blocks).
#' @param delay Delay between blocks in samples.
#' @param shrinkage Covariance estimator: `no`, `LW`, or `oas`.
#' @return A covariance matrix or list of matrices matching input shape.
#'   Sample covariance can be singular, for example with fewer time points
#'   than embedded variables.
#' @examples
#' x <- lapply(1:4, function(i) matrix(rnorm(200 * 3), 200, 3))
#' acm <- compute_ACM(x, order = 2, delay = 1, shrinkage = "oas")
#' dim(acm[[1]])
#' @export
compute_ACM <- function(x, order = 2, delay = 1, shrinkage = c("no", "LW", "oas")) {
	if (!.is_positive_intish_scalar(order)) {
		stop("`order` must be an integer >= 1.")
	}
	if (!.is_positive_intish_scalar(delay)) {
		stop("`delay` must be an integer >= 1.")
	}
	order <- as.integer(order)
	delay <- as.integer(delay)
	.validate_trial_list(if (is.list(x)) x else list(x))
	ntrials <- if (is.list(x)) length(x) else 1
	acm <- vector("list", ntrials)
	shrinkage <- match.arg(shrinkage)
	cov_fun <- switch(shrinkage, no = cov, LW = LW_covariance, oas = oas_covariance)
	
	for (i in 1:ntrials) {
		xi <- if (is.list(x)) x[[i]] else x
		if (order == 1) {
			augx <- xi
		} else {
			nsamp <- nrow(xi)
			eff_len <- nsamp - (order - 1) * delay
			if (eff_len < 2L) {
				stop(sprintf(
					"Insufficient time points (%d) for order=%d, delay=%d",
					nsamp, order, delay
				))
			}
			# `do.call(cbind, ...)` preserves matrix shape when nchan == 1,
			# unlike the prior `unlist + matrix` path which silently dropped
			# dimensions and reshaped across columns.
			blocks <- lapply(seq_len(order), function(o) {
				rows <- seq(1L + (o - 1L) * delay, nsamp - (order - o) * delay)
				xi[rows, , drop = FALSE]
			})
			augx <- do.call(cbind, blocks)
		}
		acm[[i]] <- cov_fun(augx)
	}
	if (!is.list(x)) acm <- acm[[1]]
	return(acm)
}
