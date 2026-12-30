#' Fit an MSVAR classifier to CSP-projected EEG trials
#'
#' The CSP filters are learned from the training trials and their class labels.
#' MSVAR then models the projected time series. Its default scale here is
#' estimated from the training set so differences in component power between
#' trials remain available for classification.
#'
#' @param x Non-empty list of numeric training matrices, one per trial, with
#'   samples in rows and channels in columns.
#' @param y One class label per trial, with at least two trials per class.
#' @param ncomps Number of CSP components per class pair, limited by the
#'   available rank. The default requests up to four.
#' @inheritParams msvar_train
#' @param seed Optional integer used only when `control$segments = "random"`.
#'   The default segment initialization is deterministic.
#' @param normalization `"training"` (default) centers each projected trial and
#'   divides each component by its root mean square across all centered training
#'   samples. Prediction reuses these scales. With `"trial"`, each component is
#'   scaled separately within each trial.
#' @return A `"csp_msvar"` object with the CSP projection matrix `filter`, the
#'   fitted classifier `msvar`, and the original channel count and names in
#'   `schema`.
#' @seealso [predict.csp_msvar()], [msvar_train()], [multiclass_csp()]
#' @examples
#' set.seed(12)
#' x <- lapply(1:10, function(i) matrix(rnorm(128 * 3), 128, 3))
#' y <- rep(c("left", "right"), 4)
#' model <- csp_msvar_train(x[1:8], y, ncomps = 2L,
#'                          control = list(maxit = 3L, nseg = 10L))
#' predict(model, x[9:10])
#' predict(model, x[[9]], type = "loglik")
#' @export
csp_msvar_train <- function(x, y, ncomps = min(4L, ncol(x[[1L]])),
                            M = 2L, p = 1L,
                            control = list(maxit = 10L, tol = 1e-5, init = "conditional"),
                            seed = NULL, normalization = c("training", "trial")) {
  normalization <- match.arg(normalization)
  if (!is.list(x) || !length(x) || !is.matrix(x[[1L]])) {
    stop("`x` must be a non-empty list of trial matrices.")
  }
  csp <- feat_ex_train(x, y, "CSP", list(ncomps = ncomps))$object
  projected <- lapply(x, `%*%`, csp$filter)
  model <- msvar_train(projected, y, M = M, p = p, control = control,
                       seed = seed, normalization = normalization)
  structure(list(filter = csp$filter, msvar = model, schema = csp$schema),
            class = "csp_msvar")
}

#' Predict from raw EEG trials using a fitted CSP and MSVAR classifier
#'
#' @param object A model returned by [csp_msvar_train()].
#' @param x A trial matrix or list of trial matrices with the same channel
#'   names and column order as the training data.
#' @param type `"class"` returns a factor of predicted classes. `"loglik"`
#'   returns one row of log-likelihoods per trial with one column per class.
#' @param ... Unused.
#' @return A factor or a numeric matrix according to `type`.
#' @seealso [csp_msvar_train()]
#' @export
predict.csp_msvar <- function(object, x, type = c("class", "loglik"), ...) {
  type <- match.arg(type)
  if (!is.list(x)) x <- list(x)
  .validate_trial_list(x)
  # Check the original electrodes before projection removes their names.
  .check_channels(x, object$schema)
  projected <- lapply(x, `%*%`, object$filter)
  stats::predict(object$msvar, projected, type = type)
}
