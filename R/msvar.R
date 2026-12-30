# Module: Markov-Switching VAR (MSVAR) generative classifier and feature.
# Scope: Trains one MSVAR per class and scores trials by per-class whole-trial
# log-likelihood (argmax = prediction), mirroring the original CSP -> MSVAR
# pipeline. Scoring reuses the training normalization convention.
#
# Method reference: D. Degras, C.-M. Ting, H. Ombao (2022). "Markov-switching
# state-space models with applications to neuroimaging." CSDA.

# Initialization, shared fitting and prediction use the same coordinates.
.msvar_scale_trial <- function(M, center = TRUE, scale = TRUE) {
  M <- as.matrix(M)
  if (center) M <- sweep(M, 2, colMeans(M), "-")
  rms <- sqrt(colMeans(M^2))
  if (any(!is.finite(rms))) stop("MSVAR requires finite channel scales.")
  if (!any(rms > 0)) stop("MSVAR requires at least one nonconstant channel per trial.")
  if (!scale) return(M)
  rms[rms == 0] <- 1
  sweep(M, 2, rms, "/")
}

.msvar_validate <- function(x, p) {
  .validate_trial_list(x)
  if (any(vapply(x, nrow, integer(1)) < p + 2L)) {
    stop("MSVAR requires at least p + 2 samples per trial.")
  }
}

# A fixed-parameter E-step returns likelihoods and smoothed regime occupancy.
# Refitting and Viterbi decoding do not contribute to either score.
.msvar_score <- function(model, x, want_occupancy = FALSE) {
  if (!is.list(x)) x <- list(x)
  .msvar_validate(x, model$p)
  .check_channels(x, model$schema)
  K <- length(model$classes)
  N <- length(x)
  Mreg <- model$M
  LL <- matrix(NA_real_, N, K)
  occ <- if (want_occupancy) matrix(NA_real_, N, K * Mreg) else NULL
  init <- match.arg(model$control$init, c("mvn", "conditional"))
  for (i in seq_len(N)) {
    Mi <- x[[i]]
    if (!is.null(model$active_channels)) {
      Mi <- Mi[, model$active_channels, drop = FALSE]
    }
    Mi <- .msvar_scale_trial(Mi, scale = is.null(model$training_rms))
    if (!is.null(model$training_rms)) Mi <- sweep(Mi, 2L, model$training_rms, "/")
    for (k in seq_len(K)) {
      fit <- skfs_var(Mi, Mreg, model$p, model$models[[k]], init, smooth = want_occupancy)
      LL[i, k] <- fit$LL
      if (want_occupancy) {
        start <- if (init == "conditional") model$p + 1L else 1L
        occ[i, ((k - 1) * Mreg + 1):(k * Mreg)] <-
          colMeans(fit$Ms[start:nrow(Mi), , drop = FALSE])
      }
    }
  }
  list(LL = LL, occ = occ)
}

# Build the dispatcher feature matrix (per-class log-likelihood, optionally with
# per-class mean smoothed regime occupancy appended).
.msvar_feature <- function(model, x, include_occupancy = FALSE) {
  sc <- .msvar_score(model, x, want_occupancy = include_occupancy)
  LL <- sc$LL
  colnames(LL) <- paste0("msvar_LL_", model$classes)
  if (!include_occupancy) return(LL)
  occ <- sc$occ
  colnames(occ) <- paste0("msvar_occ_",
                          rep(model$classes, each = model$M),
                          "_r", rep(seq_len(model$M), times = length(model$classes)))
  cbind(LL, occ)
}

#' Train a per-class Markov-Switching VAR (MSVAR) generative classifier.
#'
#' Fits one MSVAR (M regimes, order p) per class from that class's trials. A new
#' trial is later assigned (by [msvar_predict()]) to the class whose model gives
#' the highest whole-trial log-likelihood. Each class fit compares two starts,
#' pooled innovation power and aligned trial segments. Both are fitted by EM
#' using the same iteration limit. Selection uses the class training likelihood.
#' Use [csp_msvar_train()] to learn a CSP projection and retain relative
#' component power by default. For already projected trials, use
#' `normalization = "training"` to retain relative power.
#'
#' @param x List of trial matrices (`samples x channels`). Each trial needs
#'   at least `p + 2` samples and one nonconstant channel. Each channel is
#'   centered per trial before fitting and scoring. Channels
#'   constant in every training trial are excluded from both steps.
#' @param y Class labels aligned with `x`.
#' @param M Number of regimes per class model.
#' @param p VAR order.
#' @param control MSVAR EM control list (`maxit`, `tol`, `init`, plus optional
#'   `init_msvar` keys such as `nseg`). The iteration limit applies to each start.
#'   Set `tol = 0` to use the full budget. By default `segments = "deterministic"`
#'   places windows of several lengths at evenly spaced positions within each
#'   trial. Set `segments = "random"` for the previous random sampling.
#' @param seed Optional integer used only with `control$segments = "random"`.
#'   The default fit does not use or reset the random number generator.
#' @param normalization `"trial"` (default) divides by each trial's per-channel RMS,
#'   as in 0.3.5. This removes channel power differences between trials.
#'   `"training"` uses one RMS per channel pooled over all training classes
#'   and saved for prediction, retaining relative power across trials.
#' @return An object of class `"msvar"`: a list with `classes`, per-class
#'   `models` (each a theta list), `M`/`p`/`control`, the input channel
#'   `schema`, retained `active_channels` (`NULL` for all channels), and
#'   `diagnostics` giving training log-likelihoods, selected start, iteration
#'   count and regime occupancies for each class. A start without enough
#'   usable segments is marked as unavailable with a reason in `failures`.
#' @references D. Degras, C.-M. Ting, H. Ombao (2022). Markov-switching
#'   state-space models with applications to neuroimaging. CSDA.
#' @seealso [msvar_predict()]
#' @examples
#' \donttest{
#' set.seed(1)
#' x <- lapply(1:12, function(i) matrix(rnorm(200 * 3), 200, 3))
#' y <- factor(rep(c("a", "b"), each = 6))
#' m <- msvar_train(x, y, M = 2L, p = 1L, seed = 1L,
#'                  control = list(maxit = 5L, nseg = 15L))
#' predict(m, x)
#' }
#' @export
msvar_train <- function(x, y, M = 2L, p = 1L,
                        control = list(maxit = 10L, tol = 1e-5, init = "conditional"),
                        seed = NULL, normalization = c("trial", "training")) {
  normalization <- match.arg(normalization)
  if (!is.list(x) || length(x) == 0L) stop("`x` must be a non-empty trial list.")
  if (length(y) != length(x)) stop("length(y) must equal the number of trials.")
  if (anyNA(y)) stop("`y` contains NA labels.")
  if (!.is_positive_intish_scalar(M) || M < 2L) {
    stop("`M` (number of regimes) must be an integer >= 2 (M = 1 is not supported).")
  }
  if (!.is_positive_intish_scalar(p)) stop("`p` must be a positive integer.")
  M <- as.integer(M); p <- as.integer(p)
  .msvar_validate(x, p)
  schema <- .channel_schema(x)
  if (!is.null(control) && !is.list(control)) stop("MSVAR control must be a list.")
  con <- modifyList(
    list(maxit = 10L, tol = 1e-5, verbose = FALSE, init = "conditional",
         segments = "deterministic"),
    if (is.null(control)) list() else control
  )
  if (!.is_positive_intish_scalar(con$maxit)) stop("MSVAR maxit must be a positive integer.")
  if (!is.numeric(con$tol) || length(con$tol) != 1L || !is.finite(con$tol) || con$tol < 0)
    stop("MSVAR tol must be finite and non-negative.")
  con$init <- match.arg(con$init, c("conditional", "mvn"))
  con$segments <- match.arg(con$segments, c("deterministic", "random"))
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L ||
      !is.finite(seed) || abs(seed) > .Machine$integer.max || seed != trunc(seed))) {
    stop("MSVAR seed must be a single integer or NULL.")
  }

  y <- factor(y)
  classes <- levels(y)
  if (length(classes) < 2L) stop("MSVAR requires at least two classes in `y`.")
  # The group fitter requires at least two independent trials per class.
  counts <- table(y)
  if (any(counts < 2L)) {
    stop(sprintf("MSVAR needs at least 2 trials per class; class(es) %s have fewer.",
                 paste(names(counts)[counts < 2L], collapse = ", ")))
  }
  x <- lapply(x, .msvar_scale_trial, scale = FALSE)
  # Fit a common channel mask across all classes. An all-zero coordinate
  # otherwise contributes an arbitrary covariance floor to every log-density.
  active <- which(Reduce(`|`, lapply(x, function(z) colSums(z^2) > 0)))
  if (length(active) < schema$n_channels) {
    x <- lapply(x, function(z) z[, active, drop = FALSE])
  } else {
    active <- NULL
  }
  training_rms <- NULL
  if (normalization == "training") {
    energy <- Reduce(`+`, lapply(x, function(z) colSums(z^2)))
    training_rms <- sqrt(energy / sum(vapply(x, nrow, integer(1))))
    x <- lapply(x, function(z) sweep(z, 2L, training_rms, "/"))
  } else {
    x <- lapply(x, .msvar_scale_trial, center = FALSE)
  }
  fits <- lapply(classes, function(cl) {
    if (con$segments == "random" && !is.null(seed)) set.seed(as.integer(seed))
    .train_msvar(x[which(y == cl)], M = M, p = p, control = con)
  })
  names(fits) <- classes
  models <- lapply(fits, "[[", "theta")

  structure(list(classes = classes, models = models, M = M, p = p, control = con,
                 diagnostics = lapply(fits, "[[", "diagnostics"),
                 normalization = normalization, training_rms = training_rms,
                 schema = schema, active_channels = active),
            class = "msvar")
}

#' Predict class labels with a trained MSVAR classifier.
#'
#' Scores each trial under every class model and predicts the highest-likelihood
#' class. Scoring fixes the trained parameters (single E-step), so it is fast and
#' deterministic.
#'
#' @param model An `"msvar"` object from [msvar_train()].
#' @param x Trial list or a single trial matrix.
#' @return List with `y_hat` (factor of predicted classes) and `loglik`
#'   (trial-by-class log-likelihood matrix).
#' @seealso [msvar_train()]
#' @examples
#' \donttest{
#' set.seed(1)
#' x <- lapply(1:12, function(i) matrix(rnorm(200 * 3), 200, 3))
#' y <- factor(rep(c("a", "b"), each = 6))
#' m <- msvar_train(x, y, M = 2L, p = 1L, seed = 1L,
#'                  control = list(maxit = 5L, nseg = 15L))
#' msvar_predict(m, x)$y_hat
#' }
#' @export
msvar_predict <- function(model, x) {
  if (!inherits(model, "msvar")) {
    stop("`model` must be an 'msvar' object from msvar_train().")
  }
  if (!is.list(x)) x <- list(x)
  LL <- .msvar_score(model, x, want_occupancy = FALSE)$LL
  colnames(LL) <- model$classes
  y_hat <- factor(model$classes[max.col(LL, ties.method = "first")],
                  levels = model$classes)
  list(y_hat = y_hat, loglik = LL)
}

#' Predict method for MSVAR classifiers.
#'
#' @param object An `"msvar"` object from [msvar_train()].
#' @param x Trial list or a single trial matrix.
#' @param type `"class"` for the predicted-class factor (default) or
#'   `"loglik"` for the trial-by-class log-likelihood matrix.
#' @param ... Unused.
#' @return A factor of class labels, or the log-likelihood matrix when
#'   `type = "loglik"`.
#' @seealso [msvar_train()], [msvar_predict()]
#' @export
predict.msvar <- function(object, x, type = c("class", "loglik"), ...) {
  type <- match.arg(type)
  res <- msvar_predict(object, x)
  if (type == "loglik") res$loglik else res$y_hat
}

#' @export
print.msvar <- function(x, ...) {
  cat(sprintf("Markov-switching VAR classifier (M = %d regimes, p = %d)\n",
              x$M, x$p))
  cat(sprintf("  %d classes: %s\n", length(x$classes),
              paste(x$classes, collapse = ", ")))
  invisible(x)
}
