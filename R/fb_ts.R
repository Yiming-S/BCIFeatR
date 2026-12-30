# Fang et al. (2022), Fig. 2 and Eqs. 13-16. Every window/band
# has its own training reference. Column order is band, window, (i, j).
.fb_spec <- function(params, select) {
  fs <- params$fs
  if (!is.numeric(fs) || length(fs) != 1L || !is.finite(fs) || fs <= 0) {
    stop("Supply a positive sampling rate in `params$fs`.")
  }
  bands <- params$frequency_bands
  if (is.null(bands)) bands <- list(c(8, 12), c(12, 16), c(16, 24), c(24, 30))
  .validate_frequency_bands(bands, fs)
  order <- if (is.null(params$order)) 3L else params$order
  if (!.is_positive_intish_scalar(order)) stop("Filter order must be a positive integer.")
  unit <- match.arg(params$window_unit, c("fraction", "seconds"))
  windows <- params$time_windows
  if (is.null(windows)) {
    if (unit == "seconds") stop("Supply time_windows when using seconds.")
    windows <- if (select) list(c(0, 1), c(0, .5), c(.5, 1)) else list(c(0, 1))
  }
  if (!is.list(windows) || !length(windows) ||
      !all(vapply(windows, function(z) {
        is.numeric(z) && length(z) == 2L && all(is.finite(z)) &&
          z[1L] >= 0 && z[1L] < z[2L] && (unit == "seconds" || z[2L] <= 1)
      }, logical(1)))) {
    stop("time_windows must list increasing, nonnegative pairs within each trial.")
  }
  scope <- if (select) c("trial", "window") else c("window", "trial")
  covs <- if (select) c("scatter", "moment", "oas", "lw") else c("moment", "scatter", "oas", "lw")
  spatial <- match.arg(params$spatial, c("none", "csp"))
  nc <- params$ncomps
  if (is.null(nc)) nc <- 2L
  if (!.is_positive_intish_scalar(nc) || nc < 2L) stop("CSP ncomps must be at least two.")
  list(fs = fs, frequency_bands = bands, order = as.integer(order),
       time_windows = windows, window_unit = unit,
       filter_scope = match.arg(params$filter_scope, scope),
       spatial = spatial, ncomps = as.integer(nc),
       tangent = match.arg(params$tangent, c("ambient", "whitened")),
       metric = match.arg(params$metric, c("riemann", "euclid", "logeuclid")),
       cov_type = match.arg(params$cov_type, covs))
}

.fb_slice <- function(X, win, spec) {
  n <- nrow(X)
  scale <- if (spec$window_unit == "fraction") n else spec$fs
  edges <- floor(win * scale + 1e-10)
  if (win[2L] * scale > n + 1e-10 || diff(edges) < 2) {
    stop("Each time window must fit inside the trial and contain at least two samples.")
  }
  X[seq.int(edges[1L] + 1, edges[2L]), , drop = FALSE]
}

# Process a single block at a time. In trial mode, the same filtered
# trial can be reused for every window within its band.
.fb_blocks <- function(x, spec, fun, ids = NULL) {
  bank <- .stable_bandpass_bank(spec$fs, spec$frequency_bands, spec$order)
  nw <- length(spec$time_windows)
  if (is.null(ids)) ids <- seq_len(length(bank) * nw)
  out <- vector("list", length(ids))
  last_band <- 0L
  for (i in seq_along(ids)) {
    id <- ids[i]
    b <- (id - 1L) %/% nw + 1L
    w <- (id - 1L) %% nw + 1L
    apply_band <- function(X) gsignal::filtfilt(bank[[b]], X)
    if (spec$filter_scope == "trial") {
      if (last_band != b) filtered <- lapply(x, apply_band)
      trials <- lapply(filtered, .fb_slice, spec$time_windows[[w]], spec)
    } else {
      sliced <- lapply(x, .fb_slice, spec$time_windows[[w]], spec)
      trials <- lapply(sliced, apply_band)
    }
    last_band <- b
    estimate <- switch(spec$cov_type,
                       moment = function(X) crossprod(X) / nrow(X),
                       scatter = crossprod, .resolve_cov_fun(spec$cov_type))
    out[[i]] <- fun(lapply(trials, estimate), id, b, w)
  }
  out
}

.fb_coordinates <- function(p, spec, id, b, w) {
  idx <- .tangent_index(p)
  band <- spec$frequency_bands[[b]]
  win <- spec$time_windows[[w]]
  data.frame(block = id, band = b, low_hz = band[1L], high_hz = band[2L],
             window = w, start = win[1L], end = win[2L], unit = spec$window_unit,
             i = idx$ij[, 1L], j = idx$ij[, 2L], scale = idx$scale,
             name = sprintf("b%d_w%d_%d_%d", b, w, idx$ij[, 1L], idx$ij[, 2L]),
             stringsAsFactors = FALSE, row.names = NULL)
}

# Spatial reduction is optional. Use the extreme generalized eigenvectors
# of class scatters and avoid duplicate directions for multiclass inputs.
.fb_projection <- function(covs, y, spec, epsilon) {
  if (spec$spatial == "none") return(NULL)
  p <- nrow(covs[[1L]])
  if (p < 2L || length(unique(y)) < 2L) stop("CSP needs two channels and two classes.")
  centers <- lapply(split(covs, factor(y)), function(group) Reduce(`+`, group) / length(group))
  W <- .rw_filters(centers, min(p, spec$ncomps), "ovo", epsilon)
  basis <- qr(W)
  W[, basis$pivot[seq_len(basis$rank)], drop = FALSE]
}

.fb_map <- function(covs, spec, epsilon, W, ref = NULL) {
  if (!is.null(W)) covs <- lapply(covs, function(C) crossprod(W, C %*% W))
  if (spec$tangent == "whitened") {
    tg <- map_2_tangent_space(covs, epsilon, P_omega = ref, metric = spec$metric)
    return(list(X = t(tg$S), ref = tg$P_omega))
  }
  if (is.null(ref)) {
    ref <- riemannian_mean(covs, epsilon = epsilon, metric = spec$metric,
                           max_iterations = 100L)
  }
  # Eq. 7 of Fang et al. and Eq. 6 of Li et al. include both outer roots.
  roots <- .spd_roots(ref, epsilon)
  idx <- .tangent_index(nrow(ref))
  X <- .trial_rows(covs, function(C) {
    S <- roots$sqrt %*% log_map(roots, C, eps = epsilon) %*% roots$sqrt
    S[idx$ij] * idx$scale
  }, nrow(idx$ij))
  list(X = X, ref = ref)
}

.fb_score_fold <- function(covs, y, valid, params, spec, epsilon) {
  W <- .fb_projection(covs[!valid], y[!valid], spec, epsilon)
  train <- .fb_map(covs[!valid], spec, epsilon, W)
  test <- .fb_map(covs[valid], spec, epsilon, W, train$ref)
  .twsb_score(train$X, y[!valid], test$X, y[valid], params)
}

.fb_selection <- function(x, y, params, spec, epsilon, raw) {
  folds <- .twsb_folds(y, params)
  pre <- .normalize_preprocess_spec(params$preprocess)
  if (pre$method == "none") {
    # Trial-local filtering and covariance formation can be shared. Refit
    # the supervised projection and tangent reference inside every split.
    by_block <- .fb_blocks(x, spec, function(covs, id, b, w) {
      vapply(seq_len(max(folds)), function(k) {
        .fb_score_fold(covs, y, folds == k, params, spec, epsilon)
      }, numeric(1))
    })
    scores <- do.call(rbind, by_block)
  } else {
    # A learned channel preprocessor also depends on the inner training fold.
    by_fold <- lapply(seq_len(max(folds)), function(k) {
      valid <- folds == k
      fit <- .fit_trial_preprocessor(raw[!valid], pre, epsilon)
      inner <- .apply_trial_preprocessor(raw, fit)
      unlist(.fb_blocks(inner, spec, function(covs, id, b, w) {
        .fb_score_fold(covs, y, valid, params, spec, epsilon)
      }), use.names = FALSE)
    })
    scores <- do.call(cbind, by_fold)
  }
  result <- .twsb_select(scores, params)
  result$folds <- folds
  result
}

.fb_fit <- function(x, y, params, epsilon, select, raw) {
  spec <- .fb_spec(params, select)
  ids <- selection <- NULL
  if (select) {
    selection <- .fb_selection(x, y, params, spec, epsilon, raw)
    ids <- sort(selection$selected_blocks)
  }
  blocks <- .fb_blocks(x, spec, function(covs, id, b, w) {
    W <- .fb_projection(covs, y, spec, epsilon)
    tg <- .fb_map(covs, spec, epsilon, W)
    coords <- .fb_coordinates(nrow(tg$ref), spec, id, b, w)
    list(X = tg$X, ref = tg$ref, coordinates = coords, filter = W)
  }, ids)
  coords <- do.call(rbind, lapply(blocks, "[[", "coordinates"))
  X <- do.call(cbind, lapply(blocks, "[[", "X"))
  colnames(X) <- coords$name
  object <- list(spec = spec, coordinates = coords, references = lapply(blocks, "[[", "ref"),
                 filters = lapply(blocks, "[[", "filter"), selection = selection)
  list(features = X, object = object)
}

.fb_transform <- function(x, object, epsilon) {
  ids <- unique(object$coordinates$block)
  if (!length(ids) || length(ids) != length(object$references) ||
      length(ids) != length(object$filters)) {
    stop("A training reference and filter entry are required for each filter-bank block.")
  }
  blocks <- .fb_blocks(x, object$spec, function(covs, id, b, w) {
    j <- match(id, ids)
    ref <- object$references[[j]]
    if (is.null(ref)) stop("Missing filter-bank training reference.")
    .fb_map(covs, object$spec, epsilon, object$filters[[j]], ref)$X
  }, ids)
  X <- do.call(cbind, blocks)
  colnames(X) <- object$coordinates$name
  X
}

#' Filter-bank tangent features and Riemannian spatial filters
#'
#' Use [feat_ex_train()] with `feature` set to `"FB_TS"`, `"TWSB"` or
#' `"RW_FBCSP"`. Supply the sampling frequency `fs` in Hz in `params`.
#' Each `frequency_bands` entry is a numeric pair in Hz with endpoints
#' strictly inside (0, fs/2). All three methods use offline forward and
#' backward Butterworth filtering. Orders above three use second-order
#' sections. Test trials must use the training units, rate and channel order.
#'
#' @section FB_TS and TWSB:
#' The default passbands are 8-12, 12-16, 16-24 and 24-30 Hz, with
#' `order = 3`. These are configurable package settings. The published
#' studies used larger, overlapping banks. Both methods learn a reference
#' separately in each time window and band.
#'
#' * `time_windows` lists pairs of start and end points. Windows may overlap.
#'   With `window_unit = "fraction"` (default), multiply each endpoint by the
#'   trial length. With `"seconds"`, supply explicit windows relative to the
#'   first sample and multiply by `fs`. Round both boundaries down and take
#'   samples from start + 1 through end, inclusive. At least two must remain.
#' * `FB_TS` defaults to one full window and `filter_scope = "window"`,
#'   filtering each window separately. `TWSB` defaults to the full trial
#'   and its two halves with `filter_scope = "trial"`. In trial mode, samples
#'   outside a window affect the filtered signal inside it.
#' * `cov_type = "moment"` (FB_TS) uses the uncentered cross-product divided
#'   by the number of samples. `"scatter"` (TWSB) uses the cross-product.
#'   `"oas"` and `"lw"` use centered shrinkage estimators.
#' * `spatial = "none"` preserves channel dimensions. With `"csp"`,
#'   the model uses extreme eigenvectors of the class-mean covariance
#'   pairs, keeping up to `ncomps` (default 2) per pair. It discards linearly
#'   dependent projection directions.
#' * `metric` chooses the reference mean (`"riemann"`, `"euclid"` or
#'   `"logeuclid"`, default `"riemann"`). For reference P, `tangent = "ambient"`
#'   (default) multiplies [log_map()] on the left and right by the square
#'   root of P. `"whitened"` returns [map_2_tangent_space()] coordinates.
#'   Both multiply off-diagonal entries by the square root of two.
#' * `object$coordinates` records the band, window, indices, scale and name
#'   of each column. Indices refer to channels or, with CSP, projected
#'   components. `object$references` follows the retained block order.
#'
#' @section TWSB selection:
#' Each candidate block gets a separate softmax model with summed
#' cross-entropy and an L2 penalty (`penalty = 1`, no intercept).
#' The default `folds = 5` uses deterministic stratification within the
#' training set. An integer ID per training trial can define grouped
#' splits instead. IDs must cover 1 through K and every inner training
#' split must contain all classes. Each split refits preprocessing,
#' optional spatial filters and the reference mean.
#' `keep_blocks` defaults to half the blocks rounded up. Mean validation
#' accuracy determines the ranking, with ties resolved by block index.
#' The retained blocks are refitted on all training trials and returned
#' in band then window order. `object$selection` stores fold assignments,
#' fold scores, mean scores, ranking and selected block IDs.
#' The caller chooses the final classifier. The linear selection models
#' are discarded.
#'
#' @section RW_FBCSP:
#' Since 0.4.1, the default passbands are 8-12, 12-16, 16-24 and 24-30 Hz.
#' The defaults `order = 3` and `ncomps = 2` yield eight features for
#' binary classification. Set `order = 6` to change only the filter order.
#' To reproduce the 0.4.0 defaults, also set `ncomps = 4` and
#' `frequency_bands = list(c(8, 13), c(13, 30), c(30, 45))`.
#' [feat_ex_test()] uses the settings stored in the fitted object.
#' `channels` can select an ordered subset of the input channels.
#' By default, `weighting = "uniform"` gives every training trial in a
#' class equal weight and skips pairwise distances. Set
#' `weighting = "distance"` to use the distance weighting of Jihen et al.
#' In each band, the algorithm averages each trial's affine-invariant
#' distances to the other trials in its class and applies softmax to the
#' negative averages. Both modes compute Riemannian class means and
#' return log proportions of projected variances. `ncomps` counts
#' distinct directions per band and contrast (minimum 2).
#' The smallest rank of the pooled training
#' scatters across bands caps this count. Each band must retain at least
#' two independent directions before regularization. Filters come from
#' both ends of the whitened spectrum. For an odd count, the extra
#' direction is the remaining one farthest from 0.5, with ties resolved
#' in channel order. Binary classes form one contrast. For more classes,
#' `multiclass` takes `"ovr"` (default,
#' one against the other class centers) or `"ovo"` (all pairs).
#' `object$weighting` records the selected mode. `object$weights` has
#' one row per trial and one column per band.
#' `object$effective_n` gives the reciprocal sum of squared weights for
#' each band and class. With equal weights it equals the class size.
#'
#' @references
#' Fang et al. (2022). \doi{10.1109/JBHI.2022.3146274}.
#'
#' Li et al. (2024). \doi{10.1007/s11517-024-03103-1}.
#'
#' Jihen et al. (2026). \doi{10.1186/s40708-026-00295-0}.
#' Author implementation, \doi{10.5281/zenodo.15828535}.
#' @examples
#' set.seed(17)
#' x <- lapply(1:14, function(i) matrix(rnorm(128 * 3), 128, 3))
#' y <- rep(c("left", "right"), 6)
#' pars <- list(fs = 128, frequency_bands = list(c(8, 12), c(14, 25)),
#'              time_windows = list(c(0, .5), c(.5, 1)))
#' fb <- feat_ex_train(x[1:12], y, "FB_TS", pars)
#' head(fb$object$coordinates)
#' tw <- feat_ex_train(x[1:12], y, "TWSB", pars)
#' tw$object$selection$scores
#' dim(feat_ex_test(x[13:14], tw$object))
#' rw <- feat_ex_train(x[1:12], y, "RW_FBCSP", list(fs = 128))
#' dim(feat_ex_test(x[13:14], rw$object))
#' rw$object$weighting
#' rw$object$effective_n
#' sixth <- feat_ex_train(x[1:12], y, "RW_FBCSP", list(fs = 128, order = 6L))
#' sixth$object$order
#' weighted <- feat_ex_train(x[1:12], y, "RW_FBCSP",
#'                           list(fs = 128, weighting = "distance"))
#' weighted$object$effective_n
#' @name filter_bank_features
NULL
