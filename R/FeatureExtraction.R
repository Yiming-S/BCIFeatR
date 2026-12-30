# Module: Feature extraction dispatchers and shared preprocessing/validation helpers.
# Scope: Converts trial/session inputs into feature matrices for all supported methods
# and preserves train-time objects required for deterministic test-time transforms.

#' Normalize scalar-like parameters from list wrappers.
#'
#' @param x A scalar value or a single-element list containing a scalar.
#' @return Scalar value used by downstream parameter readers.
.as_scalar_param <- function(x) {
  if (!is.list(x)) return(x)
  if (length(x) != 1L) stop("A parameter list wrapper must contain exactly one value.")
  x[[1L]]
}

#' Subset trial matrices to a channel index set (no-op for the full set).
#'
#' @param trials List of trial matrices.
#' @param ch Integer channel indices, or NULL for all channels.
#' @return List of (possibly column-subset) trial matrices.
.apply_channel_subset <- function(trials, ch) {
  if (is.null(ch)) return(trials)
  nch <- ncol(as.matrix(trials[[1]]))
  if (!is.numeric(ch) || !length(ch) || any(!is.finite(ch)) ||
      any(ch < 1 | ch != floor(ch)) || anyDuplicated(ch)) {
    stop("Use unique positive integer channel indices.")
  }
  if (any(ch > nch)) stop("Channel index exceeds the number of input channels.")
  if (identical(ch, seq_len(nch))) return(trials)
  lapply(trials, function(M) as.matrix(M)[, ch, drop = FALSE])
}

#' Filter-bank CSP feature extraction with the per-band band-pass applied.
#'
#' Canonical FBCSP/FBCSSP band-pass each trial to band b BEFORE applying that
#' band's spatial filter; this helper does exactly that at both train and test
#' time (the earlier path projected the broadband trial, discarding the band
#' selectivity the filters were trained for). For FBCSP (`mode = "concat"`) the
#' per-band log-variances are concatenated; for FBCSSP (`mode = "sum"`) the
#' per-band projections (whose filters already fold in the second stage) are
#' summed before a single log-variance, which is algebraically the two-stage
#' projection.
#'
#' @param trials List of trial matrices.
#' @param filters List of per-band spatial filters.
#' @param fs Sampling rate (Hz).
#' @param frequency_bands List of `c(low, high)` bands.
#' @param order Butterworth order (matches the filters' training order, 3).
#' @param channels Channel subset used at training, or NULL.
#' @param mode `"concat"` (FBCSP) or `"sum"` (FBCSSP).
#' @return Numeric feature matrix (`n_trials x n_features`).
#' @keywords internal
.csp_bank_features <- function(trials, filters, fs, frequency_bands, order,
                               channels, mode) {
  trials <- .apply_channel_subset(trials, channels)
  bank <- build_bandpass_bank(fs, frequency_bands, order)
  nb <- length(filters)
  if (identical(mode, "concat")) {
    nf <- sum(vapply(filters, ncol, integer(1)))
    .trial_rows(trials, function(M) {
      M <- as.matrix(M)
      unlist(lapply(seq_len(nb), function(b) {
        proj <- gsignal::filtfilt(bank[[b]], M) %*% filters[[b]]
        .log_power(.col_vars(proj))
      }))
    }, nf)
  } else {
    nf <- ncol(filters[[1]])
    .trial_rows(trials, function(M) {
      M <- as.matrix(M)
      acc <- Reduce(`+`, lapply(seq_len(nb), function(b) {
        gsignal::filtfilt(bank[[b]], M) %*% filters[[b]]
      }))
      .log_power(.col_vars(acc))
    }, nf)
  }
}

# vapply simplifies a single feature to a vector, so t() alone would swap
# trials and features for this case. Keep the row contract for all widths.
.trial_rows <- function(x, f, width) {
  if (width == 1L) return(do.call(rbind, lapply(x, f)))
  t(vapply(x, f, numeric(width)))
}

#' Apply second-stage CSP projection when provided.
#'
#' @param filtered_trials List of trial matrices after first-stage filtering.
#' @param filter2 Optional second-stage projection matrix.
#' @return List of projected trial matrices.
.apply_optional_filter2 <- function(filtered_trials, filter2) {
  if (is.null(filter2)) return(filtered_trials)
  lapply(filtered_trials, function(M) {
    if (ncol(M) == nrow(filter2)) {
      M %*% filter2
    } else if (ncol(M) == ncol(filter2)) {
      M %*% t(filter2)
    } else {
      stop("filter2 dimensions incompatible with trial matrix")
    }
  })
}

#' Vectorize upper-triangular entries from a covariance-like matrix list.
#'
#' @param mats List of square matrices.
#' @param mask Optional logical upper-triangular mask reused across train/test.
#' @return List with `features` matrix and the `mask` used for extraction.
.extract_upper_tri_features <- function(mats, mask = NULL) {
  stopifnot(is.list(mats), length(mats) > 0L)
  if (is.null(mask)) mask <- upper.tri(mats[[1]], diag = TRUE)
  feats <- .trial_rows(mats, function(M) M[mask], sum(mask))
  list(features = feats, mask = mask)
}

#' Resolve covariance estimator function from type string.
#'
#' @param cov_type One of `"oas"` or `"lw"`.
#' @return Covariance estimator function.
.resolve_cov_fun <- function(cov_type) {
  switch(tolower(cov_type),
         oas = oas_covariance,
         lw  = LW_covariance,
         stop("`cov_type` must be 'oas' or 'lw'."))
}

.required_runtime_pkgs <- c("gsignal")

#' Ensure required runtime dependencies are available.
#'
#' @return Invisibly returns TRUE or raises an error with install instructions.
.assert_runtime_dependencies <- function() {
  missing <- .required_runtime_pkgs[
    !vapply(.required_runtime_pkgs, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing) > 0L) {
    quoted <- paste(sprintf('"%s"', missing), collapse = ", ")
    stop(
      sprintf(
        "Missing required package(s): %s. Install with install.packages(c(%s)).",
        paste(missing, collapse = ", "),
        quoted
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.is_positive_intish_scalar <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0 && (as.integer(x) == x)
}

.validate_frequency_bands <- function(frequency_bands, fs) {
  if (!is.list(frequency_bands) || length(frequency_bands) == 0L) {
    stop("`params$frequency_bands` must be a non-empty list of c(low, high) bands.")
  }
  for (i in seq_along(frequency_bands)) {
    band <- frequency_bands[[i]]
    if (!is.numeric(band) || length(band) != 2L || any(!is.finite(band))) {
      stop(sprintf("`params$frequency_bands[[%d]]` must be numeric length-2.", i))
    }
    lo <- band[1]
    hi <- band[2]
    if (lo <= 0 || hi <= 0 || lo >= hi) {
      stop(sprintf("`params$frequency_bands[[%d]]` must satisfy 0 < low < high.", i))
    }
    if (!is.null(fs) && hi >= fs / 2) {
      stop(sprintf("`params$frequency_bands[[%d]]$high` must be < fs/2.", i))
    }
  }
  frequency_bands
}

.validate_feature_params <- function(feature, params) {
  if (is.null(params)) params <- list()
  if (!is.list(params)) stop("`params` must be a list.")

  if (feature %in% c("Riemannian", "ACM_TS")) {
    if (is.null(params$use_filter)) params$use_filter <- FALSE
    if (!(isTRUE(params$use_filter) || isFALSE(params$use_filter) ||
          identical(params$use_filter, "fgda"))) {
      stop("`params$use_filter` must be TRUE, FALSE, or 'fgda'.")
    }
  }
  if (feature == "logvar_pca") {
    if (!.is_positive_intish_scalar(params$ncomps)) {
      stop("`params$ncomps` must be a positive integer for logvar_pca.")
    }
    params$ncomps <- as.integer(params$ncomps)
  } else if (feature == "CSP") {
    if (is.null(params$ncomps)) params$ncomps <- 6L
    if (!.is_positive_intish_scalar(params$ncomps)) {
      stop("`params$ncomps` must be a positive integer for CSP.")
    }
    params$ncomps <- as.integer(params$ncomps)
  } else if (feature %in% c("FBCSP", "FBCSSP")) {
    if (!is.numeric(params$fs) || length(params$fs) != 1L || !is.finite(params$fs) || params$fs <= 0) {
      stop("`params$fs` must be a positive scalar for FBCSP/FBCSSP.")
    }
    params$frequency_bands <- .validate_frequency_bands(params$frequency_bands, fs = params$fs)
    if (is.null(params$ncomps)) {
      params$ncomps <- if (feature == "FBCSSP") c(3L, 3L) else 5L
    }
    ncomps <- .as_scalar_param(params$ncomps)
    allowed_lengths <- if (feature == "FBCSSP") 1:2 else 1L
    if (!is.numeric(ncomps) || !length(ncomps) %in% allowed_lengths ||
        any(!is.finite(ncomps)) || any(ncomps <= 0 | ncomps != floor(ncomps))) {
      stop("`params$ncomps` must be a positive integer or two stage counts for FBCSSP.")
    }
    params$ncomps <- ncomps
    if (!is.null(params$channels)) {
      channels <- .as_scalar_param(params$channels)
      params$channels <- channels
    }
  } else if (feature == "TS") {
    if (is.null(params$cov_type)) params$cov_type <- "oas"
    .resolve_cov_fun(params$cov_type)
  } else if (feature == "ACM_TS") {
    if (is.null(params$order)) params$order <- 2L
    if (is.null(params$delay)) params$delay <- 1L
    if (is.null(params$shrinkage)) params$shrinkage <- "oas"
    if (!.is_positive_intish_scalar(params$order)) {
      stop("`params$order` must be a positive integer for ACM_TS.")
    }
    if (!.is_positive_intish_scalar(params$delay)) {
      stop("`params$delay` must be a positive integer for ACM_TS.")
    }
    params$order <- as.integer(params$order)
    params$delay <- as.integer(params$delay)
    params$shrinkage <- match.arg(params$shrinkage, c("no", "LW", "oas"))
  } else if (feature == "Riemannian") {
    if (is.null(params$cov_type)) params$cov_type <- "oas"
    .resolve_cov_fun(params$cov_type)
    if (is.null(params$representation)) params$representation <- "logmap"
    params$representation <- match.arg(params$representation, c("logmap", "covariance"))
    if (is.null(params$jitter_sd)) params$jitter_sd <- 0
    if (!is.null(params$jitter_sd) &&
        (!is.numeric(params$jitter_sd) || length(params$jitter_sd) != 1L ||
         !is.finite(params$jitter_sd) || params$jitter_sd < 0)) {
      stop("`params$jitter_sd` must be a non-negative scalar for Riemannian.")
    }
  } else if (feature == "bandpower") {
    if (!is.numeric(params$fs) || length(params$fs) != 1L ||
        !is.finite(params$fs) || params$fs <= 0) {
      stop("`params$fs` must be a positive scalar for bandpower.")
    }
    params$frequency_bands <- .validate_frequency_bands(params$frequency_bands, fs = params$fs)
    if (is.null(params$order)) params$order <- 3L
    if (!.is_positive_intish_scalar(params$order)) {
      stop("`params$order` must be a positive integer for bandpower.")
    }
    params$order <- as.integer(params$order)
    if (is.null(params$relative)) params$relative <- FALSE
    if (!is.logical(params$relative) || length(params$relative) != 1L) {
      stop("`params$relative` must be a logical scalar for bandpower.")
    }
  } else if (feature == "Hjorth") {
    if (is.null(params$log_activity)) params$log_activity <- FALSE
    if (!is.logical(params$log_activity) || length(params$log_activity) != 1L) {
      stop("`params$log_activity` must be a logical scalar for Hjorth.")
    }
  } else if (feature == "MVAR") {
    if (is.null(params$order)) params$order <- 3L
    if (!.is_positive_intish_scalar(params$order)) {
      stop("`params$order` must be a positive integer for MVAR.")
    }
    params$order <- as.integer(params$order)
    if (is.null(params$include_Q)) params$include_Q <- TRUE
    if (!is.logical(params$include_Q) || length(params$include_Q) != 1L) {
      stop("`params$include_Q` must be a logical scalar for MVAR.")
    }
  } else if (feature == "MSVAR") {
    if (is.null(params$M)) params$M <- 2L
    if (is.null(params$p)) params$p <- 1L
    if (!.is_positive_intish_scalar(params$M) || params$M < 2) {
      stop("`params$M` (regimes) must be an integer >= 2 for MSVAR.")
    }
    if (!.is_positive_intish_scalar(params$p)) {
      stop("`params$p` (VAR order) must be a positive integer for MSVAR.")
    }
    params$M <- as.integer(params$M)
    params$p <- as.integer(params$p)
    if (is.null(params$normalization)) params$normalization <- "trial"
    params$normalization <- match.arg(params$normalization, c("trial", "training"))
    if (is.null(params$include_occupancy)) params$include_occupancy <- FALSE
    if (!is.logical(params$include_occupancy) || length(params$include_occupancy) != 1L) {
      stop("`params$include_occupancy` must be a logical scalar for MSVAR.")
    }
    if (!is.null(params$control) && !is.list(params$control)) {
      stop("`params$control` must be a list for MSVAR.")
    }
  }
  params
}

#' Add deterministic jitter to break exact ties in flattened SPD features.
#'
#' @param feats Numeric feature matrix.
#' @param jitter_sd Non-negative jitter scale.
#' @return Feature matrix with deterministic perturbation.
.add_deterministic_jitter <- function(feats, jitter_sd = 0) {
  if (is.null(jitter_sd) || !is.finite(jitter_sd) || jitter_sd <= 0) return(feats)
  # Content-based deterministic perturbation: each element's jitter is a pure
  # (RNG-free) function of its own value and column, so it (a) breaks exact ties
  # without imprinting a row/index ramp a linear classifier could latch onto and
  # (b) is batch-invariant -- the same trial yields the same features whether it
  # is transformed alone or inside a larger batch. The classic fract-sin hash
  # maps (value, column) into a pseudo-uniform number in [0, 1).
  col_idx <- matrix(seq_len(ncol(feats)), nrow(feats), ncol(feats), byrow = TRUE)
  h <- sin(feats * 12.9898 + col_idx * 78.233) * 43758.5453
  u <- h - floor(h)                       # pseudo-uniform in [0, 1)
  feats + jitter_sd * (2 * u - 1)         # symmetric perturbation in [-sd, sd]
}

#' Normalize a SimAM attention configuration to a canonical spec.
#'
#' Accepts `NULL`/`FALSE` (disabled), `TRUE` (vanilla defaults), a method-name
#' string, or a list with `method`/`lambda`/`eps`.
#'
#' @param simam SimAM configuration as described above.
#' @return List with `enabled` and, when enabled, `method`/`lambda`/`eps`.
#' @keywords internal
.normalize_simam_spec <- function(simam) {
  if (is.null(simam) || isFALSE(simam)) return(list(enabled = FALSE))
  methods <- c("vanilla", "robust", "corr")
  # lambda = NULL lets simAM() apply its scale-invariant per-method default.
  if (isTRUE(simam)) {
    return(list(enabled = TRUE, method = "vanilla", lambda = NULL, eps = 1e-4))
  }
  if (is.character(simam) && length(simam) == 1L) {
    return(list(enabled = TRUE, method = match.arg(tolower(simam), methods),
                lambda = NULL, eps = 1e-4))
  }
  if (is.list(simam)) {
    method <- if (is.null(simam$method)) "vanilla" else
      match.arg(tolower(simam$method), methods)
    lambda <- simam$lambda
    eps    <- if (is.null(simam$eps)) 1e-4 else simam$eps
    if (!is.null(lambda) &&
        (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda))) {
      stop("`params$simam$lambda` must be a finite scalar (or NULL).")
    }
    if (!is.numeric(eps) || length(eps) != 1L || !is.finite(eps) || eps <= 0) {
      stop("`params$simam$eps` must be a positive scalar.")
    }
    return(list(enabled = TRUE, method = method, lambda = lambda, eps = eps))
  }
  stop("`params$simam` must be NULL/logical, a method name, or a list.")
}

#' Apply a normalized SimAM spec to a trial list.
#'
#' @param trials List of trial matrices.
#' @param spec Spec from `.normalize_simam_spec()`.
#' @return List of (possibly re-weighted) trial matrices.
#' @keywords internal
.apply_simam <- function(trials, spec) {
  if (is.null(spec) || !isTRUE(spec$enabled)) return(lapply(trials, as.matrix))
  simAM(lapply(trials, as.matrix),
        method = spec$method, lambda = spec$lambda, eps = spec$eps)
}

#' Normalize preprocess configuration to a canonical method list.
#'
#' @param preprocess NULL, scalar method name, or list with `method`.
#' @return List with normalized `method`.
.normalize_preprocess_spec <- function(preprocess) {
  if (is.null(preprocess)) return(list(method = "none"))
  if (is.character(preprocess) && length(preprocess) == 1L) {
    method <- tolower(preprocess)
    if (method == "zscore") method <- "scale"
    if (!method %in% c("none", "center", "scale", "whiten")) {
      stop("`params$preprocess` must be one of: none, center, scale, whiten.")
    }
    return(list(method = method))
  }
  if (is.list(preprocess)) {
    method <- if (is.null(preprocess$method)) "none" else tolower(preprocess$method)
    if (method == "zscore") method <- "scale"
    if (!method %in% c("none", "center", "scale", "whiten")) {
      stop("`params$preprocess$method` must be one of: none, center, scale, whiten.")
    }
    return(list(method = method))
  }
  stop("`params$preprocess` must be NULL, character scalar, or list.")
}

#' Fit channel-wise preprocessing statistics on trial data.
#'
#' @param trials List of trial matrices.
#' @param preprocess Normalized preprocess specification.
#' @param epsilon Lower bound for whitening eigenvalues.
#' @return Preprocessor object consumed by `.apply_trial_preprocessor()`.
.fit_trial_preprocessor <- function(trials, preprocess, epsilon = 1e-6) {
  method <- preprocess$method
  if (method == "none") return(list(method = "none"))

  Xall <- do.call(rbind, lapply(trials, as.matrix))
  center <- colMeans(Xall)
  scalev <- apply(Xall, 2, stats::sd)
  scalev[!is.finite(scalev) | scalev <= 0] <- 1

  if (method == "center") {
    return(list(method = method, center = center))
  }
  if (method == "scale") {
    return(list(method = method, center = center, scale = scalev))
  }

  # Whitening = standardize, estimate covariance, then apply inverse square root.
  Z <- sweep(sweep(Xall, 2, center, "-"), 2, scalev, "/")
  S <- stats::cov(Z)
  S <- (S + t(S)) / 2
  eig <- eigen(S, symmetric = TRUE)
  lam <- pmax(eig$values, epsilon)
  V <- eig$vectors
  whitener <- V %*% (t(V) / sqrt(lam))
  list(method = method, center = center, scale = scalev, whitener = whitener)
}

#' Apply a fitted preprocessor to each trial matrix.
#'
#' @param trials List of trial matrices.
#' @param preproc Object returned by `.fit_trial_preprocessor()`.
#' @return List of transformed trial matrices.
.apply_trial_preprocessor <- function(trials, preproc) {
  if (is.null(preproc) || is.null(preproc$method) || identical(preproc$method, "none")) {
    return(lapply(trials, as.matrix))
  }

  lapply(trials, function(tr) {
    M <- as.matrix(tr)
    if (identical(preproc$method, "center")) {
      return(sweep(M, 2, preproc$center, "-"))
    }
    if (identical(preproc$method, "scale")) {
      return(sweep(sweep(M, 2, preproc$center, "-"), 2, preproc$scale, "/"))
    }
    if (identical(preproc$method, "whiten")) {
      Z <- sweep(sweep(M, 2, preproc$center, "-"), 2, preproc$scale, "/")
      return(Z %*% preproc$whitener)
    }
    stop("Unknown preprocess method in object.")
  })
}

#' Validate a single trial matrix shape and numeric finiteness.
#'
#' @param trial Candidate trial matrix.
#' @param path Name used in error messages.
#' @return Invisibly returns NULL or raises an error.
.assert_trial_matrix <- function(trial, path) {
  if (!is.matrix(trial)) stop(sprintf("%s must be a matrix.", path))
  if (!is.numeric(trial)) stop(sprintf("%s must be numeric.", path))
  if (nrow(trial) < 2L) stop(sprintf("%s must have at least 2 rows.", path))
  if (ncol(trial) < 1L) stop(sprintf("%s must have at least 1 column.", path))
  if (any(!is.finite(trial))) stop(sprintf("%s contains non-finite values.", path))
}

#' Validate trial-list contract and channel consistency.
#'
#' @param trials List of trial matrices.
#' @param path Name used in error messages.
#' @return Invisibly returns NULL or raises an error.
.validate_trial_list <- function(trials, path = "x") {
  if (!is.list(trials) || length(trials) == 0L) {
    stop(sprintf("%s must be a non-empty trial list.", path))
  }
  for (i in seq_along(trials)) {
    .assert_trial_matrix(trials[[i]], sprintf("%s[[%d]]", path, i))
  }
  nch <- vapply(trials, ncol, integer(1))
  if (any(nch != nch[1])) {
    stop(sprintf("%s trials must have the same number of channels.", path))
  }
}

# Keep positional input for unnamed training trials. When labels exist, never
# project a matrix with missing, duplicated or permuted electrode names.
.channel_schema <- function(x) {
  labels <- colnames(x[[1L]])
  if (!is.null(labels) && (anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels))) {
    stop("Training channel names must be unique and non-empty.")
  }
  schema <- list(n_channels = ncol(x[[1L]]), channel_names = labels)
  .check_channels(x, schema)
  schema
}

.check_channels <- function(x, schema) {
  if (is.null(schema)) return(invisible(NULL))
  for (i in seq_along(x)) {
    if (!identical(ncol(x[[i]]), schema$n_channels)) {
      stop(sprintf("Trial %d must have %d channels.", i, schema$n_channels))
    }
    if (!identical(colnames(x[[i]]), schema$channel_names)) {
      stop(sprintf("Trial %d channel names and order must match training data.", i))
    }
  }
  invisible(NULL)
}

#' Validate label vector/list against trial count.
#'
#' @param labels Labels to validate.
#' @param n_trials Expected number of trials.
#' @param path Name used in error messages.
#' @param allow_null Whether NULL labels are accepted.
#' @return Invisibly returns NULL or raises an error.
.validate_labels <- function(labels, n_trials, path = "y", allow_null = FALSE) {
  if (allow_null && is.null(labels)) return(invisible(NULL))
  if (is.null(labels)) stop(sprintf("%s must not be NULL.", path))
  if (length(labels) != n_trials) stop(sprintf("length(%s) must equal number of trials.", path))
  if (any(is.na(labels))) stop(sprintf("%s contains NA labels.", path))
}

#' Validate training input contract for trial-list and session-list modes.
#'
#' @param x Trial list or session list.
#' @param y Label vector or label-list aligned with `x`.
#' @param feature Feature mode to enforce feature-specific constraints.
#' @return Invisibly returns NULL or raises an error.
.validate_train_contract <- function(x, y, feature) {
  if (!is.list(x) || length(x) == 0L) stop("`x` must be a non-empty list.")
  input_is_session_list <- is.list(x[[1]])

  if (input_is_session_list) {
    if (feature == "ATM" && is.null(y)) {
      for (i in seq_along(x)) {
        .validate_trial_list(x[[i]], sprintf("x[[%d]]", i))
      }
    } else {
      if (!is.list(y) || length(y) != length(x)) {
        stop("For session-list input, `y` must be a list with the same length as `x`.")
      }
      for (i in seq_along(x)) {
        .validate_trial_list(x[[i]], sprintf("x[[%d]]", i))
        .validate_labels(y[[i]], length(x[[i]]), sprintf("y[[%d]]", i), allow_null = (feature == "ATM"))
        if (feature %in% c("CSP", "FBCSP", "FBCSSP", "RW_FBCSP", "TWSB", "MSVAR") &&
            !is.null(y[[i]]) && length(unique(y[[i]])) < 2L) {
          stop(sprintf("%s requires at least two classes in y[[%d]].", feature, i))
        }
      }
    }
  } else {
    .validate_trial_list(x, "x")
    .validate_labels(y, length(x), "y", allow_null = (feature == "ATM"))
    if (feature %in% c("CSP", "FBCSP", "FBCSSP", "RW_FBCSP", "TWSB") && !is.null(y) && length(unique(y)) < 2L) {
      stop(sprintf("%s requires at least two classes in y.", feature))
    }
  }
}

#' Validate test-time contract for selected feature mode.
#'
#' @param x Trial list.
#' @param object Train-time object produced by `featEx4Train`.
#' @param feature Feature mode name.
#' @return Invisibly returns NULL or raises an error.
.validate_test_contract <- function(x, object, feature) {
  .validate_trial_list(x, "x")
  if (feature != "logvar" && is.null(object)) {
    stop("`object` must be provided for this feature in featEx4Test().")
  }
  if (feature %in% c("FBCSP", "FBCSSP") && is.null(object$filter)) {
    stop("`object$filter` is required for FBCSP/FBCSSP test transform.")
  }
}

#' Build standardized metadata for train outputs.
#'
#' @param feature Feature mode name.
#' @param feats Feature matrix.
#' @param preprocess_method Preprocess method string.
#' @param params Raw parameter list used during training.
#' @return Metadata list stored in `object$metadata`.
.build_metadata <- function(feature, feats, preprocess_method, params = NULL) {
  list(
    feature = feature,
    n_trials = nrow(feats),
    n_features = ncol(feats),
    feature_names = colnames(feats),
    preprocess = preprocess_method,
    version = as.character(utils::packageVersion("BCIFeatR")),
    params = params
  )
}

#' Attach preprocessor and metadata to a feature-extraction object uniformly.
#'
#' Keeps every feature branch in `featEx4Train` consistent so new branches
#' cannot accidentally ship without `$preprocess` or `$metadata`.
#'
#' @param obj Branch-specific train-time object.
#' @param feature Feature name (passes through to metadata).
#' @param feats Feature matrix (only shape is used).
#' @param preproc_obj Fitted preprocessor from `.fit_trial_preprocessor()`.
#' @param params Parameter list as received by the branch.
#' @return Augmented object with `$preprocess` and `$metadata`.
#' @keywords internal
.finalize_obj <- function(obj, feature, feats, preproc_obj, params) {
  obj$preprocess <- preproc_obj
  obj$metadata <- .build_metadata(
    feature = feature,
    feats = feats,
    preprocess_method = preproc_obj$method,
    params = params
  )
  obj
}


# Validate cached covariances against this fold before accepting them. A bare
# matrix list carries no evidence of the trial order or estimator that made it.
.trial_covariances <- function(trials, cov_type, cache, skip_validation) {
  estimate <- .resolve_cov_fun(cov_type)
  if (is.null(cache)) return(lapply(trials, estimate))
  if (!is.list(cache) || length(cache) != length(trials)) {
    stop("`cov_list` must contain one covariance per training trial.")
  }
  if (!is.null(names(cache)) && !is.null(names(trials)) &&
      !identical(names(cache), names(trials))) {
    stop("`cov_list` trial names and order must match the training fold.")
  }
  p <- ncol(trials[[1L]])
  for (j in seq_along(cache)) {
    M <- cache[[j]]
    if (!is.numeric(M) || !identical(dim(M), c(p, p)) || any(!is.finite(M)) ||
        max(abs(M - t(M))) > 1e-10 * max(abs(M))) {
      stop(sprintf("`cov_list[[%d]]` must be a finite symmetric %d x %d matrix.", j, p, p))
    }
    if (!isTRUE(skip_validation)) {
      ref <- estimate(trials[[j]])
      if (max(abs(M - ref)) > 1e-9 * max(abs(ref))) {
        stop(sprintf("`cov_list[[%d]]` does not match the trial, order or estimator.", j))
      }
    }
  }
  cache
}

.fit_manifold_filter <- function(covs, labels, method, epsilon, metric) {
  if (isFALSE(method)) return(NULL)
  if (identical(method, "fgda")) {
    return(fgda_filters(covs, labels, epsilon = epsilon, metric = metric))
  }
  riem_var_select(covs, epsilon = epsilon, metric = metric)
}

.filter_covariances <- function(covs, filter, epsilon) {
  if (is.null(filter)) return(covs)
  lapply(covs, geodesic_filtering, P_omega = filter$P_omega,
         W_tilde = filter$W_tilde, epsilon = epsilon)
}

.riemannian_features <- function(covs, object, epsilon) {
  # A missing representation denotes an older, covariance-based object.
  if (identical(object$representation, "logmap")) {
    roots <- .spd_roots(object$mean_cov, epsilon)
    covs <- lapply(covs, function(M) log_map(roots, M, eps = epsilon))
  }
  flat <- .extract_upper_tri_features(covs, object$mask)
  .add_deterministic_jitter(flat$features, object$jitter_sd)
}

#' Train feature extractors and compute feature matrix.
#'
#' Supports both trial-list input (`x` is list of matrices) and session-list input
#' (`x` is list of trial lists). Returns train-time state required to reproduce the
#' same transform in `featEx4Test`.
#'
#' @param x Trial list or session list.
#' @param y Labels aligned with `x`; can be NULL only for ATM.
#' @param feature One of logvar/logvar_pca/CSP/FBCSP/FBCSSP/TS/ACM_TS/Riemannian/
#'   ATM/bandpower/Hjorth/MVAR/MSVAR/FB_TS/TWSB/RW_FBCSP.
#' @param params Feature-specific parameter list. For SPD-based features (`TS`,
#'   `ACM_TS`, `Riemannian`) the optional field `params$metric` selects the
#'   tangent-space reference metric (`"euclid"` default, `"logeuclid"`,
#'   `"riemann"`). `Riemannian` returns the unweighted upper triangle of
#'   the whitened log map in column order. Use `representation = "covariance"`
#'   to extract covariance entries instead. Optional deterministic perturbation
#'   `jitter_sd` defaults to zero. For `ACM_TS` and `Riemannian`, `use_filter`
#'   can be FALSE (default), TRUE for variable selection, or `"fgda"` for
#'   supervised filtering. For `TS` and `Riemannian`, `cov_list` accepts raw
#'   trial covariances for one session in training order, without preprocessing
#'   or SimAM. By default they are checked against the named estimator.
#'   Use `skip_validation = TRUE` to reuse a previously verified cache without
#'   recomputing it. For `FBCSSP`, `ncomps` accepts one count or two stage counts.
#'   For `MSVAR`, `normalization` is `"trial"` or `"training"`. See [msvar_train()].
#'   For `FB_TS`, `TWSB` and `RW_FBCSP`, supply `fs` in Hz.
#'   `RW_FBCSP` defaults to 8-12, 12-16, 16-24 and 24-30 Hz, `order = 3`,
#'   `ncomps = 2` per band and contrast, and equal weights (`weighting = "uniform"`).
#'   Use `order = 6` for sixth-order filtering or `weighting = "distance"`
#'   for within-class distance weighting. See
#'   [filter_bank_features] for windows, frequency bands, reference matrices,
#'   trial weights, optional settings and examples.
#' @param epsilon Relative eigenvalue floor for SPD operations, stored for testing.
#' @param simplify Whether to unwrap a single-session return to a single object.
#' @param skip_validation When `TRUE`, bypasses the per-trial finiteness and
#'   label-contract checks. Intended for tight CV loops where callers have
#'   already validated inputs upstream; never set this on untrusted data.
#' @return List with `features` matrix and `object`; or list of such results for sessions.
#'   For `TS`, `ACM_TS` and `Riemannian`, `object$coordinates` gives the
#'   matrix row, column and multiplier for each feature in output order.
#' @examples
#' set.seed(1)
#' x <- lapply(1:8, function(i) matrix(rnorm(128 * 4), 128, 4))
#' y <- factor(rep(c("L", "R"), each = 4))
#' fit <- featEx4Train(x, y, feature = "CSP", params = list(ncomps = 2L))
#' X_train <- fit$features
#' X_test  <- featEx4Test(x, fit$object, feature = "CSP")
#' @export
featEx4Train <- function(x, y, feature,
                         params = list(), epsilon = 1e-6, simplify = TRUE,
                         skip_validation = FALSE) {

  .assert_runtime_dependencies()
  valid_features <- c("logvar", "logvar_pca", "CSP", "FBCSP", "FBCSSP",
                      "TS", "ACM_TS", "Riemannian", "ATM", "FB_TS", "TWSB", "RW_FBCSP",
                      "bandpower", "Hjorth", "MVAR", "MSVAR")
  feature <- match.arg(feature, valid_features)
  params <- .validate_feature_params(feature, params)
  .check_spd_epsilon(epsilon)
  if (!isTRUE(skip_validation)) .validate_train_contract(x, y, feature)
  # Resolve SPD mean metric once; individual branches read it below.
  metric <- if (is.null(params$metric)) "euclid" else
    match.arg(tolower(params$metric), c("euclid", "logeuclid", "riemann"))

  input_is_session_list <- is.list(x[[1]])
  n_sess <- if (input_is_session_list) length(x) else 1L

  cache <- params$cov_list
  params$cov_list <- NULL
  simam_spec <- .normalize_simam_spec(params$simam)
  preproc_spec <- .normalize_preprocess_spec(params$preprocess)
  if (!is.null(cache) && (!feature %in% c("TS", "Riemannian") ||
                          input_is_session_list || isTRUE(simam_spec$enabled) ||
                          preproc_spec$method != "none")) {
    stop("`cov_list` requires a single raw trial list for TS or Riemannian without preprocessing or SimAM.")
  }
  result <- vector("list", n_sess)
  for (i in seq_len(n_sess)) {
    # Unify input handling so each iteration works on a single session.
    if (input_is_session_list) {
      session_x <- x[[i]]
      session_y <- if (is.null(y)) NULL else y[[i]]
    } else {
      session_x <- x
      session_y <- y
    }

    # Optional SimAM attention re-weighting precedes channel preprocessing.
    schema <- .channel_schema(session_x)
    session_x_att <- .apply_simam(session_x, simam_spec)
    preproc_obj  <- .fit_trial_preprocessor(session_x_att, preproc_spec, epsilon = epsilon)
    # All feature branches operate on the same preprocessed trials.
    session_x_proc <- .apply_trial_preprocessor(session_x_att, preproc_obj)

    if (feature == "logvar") {
      feats <- log_var(session_x_proc)
      obj <- list()

    } else if (feature == "logvar_pca") {
      ncomps <- params$ncomps
      if (ncomps > ncol(session_x_proc[[1L]])) stop("`ncomps` exceeds the channel count.")
      Xall <- do.call(rbind, session_x_proc)
      pca_res <- logvar_transform(Xall, NULL, FALSE, ncomps)
      pca_mod <- pca_res$pca_model
      attr(pca_mod, "ncomps") <- ncomps
      trial_feats <- lapply(
        session_x_proc,
        function(tr) logvar_transform(tr, pca_mod, TRUE, ncomps)$logvar
      )
      feats <- do.call(rbind, trial_feats)
      obj <- list(pca_mod = pca_mod, ncomps = ncomps)

    } else if (feature == "CSP") {
      ncomps <- params$ncomps
      csp_obj <- multiclass_csp(session_x_proc, session_y, ncomps)
      proj <- lapply(session_x_proc, `%*%`, csp_obj$filter)
      feats <- log_var(proj)
      obj <- csp_obj

    } else if (feature %in% c("FBCSP", "FBCSSP")) {
      ncomps <- .as_scalar_param(params$ncomps)
      fs <- params$fs
      ch <- .as_scalar_param(params$channels)
      frequency_bands <- params$frequency_bands
      csp_info <- prepare_csp_filters(
        data_train = session_x_proc,
        labels_train = session_y,
        fs = fs,
        channels = ch,
        frequency_bands = frequency_bands,
        csp_type = feature,
        ncomps = ncomps
      )
      # Apply the per-band band-pass before each band's spatial filter (canonical
      # FBCSP/FBCSSP), at both train and test, via the shared helper.
      order <- 3L
      mode  <- if (feature == "FBCSP") "concat" else "sum"
      feats <- .csp_bank_features(session_x_proc, csp_info$filter, fs,
                                  frequency_bands, order, ch, mode)
      obj <- list(filter = csp_info$filter, fs = fs,
                  frequency_bands = frequency_bands, order = order,
                  channels = ch, mode = mode)

    } else if (feature %in% c("FB_TS", "TWSB", "RW_FBCSP")) {
      fit <- if (feature %in% c("FB_TS", "TWSB")) {
        .fb_fit(session_x_proc, session_y, params, epsilon, feature == "TWSB", session_x_att)
      } else {
        .rw_fbcsp_fit(session_x_proc, session_y, params, epsilon)
      }
      feats <- fit$features
      obj <- fit$object

    } else if (feature %in% c("TS", "ACM_TS", "Riemannian")) {
      if (feature == "ACM_TS") {
        cov_list <- compute_ACM(session_x_proc, params$order, params$delay, params$shrinkage)
        obj <- list(order = params$order, delay = params$delay, shrinkage = params$shrinkage)
      } else {
        cov_list <- .trial_covariances(session_x_proc, params$cov_type, cache, skip_validation)
        obj <- list(cov_type = tolower(params$cov_type))
      }
      obj$metric <- metric
      if (feature != "TS") {
        obj$use_filter <- params$use_filter
        obj$varsel <- .fit_manifold_filter(cov_list, session_y, params$use_filter, epsilon, metric)
        cov_list <- .filter_covariances(cov_list, obj$varsel, epsilon)
      }
      if (feature == "Riemannian") {
        obj$representation <- params$representation
        obj$jitter_sd <- params$jitter_sd
        obj$mask <- upper.tri(cov_list[[1L]], diag = TRUE)
        ij <- which(obj$mask, arr.ind = TRUE)
        obj$coordinates <- data.frame(row = ij[, 1], column = ij[, 2], multiplier = 1)
        if (obj$representation == "logmap") {
          obj$mean_cov <- riemannian_mean(cov_list, epsilon = epsilon, metric = metric)
        }
        feats <- .riemannian_features(cov_list, obj, epsilon)
      } else {
        tg <- map_2_tangent_space(cov_list, epsilon = epsilon, metric = metric)
        obj$tangent_ref <- tg$P_omega
        index <- .tangent_index(nrow(tg$P_omega))
        obj$coordinates <- data.frame(row = index$ij[, 1], column = index$ij[, 2],
                                      multiplier = index$scale)
        feats <- t(tg$S)
      }

    } else if (feature == "ATM") {
      # Note: ATM applies its own z-score normalization internally.
      # Setting params$preprocess may cause double normalization.
      atm_res <- atmTrain(x = session_x_proc, params = params)
      feats <- atm_res$features
      obj <- atm_res$object

    } else if (feature == "bandpower") {
      feats <- extract_bandpower(
        session_x_proc,
        fs = params$fs,
        frequency_bands = params$frequency_bands,
        order = params$order,
        relative = params$relative
      )
      obj <- list(
        fs = params$fs,
        frequency_bands = params$frequency_bands,
        order = params$order,
        relative = params$relative
      )

    } else if (feature == "Hjorth") {
      feats <- hjorth_parameters(session_x_proc, log_activity = params$log_activity)
      obj <- list(log_activity = params$log_activity)

    } else if (feature == "MVAR") {
      feats <- extract_mvar(session_x_proc, order = params$order,
                            include_Q = params$include_Q)
      obj <- list(order = params$order, include_Q = params$include_Q)

    } else if (feature == "MSVAR") {
      # Per-class generative MSVAR; feature = per-class whole-trial log-likelihood
      # (optionally with mean smoothed regime occupancy appended).
      msvar_model <- msvar_train(session_x_proc, session_y,
                                 M = params$M, p = params$p,
                                 control = params$control, seed = params$seed,
                                 normalization = params$normalization)
      feats <- .msvar_feature(msvar_model, session_x_proc,
                              include_occupancy = params$include_occupancy)
      obj <- list(msvar = msvar_model, include_occupancy = params$include_occupancy)

    } else {
      stop("Unsupported feature.")
    }

    obj <- .finalize_obj(obj, feature, feats, preproc_obj, params)
    obj$simam <- simam_spec
    obj$schema <- schema
    obj$epsilon <- epsilon
    if (!is.matrix(feats) || nrow(feats) != length(session_x) || any(!is.finite(feats))) {
      stop("Feature extraction must return one finite row per training trial.")
    }
    result[[i]] <- list(features = feats, object = obj)
  }

  if (n_sess == 1L && !input_is_session_list && isTRUE(simplify)) {
    result[[1]]
  } else {
    result
  }
}

#' Transform test trials using a trained feature object.
#'
#' @param x Trial list or single trial matrix.
#' @param object Train-time object returned by `featEx4Train`.
#' @param feature Inferred from the fitted object if omitted. If supplied,
#'   must match the training method. Legacy objects without metadata need
#'   an explicit method. For unprocessed log variance, `object = NULL` is valid.
#' @param epsilon If omitted, uses the training value. An explicit value must
#'   match the saved relative eigenvalue floor.
#' @param skip_validation When `TRUE`, bypasses test-time finiteness/contract
#'   checks for use inside hot CV loops. Do not set on untrusted data.
#' @return Feature matrix with one row per test trial.
#' @examples
#' set.seed(1)
#' x <- lapply(1:8, function(i) matrix(rnorm(128 * 4), 128, 4))
#' y <- factor(rep(c("L", "R"), each = 4))
#' fit <- featEx4Train(x, y, "logvar", list())
#' featEx4Test(x, fit$object, "logvar")
#' @export
featEx4Test <- function(x, object, feature = NULL, epsilon = NULL,
                        skip_validation = FALSE) {
  .assert_runtime_dependencies()
  if (!is.list(x)) x <- list(x)
  fitted <- if (is.list(object)) object$metadata$feature else NULL
  if (is.null(feature)) {
    if (!is.null(object) && is.null(fitted)) {
      stop("Specify `feature` for legacy objects without training metadata.")
    }
    feature <- if (is.null(fitted)) "logvar" else fitted
  }
  feature <- match.arg(feature, c("logvar", "logvar_pca", "CSP", "FBCSP", "FBCSSP",
                                  "TS", "ACM_TS", "Riemannian", "ATM", "FB_TS", "TWSB", "RW_FBCSP",
                                  "bandpower", "Hjorth", "MVAR", "MSVAR"))
  if (!is.null(fitted) && !identical(feature, fitted)) {
    stop(sprintf("Test feature '%s' does not match training method '%s'.", feature, fitted))
  }
  if (is.list(object) && is.null(object$schema) && !is.null(object$varsel)) {
    stop("Legacy manifold filters use different tangent coordinates. Refit the model.")
  }
  saved_eps <- if (is.list(object)) object$epsilon else NULL
  if (is.null(epsilon)) epsilon <- if (is.null(saved_eps)) 1e-6 else saved_eps
  .check_spd_epsilon(epsilon)
  if (!is.null(saved_eps) && epsilon != saved_eps) {
    stop("`epsilon` must match the training value.")
  }
  if (!isTRUE(skip_validation)) .validate_test_contract(x, object, feature)
  if (is.list(object)) .check_channels(x, object$schema)

  simam_spec <- if (is.list(object)) object$simam else NULL
  x_att <- .apply_simam(x, simam_spec)
  preproc_obj <- if (is.list(object) && !is.null(object$preprocess)) object$preprocess else list(method = "none")
  x_proc <- .apply_trial_preprocessor(x_att, preproc_obj)

  if (feature == "logvar") {
    feats <- log_var(x_proc)

  } else if (feature == "logvar_pca") {
    if (is.list(object) && !inherits(object, "prcomp")) {
      pca_mod <- object$pca_mod
      ncomps <- object$ncomps
    } else {
      pca_mod <- object
      ncomps <- attr(pca_mod, "ncomps")
    }
    feats <- lapply(x_proc, logvar_transform,
                    pca_model = pca_mod, apply_pca = TRUE, n_components = ncomps)
    feats <- lapply(feats, "[[", "logvar")
    feats <- do.call(rbind, feats)

  } else if (feature == "CSP") {
    W <- if (!is.null(object$filter)) object$filter else object$W
    proj <- lapply(x_proc, `%*%`, W)
    feats <- log_var(proj)

  } else if (feature == "FBCSP" || feature == "FBCSSP") {
    # Band-pass each trial per band, then apply the stored per-band filters
    # (identical to the train-time computation).
    feats <- .csp_bank_features(x_proc, object$filter, object$fs,
                                object$frequency_bands, object$order,
                                object$channels, object$mode)

  } else if (feature %in% c("FB_TS", "TWSB")) {
    feats <- .fb_transform(x_proc, object, epsilon)

  } else if (feature == "RW_FBCSP") {
    feats <- .rw_fbcsp_transform(x_proc, object, epsilon)

  } else if (feature %in% c("TS", "ACM_TS", "Riemannian")) {
    if (feature == "ACM_TS") {
      cov_ls <- compute_ACM(x_proc, object$order, object$delay, object$shrinkage)
    } else {
      cov_type <- if (is.null(object$cov_type)) "oas" else object$cov_type
      cov_ls <- lapply(x_proc, .resolve_cov_fun(cov_type))
    }
    cov_ls <- .filter_covariances(cov_ls, object$varsel, epsilon)
    if (feature == "Riemannian") {
      feats <- .riemannian_features(cov_ls, object, epsilon)
    } else {
      if (is.null(object$tangent_ref)) stop("The training tangent reference is missing.")
      tg <- map_2_tangent_space(cov_ls, epsilon = epsilon, P_omega = object$tangent_ref)
      feats <- t(tg$S)
    }

  } else if (feature == "ATM") {
    feats <- atmTest(x = x_proc, object = object)

  } else if (feature == "bandpower") {
    feats <- extract_bandpower(
      x_proc,
      fs = object$fs,
      frequency_bands = object$frequency_bands,
      order = object$order,
      relative = isTRUE(object$relative)
    )

  } else if (feature == "Hjorth") {
    feats <- hjorth_parameters(x_proc, log_activity = isTRUE(object$log_activity))

  } else if (feature == "MVAR") {
    feats <- extract_mvar(x_proc, order = object$order,
                          include_Q = isTRUE(object$include_Q))

  } else if (feature == "MSVAR") {
    feats <- .msvar_feature(object$msvar, x_proc,
                            include_occupancy = isTRUE(object$include_occupancy))
  }

  if (!is.matrix(feats) || nrow(feats) != length(x) || any(!is.finite(feats))) {
    stop("Feature extraction must return one finite row per test trial.")
  }
  if (is.list(object) && is.list(object$metadata) && !is.null(object$metadata$n_features)) {
    if (ncol(feats) != object$metadata$n_features) {
      stop("Test feature dimension does not match training metadata.")
    }
  }
  feats
}
