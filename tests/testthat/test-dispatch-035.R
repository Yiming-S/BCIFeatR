trials035 <- function() {
  set.seed(731)
  lapply(1:8, function(i) {
    z <- matrix(rnorm(256 * 4), 256, 4, dimnames = list(NULL, c("C3", "C4", "Cz", "Fz")))
    z[, 1] <- z[, 1] * (i + 1)
    z
  })
}

test_that("fitted methods, channel order and numerical settings are binding", {
  x <- trials035()
  y <- rep(1:2, 4)
  fit <- feat_ex_train(x, y, "CSP", list(ncomps = 4L))
  obj <- fit$object
  expect_identical(obj$metadata$version, as.character(utils::packageVersion("BCIFeatR")))
  expect_equal(feat_ex_test(x, obj), fit$features)
  expect_false(isTRUE(all.equal(fit$features, log_var(x))))
  expect_error(feat_ex_test(x, obj, "logvar"), "training method")
  expect_error(feat_ex_test(x, obj, "logvar", skip_validation = TRUE), "training method")
  expect_equal(feat_ex_test(x, NULL), log_var(x))
  permuted <- x
  permuted[[3]] <- x[[3]][, c(2, 1, 3, 4)]
  expect_error(feat_ex_train(permuted, y, "CSP"), "channel names")
  expect_error(feat_ex_test(permuted, obj), "channel names")
  expect_error(feat_ex_test(unname(x[[1]]), obj), "channel names")
  expect_error(feat_ex_test(x[[1]][, 1:3], obj), "4 channels")
  colnames(permuted[[1]])[2] <- "C3"
  expect_error(feat_ex_train(permuted, y, "CSP"), "unique")
  obj$metadata <- NULL
  expect_error(feat_ex_test(x, obj), "legacy")
  expect_equal(feat_ex_test(x, obj, "CSP"), fit$features)
  fit <- feat_ex_train(x, y, "TS", epsilon = 0.1)
  expect_equal(feat_ex_test(x, fit$object), fit$features)
  expect_error(feat_ex_test(x, fit$object, epsilon = 1e-6), "epsilon")
})

test_that("cached covariance matrices belong to the same raw trials and fold", {
  x <- trials035()
  y <- rep(1:2, 4)
  covs <- lapply(x, oas_covariance)
  for (method in c("TS", "Riemannian")) {
    fit <- function(cache, ...) feat_ex_train(x, y, method, list(cov_list = cache, ...))
    cached <- fit(covs)
    expect_equal(cached$features, feat_ex_train(x, y, method)$features)
    expect_equal(cached$features, feat_ex_test(x, cached$object))
    expect_null(cached$object$metadata$params$cov_list)
    expect_error(fit(covs[-1]), "cov_list")
    expect_error(fit(c(covs, covs[1])), "cov_list")
    expect_error(fit(rev(covs)), "order")
    expect_error(fit(covs, cov_type = "lw"), "estimator")
    expect_error(fit(covs, preprocess = "scale"), "preprocessing")
    expect_error(fit(covs, simam = TRUE), "SimAM")
    expect_error(fit(c(list(diag(3)), covs[-1])), "symmetric")
    broken <- covs
    broken[[1]][1, 2] <- Inf
    expect_error(fit(broken), "finite")
    expect_error(feat_ex_train(list(x, x), list(y, y), method, list(cov_list = covs)),
                 "single raw trial list")
    expect_error(feat_ex_train(x, y, method, list(cov_list = covs[-1]),
                               skip_validation = TRUE), "cov_list")
  }
})

test_that("Riemannian features apply the fitted reference and support raw covariance replay", {
  x <- trials035()
  y <- rep(1:2, 4)
  fit <- feat_ex_train(x, y, "Riemannian", list(metric = "logeuclid"))
  mask <- upper.tri(diag(4), diag = TRUE)
  first <- oas_covariance(x[[1]])
  ref <- riemannian_mean(lapply(x, oas_covariance), metric = "logeuclid", epsilon = 1e-6)
  expect_equal(fit$features[1, ], log_map(ref, first, eps = 1e-6)[mask])
  expect_equal(unname(unlist(fit$object$coordinates[3, ])), c(2, 2, 1))
  ts_fit <- feat_ex_train(x, y, "TS")
  expect_equal(unname(unlist(ts_fit$object$coordinates[3, ])), c(1, 3, sqrt(2)))
  other <- feat_ex_train(x, y, "Riemannian", list(metric = "euclid"))
  expect_gt(max(abs(fit$features - other$features)), 1e-4)
  expect_equal(feat_ex_test(x[[1]], fit$object)[1, ], fit$features[1, ])
  raw <- feat_ex_train(x, y, "Riemannian", list(representation = "covariance"))
  expect_equal(raw$features[1, ], first[mask])
  raw$object$representation <- NULL
  expect_equal(feat_ex_test(x, raw$object), raw$features)
  for (method in c("Riemannian", "ACM_TS")) {
    for (filter in list(FALSE, TRUE, "fgda")) {
      params <- list(use_filter = filter)
      f <- feat_ex_train(x, y, method, params)
      z <- lapply(x, function(m) m * 1e-6)
      g <- feat_ex_train(z, y, method, params)
      expect_true(all(is.finite(g$features)))
      expect_equal(g$features, f$features, tolerance = 1e-7)
      expect_equal(feat_ex_test(z[1:3], g$object), g$features[1:3, , drop = FALSE],
                   tolerance = 1e-8)
      if (isTRUE(filter)) {
        g$object$schema <- NULL
        expect_error(feat_ex_test(z, g$object), "Refit")
      }
    }
  }
})

test_that("one feature retains one row per trial and separate stage counts work", {
  x <- trials035()
  y <- rep(1:2, 4)
  bands <- list(c(8, 13), c(15, 30))
  for (method in c("FBCSP", "FBCSSP")) {
    p <- list(fs = 128, frequency_bands = bands[1], ncomps = 1L)
    fit <- feat_ex_train(x, y, method, p)
    expect_identical(dim(fit$features), c(8L, 1L))
    expect_identical(dim(feat_ex_test(x[1:2], fit$object)), c(2L, 1L))
    expect_equal(feat_ex_test(x, fit$object), fit$features)
    expect_error(feat_ex_train(x, y, method, c(p, list(channels = c(1L, 1L)))), "unique")
    expect_error(feat_ex_train(x, y, method, c(p, list(channels = 5L))), "channel")
  }
  p <- list(fs = 128, frequency_bands = bands, ncomps = c(2L, 3L))
  fit <- feat_ex_train(x, y, "FBCSSP", p)
  expect_identical(dim(fit$features), c(8L, 3L))
  expect_equal(fit$features, FBCSSP(x, y, 128, bands, ncomps1 = 2L, ncomps2 = 3L)$feature,
               tolerance = 1e-9, ignore_attr = TRUE)
  expect_error(feat_ex_train(x, y, "FBCSP", p), "ncomps")
  expect_error(FBCSP(x, y, 128, bands, channels = c(1, 1)), "unique")
  expect_error(FBCSP(x, y, 128, bands, channels = 0), "positive")
  p$ncomps <- list(2, 3)
  expect_error(feat_ex_train(x, y, "FBCSSP", p), "wrapper")
  one <- lapply(x, function(m) m[, 1L, drop = FALSE])
  for (method in c("Riemannian", "TS", "ATM")) {
    fit <- feat_ex_train(one, y, method)
    expect_identical(dim(fit$features), c(8L, 1L))
    expect_identical(dim(feat_ex_test(one[1:2], fit$object)), c(2L, 1L))
  }
  pair <- lapply(x, function(m) m[, 1:2])
  fit <- feat_ex_train(pair, NULL, "ATM", list(includeDiag = FALSE))
  expect_identical(dim(fit$features), c(8L, 1L))
  expect_equal(feat_ex_test(pair, fit$object), fit$features)
})

test_that("positive band powers below 1e-16 retain their differences", {
  x <- trials035()
  bands <- list(c(8, 12))
  tiny <- lapply(x, function(m) m * 1e-10)
  expect_equal(extract_bandpower(tiny, 128, bands) - 2 * log(1e-10),
               extract_bandpower(x, 128, bands), tolerance = 1e-8)
  expect_equal(extract_logvar_features(tiny) - 2 * log(1e-10),
               extract_logvar_features(x), tolerance = 1e-10)
})
