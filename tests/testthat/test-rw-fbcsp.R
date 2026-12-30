test_that("RW covariance is a trace-normalized uncentered cross-product", {
  X <- matrix(1:12, ncol = 2)
  expected <- crossprod(X) / sum(X^2)
  expect_equal(.rw_cov(X, 1e-6), expected)
  expect_equal(.rw_cov(X * 1e-7, 1e-6), expected)
  singular <- .rw_cov(cbind(X, X[, 1L]), 1e-6)
  expect_gt(min(eigen(singular, symmetric = TRUE)$values), 0)
  expect_error(.rw_cov(0 * X, 1e-6), "nonzero")
})

test_that("RW weights are softmax of negative leave-self-out mean AIRM distances", {
  # The diagonal pair has distance sqrt(2) * |z_i - z_j|. Congruence by
  # a common nonsingular matrix leaves every AIRM distance unchanged.
  z <- c(0, 0.1, 0.3, 2)
  L <- matrix(c(1, 0.4, -0.2, 1.2), 2)
  C <- lapply(z, function(x) L %*% diag(exp(c(x, -x))) %*% t(L))
  d <- sqrt(2) * abs(outer(z, z, "-"))
  w <- exp(-rowSums(d) / 3)
  expect_equal(.rw_weights(C, 1e-6), w / sum(w), tolerance = 1e-12)
  expect_equal(.rw_weights(C[1:2], 1e-6), c(0.5, 0.5))
  expect_equal(.rw_weights(C[1], 1e-6), 1)
  expect_equal(.rw_weights(rev(C), 1e-6), rev(w / sum(w)), tolerance = 1e-12)
})

test_that("RW mean agrees with the weighted geometric mean and a two-point geodesic", {
  C <- list(diag(c(1, 2)), diag(c(4, 3)), diag(c(3, 8)))
  w <- c(1, 2, 3)
  expected <- diag(exp(log(do.call(cbind, lapply(C, diag))) %*% w / sum(w))[, 1L])
  expect_equal(.rw_mean(C, w, 1e-6), expected, tolerance = 1e-9)
  expect_equal(.rw_mean(C[1], 1, 1e-6), C[[1L]])
  A <- diag(c(2, 3))
  B <- matrix(c(3, 1, 1, 4), 2)
  H <- diag(sqrt(diag(A)))
  e <- eigen(solve(H) %*% B %*% solve(H), symmetric = TRUE)
  expected <- H %*% e$vectors %*% diag(e$values^0.25) %*% t(e$vectors) %*% H
  expect_equal(.rw_mean(list(A, B), c(3, 1), 1e-6), expected, tolerance = 1e-8)
  expect_error(.rw_mean(C, c(0, 0, 0), 1e-6), "weights")
  expect_error(.rw_mean(C, c(1, -1, 1), 1e-6), "weights")
})

test_that("RW filters whiten the sum with an equal mean of the other class centers", {
  C <- list(diag(c(8, 4, 2)), diag(c(4, 1, 1)), diag(c(1, 9, 16)))
  W <- .rw_filters(C, 2L, "ovr", 1e-6)
  expect_identical(dim(W), c(3L, 6L))
  P <- W[, 1:2]
  B <- diag(c(2, 3, 4))
  expect_equal(crossprod(P, (C[[1L]] + B) %*% P), diag(2))
  expect_equal(crossprod(P, C[[1L]] %*% P), diag(c(8 / 10, 2 / 6)))
  C[[4L]] <- diag(c(2, 3, 8))
  pairs <- .rw_filters(C, 2L, "ovo", 1e-6)
  expect_identical(dim(pairs), c(3L, 12L))
  expect_equal(pairs[, 1:2], .rw_filters(C[1:2], 2L, "ovr", 1e-6))
  expect_identical(dim(.rw_filters(C, 3L, "ovr", 1e-6)), c(3L, 12L))
})

test_that("RW features normalize variances within each contrast independently", {
  X <- cbind(1:4, 2 * (1:4), 3 * (1:4), 4 * (1:4))
  Z <- .rw_project(list(X, X * 1e-8), diag(4), 2L)
  expect_equal(exp(Z[1, ]), c(1 / 5, 4 / 5, 9 / 25, 16 / 25))
  expect_equal(Z[2, ], Z[1, ])
  expect_error(.rw_project(list(0 * X), diag(4), 2L), "variance")
})

test_that("RW with only fs matches the explicit four-band binary configuration", {
  set.seed(805)
  x <- replicate(9, matrix(rnorm(500 * 3), 500, 3), simplify = FALSE)
  y <- c("L", "R", "L", "R", "L", "R", "L")
  bands <- list(c(8, 12), c(12, 16), c(16, 24), c(24, 30))
  explicit <- list(fs = 250, frequency_bands = bands, order = 3L, ncomps = 2L,
                   weighting = "uniform")
  fit <- feat_ex_train(x[1:7], y, "RW_FBCSP", list(fs = 250))
  ref <- feat_ex_train(x[1:7], y, "RW_FBCSP", explicit)
  obj <- fit$object
  expect_identical(obj$frequency_bands, bands)
  expect_identical(obj$order, 3L)
  expect_identical(obj$ncomps, 2L)
  expect_identical(obj$weighting, "uniform")
  expect_equal(obj$weights, matrix(ifelse(y == "L", 1 / 4, 1 / 3), 7, 4))
  expect_identical(obj$filter, ref$object$filter)
  expect_identical(dim(fit$features), c(7L, 8L))
  expect_identical(fit$features, ref$features)
  expect_identical(feat_ex_test(x[1:7], obj), fit$features)
  held <- feat_ex_test(x[8:9], obj)
  expect_identical(dim(held), c(2L, 8L))
  expect_identical(held, feat_ex_test(x[8:9], ref$object))

  weighted <- feat_ex_train(x[1:7], y, "RW_FBCSP", list(fs = 250, weighting = "distance"))
  expect_identical(weighted$object$weighting, "distance")
  expect_identical(weighted$object$frequency_bands, bands)
  expect_identical(weighted$object$order, 3L)
  expect_identical(weighted$object$ncomps, 2L)
  expect_true(any(weighted$object$effective_n < obj$effective_n))
  weighted_held <- feat_ex_test(x[8:9], weighted$object)
  expect_identical(dim(weighted_held), dim(held))
  expect_false(isTRUE(all.equal(weighted_held, held)))
})

test_that("RW reuses sixth-order filters with the current and 0.4.0 band layouts", {
  set.seed(806)
  x <- replicate(9, matrix(rnorm(500 * 4), 500, 4), simplify = FALSE)
  y <- rep(1:2, 4)
  check_fit <- function(params, bands, ncomps) {
    fit <- feat_ex_train(x[1:8], y, "RW_FBCSP", params)
    obj <- fit$object
    expect_identical(obj$frequency_bands, bands)
    expect_identical(obj$order, 6L)
    expect_identical(obj$ncomps, ncomps)
    expect_identical(obj$weighting, "uniform")
    expect_identical(dim(fit$features), c(8L, length(bands) * ncomps))
    expect_identical(feat_ex_test(x[1:8], obj), fit$features)
    # Compute the held-out projection without the package's filter-bank helpers.
    manual <- unlist(lapply(seq_along(bands), function(b) {
      f <- gsignal::butter(6L, bands[[b]] / 125, type = "pass", output = "Sos")
      z <- gsignal::filtfilt(f, x[[9]]) %*% obj$filter[[b]]
      v <- apply(z, 2, stats::var)
      log(v / sum(v))
    }))
    expect_equal(as.numeric(feat_ex_test(x[9], obj)), manual, tolerance = 1e-10)
  }
  check_fit(list(fs = 250, order = 6L),
            list(c(8, 12), c(12, 16), c(16, 24), c(24, 30)), 2L)
  old_bands <- list(c(8, 13), c(13, 30), c(30, 45))
  check_fit(list(fs = 250, order = 6L, ncomps = 4L, frequency_bands = old_bands,
                 weighting = "uniform"), old_bands, 4L)
})

test_that("RW defaults to equal weights within each class through the public API", {
  set.seed(804)
  x <- replicate(9, matrix(rnorm(256 * 3), 256, 3), simplify = FALSE)
  y <- c("L", "R", "L", "R", "L", "R", "L")
  p <- list(fs = 128, frequency_bands = list(c(8, 12), c(16, 24)), order = 3L, ncomps = 2L)
  fit <- function(...) feat_ex_train(x[1:7], y, "RW_FBCSP", c(p, list(...)))
  default <- fit()
  uniform <- fit(weighting = "uniform")
  expect_identical(default$object$weighting, "uniform")
  expect_equal(default$object$weights, matrix(ifelse(y == "L", 1 / 4, 1 / 3), 7, 2))
  expect_equal(default$object$effective_n, cbind(L = c(4, 4), R = c(3, 3)))
  expect_identical(default$object$filter, uniform$object$filter)
  expect_identical(default$features, uniform$features)
  held <- feat_ex_test(x[8:9], default$object)
  expect_identical(held, feat_ex_test(x[8:9], uniform$object))

  weighted <- fit(weighting = "distance")
  expect_identical(weighted$object$weighting, "distance")
  expect_false(isTRUE(all.equal(weighted$object$weights, default$object$weights)))
  expect_true(any(weighted$object$effective_n < default$object$effective_n))
  expect_false(isTRUE(all.equal(feat_ex_test(x[8:9], weighted$object), held)))
  expect_error(fit(weighting = "invalid"), "uniform|distance|weighting")
})

test_that("RW distance weighting agrees with independent four-band held-out projections", {
  set.seed(803)
  x <- replicate(11, matrix(rnorm(256 * 4), 256, 4), simplify = FALSE)
  y <- rep(c("L", "R"), 5)
  bands <- list(c(8, 12), c(12, 16), c(16, 24), c(24, 30))
  p <- list(fs = 128, frequency_bands = bands, order = 3L, ncomps = 2L,
            channels = c(4, 1, 3), weighting = "distance")
  fit <- .rw_fbcsp_fit(x[1:10], y, p, 1e-6)
  obj <- fit$object
  expect_identical(dim(fit$features), c(10L, 8L))
  expect_identical(.rw_fbcsp_transform(x[1:10], obj, 1e-6), fit$features)
  expect_identical(obj$weighting, "distance")
  expect_equal(colSums(obj$weights[y == "L", ]), rep(1, 4))
  expect_equal(obj$effective_n[, "R"], 1 / colSums(obj$weights[y == "R", ]^2))
  expect_true(all(obj$effective_n <= 5))
  expect_true(any(obj$effective_n < 4.999))
  manual <- unlist(lapply(seq_along(bands), function(b) {
    f <- gsignal::butter(3, bands[[b]] / 64, type = "pass")
    Z <- gsignal::filtfilt(f, x[[11]][, p$channels]) %*% obj$filter[[b]]
    v <- apply(Z, 2, stats::var)
    log(v / sum(v))
  }))
  held <- .rw_fbcsp_transform(x[11], obj, 1e-6)
  expect_equal(as.numeric(held), manual, tolerance = 1e-10)
  # Held-out batches, weights, and effective sample counts play no role
  # when applying the fitted spatial projections.
  obj$effective_n <- obj$weights <- NULL
  expect_identical(.rw_fbcsp_transform(x[c(2, 11)], obj, 1e-6)[2, , drop = FALSE], held)
  p$weighting <- "uniform"
  equal <- .rw_fbcsp_fit(x[1:10], y, p, 1e-6)
  expect_equal(equal$object$weights, matrix(1 / 5, 10, 4))
  expect_equal(unname(equal$object$effective_n), matrix(5, 4, 2))
  expect_false(isTRUE(all.equal(equal$features, fit$features)))
})

test_that("RW default bank supports unbalanced multiclass data and a singleton class", {
  set.seed(540)
  x <- replicate(6, matrix(rnorm(320 * 3), 320, 3), simplify = FALSE)
  y <- factor(c("a", "b", "b", "c", "c", "c"), levels = c("a", "b", "c", "unused"))
  fit <- .rw_fbcsp_fit(x, y, list(fs = 128), 1e-6)
  obj <- fit$object
  expect_identical(obj$weighting, "uniform")
  expect_identical(obj$multiclass, "ovr")
  expect_identical(obj$frequency_bands, list(c(8, 12), c(12, 16), c(16, 24), c(24, 30)))
  expect_identical(obj$order, 3L)
  expect_identical(obj$ncomps, 2L)
  expect_identical(dim(fit$features), c(6L, 24L))
  expect_equal(obj$effective_n[, "a"], rep(1, 4))
  expect_equal(obj$effective_n[, "b"], rep(2, 4))
  expect_equal(obj$effective_n[, "c"], rep(3, 4))
  expect_identical(.rw_fbcsp_transform(x, obj, 1e-6), fit$features)

  # The 0.4.0 configuration still caps four requested directions at three channels.
  old <- list(fs = 128, frequency_bands = list(c(8, 13), c(13, 30), c(30, 45)),
              order = 6L, ncomps = 4L)
  fit <- .rw_fbcsp_fit(x, y, old, 1e-6)
  obj <- fit$object
  expect_identical(obj$weighting, "uniform")
  expect_identical(obj$multiclass, "ovr")
  expect_identical(obj$frequency_bands, list(c(8, 13), c(13, 30), c(30, 45)))
  expect_identical(obj$order, 6L)
  expect_identical(obj$ncomps, 3L)
  expect_identical(dim(fit$features), c(6L, 27L))
  expect_equal(obj$effective_n[, "a"], rep(1, 3))
  expect_equal(obj$effective_n[, "b"], rep(2, 3))
  expect_equal(obj$effective_n[, "c"], rep(3, 3))
  expect_identical(.rw_fbcsp_transform(x, obj, 1e-6), fit$features)
})

test_that("RW multiclass fit matches an independent pyRiemann and SciPy calculation", {
  x <- lapply(1:12, function(i) {
    phase <- 2 * pi * outer((1:256) / 128, c(8.4, 9.1, 10.4, 11.6) + sin(i) * 0.1)
    mix <- diag(c(1, 1.1, 1.2, 0.9)) + matrix(cos(1:16 + i) / 5, 4)
    sin(phase) %*% mix
  })
  p <- list(fs = 128, ncomps = 2, order = 3, frequency_bands = list(c(8, 12)),
            weighting = "distance")
  fit <- .rw_fbcsp_fit(x, rep(1:3, c(3, 4, 5)), p, 1e-6)
  # scipy.signal.filtfilt(padlen=17), pyRiemann 0.10 distance_riemann and
  # mean_riemann(tol=1e-10), scipy.linalg.eigh(A, A+B), max/min columns.
  w <- c(0.301056959331, 0.409589277260, 0.289353763409, 0.205456247247,
         0.286001357603, 0.288892121023, 0.219650274128, 0.179738973959,
         0.213385678532, 0.215052771618, 0.211287436367, 0.180535139524)
  expected <- rbind(
    c(-0.51754915474, -0.90628944398, -0.78133050124, -0.61211389985, -1.34578682564, -0.30155761295),
    c(-1.09961675639, -0.40496325235, -0.75384186670, -0.63592649144, -0.31772075341, -1.30124022201),
    c(-0.40611343065, -1.09731690318, -1.09723358897, -0.40615517142, -1.08639954909, -0.41162786877)
  )
  expect_equal(fit$object$weights[, 1L], w, tolerance = 1e-8)
  expect_equal(fit$features[c(1, 4, 8), ], expected, tolerance = 1e-7)
})

test_that("RW validation rejects invalid labels, band settings, and contrasts", {
  x <- rep(list(matrix(1:128, 64, 2)), 2)
  fit <- function(...) .rw_fbcsp_fit(x, 1:2, list(fs = 128, ...), 1e-6)
  expect_error(.rw_fbcsp_fit(x, 1:2, list(), 1e-6), "fs")
  expect_error(.rw_fbcsp_fit(x, c(1, 1), list(fs = 128), 1e-6), "two classes")
  expect_error(fit(frequency_bands = list(c(4, 64))), "fs/2")
  expect_error(fit(ncomps = 1L), "ncomps")
  expect_error(fit(order = 1.5), "order")
  expect_error(fit(channels = 1L), "two channels")
  expect_error(fit(weighting = "invalid"), "distance")
  expect_error(fit(multiclass = "invalid"), "ovr")
  expect_error(.rw_fbcsp_transform(x, list(), 1e-6), "filter")
})

test_that("RW dispatcher preserves per-session fits and the training channel schema", {
  set.seed(523)
  x <- replicate(6, matrix(rnorm(240 * 3), 240, 3,
                           dimnames = list(NULL, c("C3", "Cz", "C4"))), simplify = FALSE)
  y <- factor(rep(1:2, each = 3))
  p <- list(fs = 128, frequency_bands = list(c(8, 13)), order = 3L, ncomps = 2L)
  sessions <- list(x, lapply(x, function(M) 1e-6 * M))
  fits <- featEx4Train(sessions, list(y, y), "RW_FBCSP", p)
  obj <- fits[[1]]$object
  expect_true(all(vapply(fits, function(f) identical(f$object$weighting, "uniform"), logical(1))))
  expect_identical(obj$metadata$feature, "RW_FBCSP")
  expect_equal(fits[[1]]$features, fits[[2]]$features, tolerance = 1e-8)
  expect_identical(featEx4Test(x[[3]], obj), fits[[1]]$features[3, , drop = FALSE])
  expect_error(featEx4Test(x[[3]][, 3:1], obj), "channel names")
})

test_that("RW excludes silent and duplicated directions before weighting", {
  t <- (1:512) / 128
  x <- lapply(c(.9, .2, .5, .5), function(a) {
    cbind(sqrt(a) * sin(2 * pi * 10 * t), sqrt(1 - a) * cos(2 * pi * 10 * t))
  })
  y <- c(1, 1, 2, 2)
  p <- list(fs = 128, frequency_bands = list(c(8, 12)), order = 3L, ncomps = 2L)
  ref <- featEx4Train(x, y, "RW_FBCSP", p)
  silent <- lapply(x, function(X) cbind(X, 0))
  fit <- featEx4Train(silent, y, "RW_FBCSP", p)
  expect_equal(fit$features, ref$features, tolerance = 1e-8)
  expect_equal(fit$object$filter[[1]][3, ], c(0, 0))
  expect_gt(stats::sd(fit$features[, 1]), 0.1)
  expect_identical(featEx4Test(silent, fit$object), fit$features)

  # Splitting a channel between two identical electrodes preserves power
  # and every distance. The shared null direction must have zero gain.
  set.seed(383)
  x <- replicate(8, matrix(rnorm(512), 256, 2), simplify = FALSE)
  y <- rep(1:2, 4)
  copies <- lapply(x, function(X) cbind(X[, 1], X[, 2] / sqrt(2), X[, 2] / sqrt(2)))
  p$weighting <- "distance"
  ref <- featEx4Train(x, y, "RW_FBCSP", p)
  fit <- featEx4Train(copies, y, "RW_FBCSP", p)
  expect_equal(fit$object$weights, ref$object$weights, tolerance = 1e-8)
  expect_equal(fit$features, ref$features, tolerance = 1e-8)
  expect_equal(fit$object$filter[[1]][2, ], fit$object$filter[[1]][3, ], tolerance = 1e-8)
  expect_identical(featEx4Test(copies, fit$object), fit$features)
})

test_that("RW normalizes all bands using the smallest available rank", {
  set.seed(771)
  t <- (1:512) / 128
  # The third channel contributes measurable energy only in the first band.
  x <- replicate(6, cbind(rnorm(512), rnorm(512), 1e-7 * sin(2 * pi * 10 * t)),
                 simplify = FALSE)
  y <- rep(1:2, 3)
  p <- list(fs = 128, frequency_bands = list(c(8, 12), c(24, 30)), order = 3L, ncomps = 3L)
  single <- p
  single$frequency_bands <- p$frequency_bands[1]
  expect_identical(featEx4Train(x, y, "RW_FBCSP", single)$object$ncomps, 3L)
  fit <- featEx4Train(x, y, "RW_FBCSP", p)
  expect_identical(fit$object$ncomps, 2L)
  expect_identical(dim(fit$features), c(6L, 4L))
  expect_identical(featEx4Test(x, fit$object), fit$features)
  p$ncomps <- 2L
  expect_identical(fit$features, featEx4Train(x, y, "RW_FBCSP", p)$features)
  p$frequency_bands <- rev(p$frequency_bands)
  p$ncomps <- 3L
  expect_identical(fit$features[, c(3, 4, 1, 2)], featEx4Train(x, y, "RW_FBCSP", p)$features)
})

test_that("RW rejects zero and rank-one data before projecting onto zero-power directions", {
  p <- list(fs = 128, frequency_bands = list(c(8, 12)), order = 3L)
  zero <- rep(list(matrix(0, 256, 3)), 2)
  expect_error(featEx4Train(zero, 1:2, "RW_FBCSP", p), "nonzero")
  z <- sin(2 * pi * 10 * (1:256) / 128)
  one <- list(unname(cbind(z, 2 * z, -z)), unname(cbind(2 * z, 4 * z, -2 * z)))
  expect_error(featEx4Train(one, 1:2, "RW_FBCSP", p), "two independent.*band 1")
})

test_that("RW odd truncation chooses the more extreme direction independently of class names", {
  # Both middle eigenvalues are equally far from 1/2. The sensor order
  # resolves this tie in favor of the second direction.
  A <- diag(c(.55, .25, .15, .05))
  B <- diag(c(.05, .15, .25, .55))
  W <- .rw_filters(list(A, B), 3L, "ovr", 1e-6)
  rev_W <- .rw_filters(list(B, A), 3L, "ovr", 1e-6)
  expect_equal(abs(W), abs(rev_W[, 3:1]))
  expect_equal(W[3, ], rep(0, 3))
  # Equal absolute coefficients can still describe different directions.
  expect_true(.rw_prefer_first(c(1, 1), c(1, -1)))
  expect_false(.rw_prefer_first(c(-1, 1), c(-1, -1)))
  A <- diag(c(.9, .55, .25, .1))
  B <- diag(4) - A
  W <- .rw_filters(list(A, B), 3L, "ovr", 1e-6)
  expect_equal(W[2, ], rep(0, 3))
  expect_equal(abs(W), abs(.rw_filters(list(B, A), 3L, "ovr", 1e-6)[, 3:1]))

  set.seed(327)
  x <- replicate(10, matrix(rnorm(320 * 4), 320, 4), simplify = FALSE)
  y <- rep(1:2, 5)
  p <- list(fs = 128, frequency_bands = list(c(8, 13)), order = 3L, ncomps = 3L)
  left <- featEx4Train(x, y, "RW_FBCSP", p)
  right <- featEx4Train(x, 3L - y, "RW_FBCSP", p)
  expect_equal(left$features, right$features[, 3:1], tolerance = 1e-8)
  expect_identical(featEx4Test(x, right$object), right$features)
})
