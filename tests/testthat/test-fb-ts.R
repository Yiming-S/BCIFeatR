fb_fixture <- function(p = 3L, n = 12L) {
  set.seed(1701)
  y <- factor(rep(c("left", "right"), length.out = n))
  x <- lapply(seq_len(n), function(k) {
    X <- matrix(rnorm(161L * p), 161L, p, dimnames = list(NULL, paste0("C", seq_len(p))))
    X[, 1L] <- X[, 1L] + (k %% 2) * sin(2 * pi * 10 * (0:160) / 128)
    X
  })
  list(x = x, y = y, params = list(fs = 128, frequency_bands = list(c(8, 14), c(16, 24)),
       time_windows = list(c(0, .5), c(.5, 1))))
}

test_that("FB_TS uses the uncentered second moment, outer roots and Frobenius scaling", {
  d <- fb_fixture(2L)
  fit <- feat_ex_train(d$x, d$y, "FB_TS", d$params)
  expect_identical(dim(fit$features), c(12L, 12L))
  coords <- fit$object$coordinates
  expect_identical(coords$block, rep(1:4, each = 3L))
  expect_equal(coords$scale, rep(c(1, sqrt(2), 1), 4L))
  expect_identical(colnames(fit$features), coords$name)
  expect_identical(coords$low_hz, rep(c(8, 16), each = 6L))
  expect_identical(coords$start, rep(c(0, .5, 0, .5), each = 3L))
  expect_length(fit$object$references, 4)
  # Rebuild band 2/window 2 directly, without calling the package log map.
  F <- gsignal::butter(3, c(16, 24) / 64, type = "pass")
  C <- lapply(d$x, function(m) crossprod(gsignal::filtfilt(F, m[81:161, ])) / 81)
  power <- function(A, f) {
    e <- eigen(A, symmetric = TRUE)
    e$vectors %*% diag(f(e$values)) %*% t(e$vectors)
  }
  P <- fit$object$references[[4]]
  root <- power(P, sqrt)
  W <- solve(root)
  tangent <- lapply(C, function(A) root %*% power(W %*% A %*% W, log) %*% root)
  expect_lt(max(abs(Reduce(`+`, tangent) / length(C))), 1e-7)
  expected <- t(vapply(tangent, function(S) c(S[1, 1], sqrt(2) * S[1, 2], S[2, 2]), numeric(3)))
  expect_equal(unname(fit$features[, 10:12]), expected, tolerance = 1e-9)
  expect_equal(rowSums(expected^2), vapply(tangent, function(S) sum(S^2), numeric(1)))
  expect_equal(feat_ex_test(d$x, fit$object), fit$features)
})

test_that("one trial-first window matches the existing TS interface", {
  d <- fb_fixture()
  a <- modifyList(d$params, list(cov_type = "oas",
                  filter_scope = "trial", metric = "euclid", tangent = "whitened"))
  a$time_windows <- list(c(.5, 1))
  a$frequency_bands <- a$frequency_bands[1]
  f <- feat_ex_train(d$x, d$y, "FB_TS", a)
  short <- lapply(d$x, function(X) freqBank(X, 128, bands = a$frequency_bands)[[1]][81:161, ])
  old <- feat_ex_train(short, d$y, "TS")
  expect_equal(unname(f$features), unname(old$features), tolerance = 1e-12)
  expect_equal(f$object$references[[1]], old$object$tangent_ref)
  a$filter_scope <- "window"
  g <- feat_ex_train(d$x, d$y, "FB_TS", a)
  expect_gt(max(abs(f$features - g$features)), 1e-5)
  a$time_windows <- list(c(.625, 161 / 128))
  a$window_unit <- "seconds"
  expect_equal(feat_ex_train(d$x, d$y, "FB_TS", a)$features, g$features)
})

test_that("TWSB refits the complete transform per fold and retains original column order", {
  d <- fb_fixture()
  prm <- c(d$params, list(folds = rep(1:3, 4), preprocess = "scale",
                         spatial = "csp", ncomps = 2L, keep_blocks = 2L,
                         cov_type = "moment", filter_scope = "trial"))
  f <- feat_ex_train(d$x, d$y, "TWSB", prm)
  s <- f$object$selection
  expect_equal(dim(s$fold_scores), c(4, 3))
  expect_equal(s$scores, rowMeans(s$fold_scores))
  expect_equal(sort(s$selected_blocks), unique(f$object$coordinates$block))
  for (k in 1:3) {
    val <- prm$folds == k
    g <- feat_ex_train(d$x[!val], d$y[!val], "FB_TS", prm)
    z <- feat_ex_test(d$x[val], g$object)
    for (id in 1:4) {
      cols <- g$object$coordinates$block == id
      expected <- .twsb_score(g$features[, cols], d$y[!val], z[, cols], d$y[val], prm)
      expect_equal(s$fold_scores[id, k], expected)
    }
  }
  all <- feat_ex_train(d$x, d$y, "FB_TS", prm)
  take <- all$object$coordinates$block %in% s$selected_blocks
  expect_equal(f$features, all$features[, take])
  expect_length(f$object$filters, 2L)
  expect_length(f$object$references, 2L)
  expect_identical(f$features, feat_ex_test(d$x, f$object))
  expect_equal(feat_ex_test(d$x[[3]], f$object), f$features[3, , drop = FALSE])
  expect_equal(feat_ex_test(rev(d$x), f$object), f$features[12:1, ])
})

test_that("a test trial cannot alter another trial, a training reference or block rank", {
  d <- fb_fixture()
  for (mode in c("TWSB", "FB_TS")) {
    prm <- c(d$params, list(simam = TRUE, order = 5L, keep_blocks = 1L))
    f <- feat_ex_train(d$x, d$y, mode, prm)
    state <- serialize(f$object, NULL)
    a <- feat_ex_test(d$x[[2]], f$object)
    b <- feat_ex_test(list(1000 * d$x[[1]], d$x[[2]]), f$object)
    expect_equal(a, b[2, , drop = FALSE])
    expect_identical(state, serialize(f$object, NULL))
    expect_error(feat_ex_test(d$x[[1]][, 3:1], f$object), "channel")
    f$object$references[[1L]] <- NULL
    expect_error(feat_ex_test(d$x[[1]], f$object), "reference")
  }
})

test_that("one channel, multiclass, overlapping windows and sessions keep matrix shape", {
  d <- fb_fixture(1L)
  d$params$time_windows <- list(c(0, .75), c(.5, 1))
  y <- rep(1:3, 4)
  f <- feat_ex_train(list(d$x, rev(d$x)), list(y, rev(y)), "TWSB", d$params)
  expect_length(f, 2L)
  expect_identical(dim(f[[1]]$features), c(12L, 2L))
  expect_identical(dim(feat_ex_test(d$x[[1]], f[[2]]$object)), c(1L, 2L))
  expect_equal(feat_ex_test(rev(d$x), f[[2]]$object), f[[2]]$features)
  d <- fb_fixture()
  z <- feat_ex_train(d$x, y, "FB_TS", c(d$params, list(spatial = "csp")))
  expect_equal(feat_ex_test(d$x, z$object), z$features)
  expect_true(all(vapply(z$object$filters, ncol, integer(1)) <= 3L))
})

test_that("time windows and sampling rates are validated at fit and test", {
  d <- fb_fixture()
  train <- function(...) feat_ex_train(d$x, d$y, "FB_TS", list(...))
  expect_error(train(), "sampling rate")
  expect_error(train(fs = 64, frequency_bands = list(c(4, 32))), "fs/2")
  expect_error(train(fs = 128, order = 2.1), "order")
  expect_error(train(fs = 128, window_unit = "seconds"), "time_windows")
  for (bad in list(list(), c(0, 1), list(c(1, 0)), list(c(0, Inf)), list(c(.8, 1.1)))) {
    expect_error(train(fs = 128, time_windows = bad), "time_windows")
  }
  expect_error(train(fs = 128, time_windows = list(c(0, .01))), "two samples")
  expect_error(train(fs = 128, cov_type = "missing"), "arg")
  f <- train(fs = 128, window_unit = "seconds", time_windows = list(c(0, 1)))
  expect_error(feat_ex_test(d$x[[1]][1:127, ], f$object), "inside")
  expect_error(feat_ex_train(d$x, rep(1, 12), "TWSB", d$params), "two classes")
})
