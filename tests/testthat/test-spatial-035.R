test_that("CSP excludes flat electrodes before ranking class contrasts", {
  set.seed(731)
  y <- rep(1:2, 4)
  x <- lapply(y, function(cl) {
    cbind(rnorm(256, sd = if (cl == 1) 5 else 1), matrix(rnorm(512), 256))
  })
  bad <- lapply(x, function(m) cbind(m, 0))
  a <- multiclass_csp(bad, y, ncomps = 1L)
  b <- multiclass_csp(x, y, ncomps = 1L)
  expect_equal(a$filter[4, 1], 0, tolerance = 1e-10)
  expect_gt(a$var_ratio[1], 10)
  expect_equal(a$var_ratio, b$var_ratio, tolerance = 1e-10)
  expect_equal(extract_logvar_features(a$pattern),
               extract_logvar_features(b$pattern), tolerance = 1e-10)
  expect_error(multiclass_csp(lapply(x, function(m) m * 0), y), "nonzero variance")
})

test_that("CSP respects the rank after common-average referencing", {
  set.seed(218)
  y <- rep(1:3, 4)
  x <- lapply(y, function(cl) {
    m <- matrix(rnorm(256 * 4), 256)
    m[, cl] <- m[, cl] * 3
    m - rowMeans(m)
  })
  fit <- multiclass_csp(x, y, ncomps = 4L)
  expect_equal(dim(fit$filter), c(4L, 9L))
  expect_equal(dim(fit$var_ratio), c(3L, 3L))
  expect_lt(max(abs(colSums(fit$filter))), 1e-10)
  scaled <- multiclass_csp(lapply(x, function(m) m * 1e-6), y, ncomps = 4L)
  expect_equal(fit$var_ratio, scaled$var_ratio, tolerance = 1e-9)
})

test_that("direct CSP bank calls preserve rows and independent stage sizes", {
  set.seed(409)
  x <- lapply(1:8, function(i) matrix(rnorm(256 * 4), 256))
  y <- rep(1:2, 4)
  bands <- list(c(8, 13), c(15, 30))
  one <- FBCSP(x, y, 128, bands[1], ncomps = 1L)
  expect_equal(dim(one$feature), c(8L, 1L))
  expect_equal(one$feature[, 1], vapply(one$pattern, function(m) log(var(m[, 1])), 0))
  two <- FBCSSP(x, y, 128, bands, ncomps1 = 2L, ncomps2 = 1L)
  expect_equal(dim(two$feature), c(8L, 1L))
  for (counts in list(c(2L, 3L), c(3L, 2L))) {
    direct <- FBCSSP(x, y, 128, bands, ncomps1 = counts[1], ncomps2 = counts[2])
    fit <- feat_ex_train(x, y, "FBCSSP",
                         list(fs = 128, frequency_bands = bands, ncomps = counts))
    expect_equal(dim(direct$filter2), c(2L * counts[1], counts[2]))
    expect_equal(dim(direct$feature), c(8L, counts[2]))
    expect_equal(fit$features, direct$feature, tolerance = 1e-10)
    expect_equal(feat_ex_test(x, fit$object, "FBCSSP"), direct$feature,
                 tolerance = 1e-10)
  }
})

test_that("FBCSSP composes the correct blocks for unequal per-band ranks", {
  set.seed(405)
  y <- rep(1:2, 4)
  x <- lapply(y, function(i) matrix(rnorm(256 * 4), 256))
  a <- FBCSP(x, y, 128, list(c(8, 13)), ncomps = 1L)
  b <- FBCSP(x, y, 128, list(c(15, 30)), ncomps = 2L)
  stage1 <- list(filter = c(a$filter, b$filter), pattern = Map(cbind, a$pattern, b$pattern),
                 feature = cbind(a$feature, b$feature), var_ratio = c(a$var_ratio, b$var_ratio))
  fit <- FBCSSP(stage1, y, ncomps2 = 2L)
  expect_equal(fit$filter[[1]], a$filter[[1]] %*% fit$filter2[1, , drop = FALSE])
  expect_equal(fit$filter[[2]], b$filter[[1]] %*% fit$filter2[2:3, , drop = FALSE])
})

test_that("relative power handles single-channel, single-band and flat trials", {
  fs <- 128
  t <- (0:255) / fs
  x <- list(cbind(C3 = sin(2 * pi * 10 * t)), cbind(C3 = sin(2 * pi * 20 * t)))
  bands <- list(c(8, 13), c(15, 30))
  rel <- extract_bandpower(x, fs, bands, relative = TRUE)
  expect_equal(dim(rel), c(2L, 2L))
  expect_equal(rowSums(rel), c(1, 1))
  expect_gt(min(diag(rel)), 0.95)
  flat <- list(matrix(0, 256, 1), matrix(3, 256, 1))
  expect_equal(unname(extract_bandpower(flat, fs, bands, relative = TRUE)),
               matrix(0, 2, 2))
  expect_equal(dim(extract_bandpower(x, fs, bands[1])), c(2L, 1L))
  expect_equal(unname(extract_bandpower(x, fs, bands[1], relative = TRUE)),
               matrix(1, 2, 1))
  expect_error(build_bandpass_bank(fs, list(c(12, 64))), "fs/2")
})

test_that("MIBIF keeps distinct classes regardless of their numeric codes", {
  skip_if_not_installed("infotheo")
  d <- lapply(1:3, function(i) {
    cbind(A = rep(as.numeric(i == 1), 4),
          B = if (i == 3) c(1, 1, 1, 0) else rep(0, 4))
  })
  for (labels in list(1:3, 3:1, factor(c("L", "R", "T")))) {
    expect_equal(mibif(d, labels, k = .5)$selected_indices, 1L)
  }
  small <- lapply(1:2, function(i) cbind(a = rep(1, 3), b = rep(i, 3)))
  expect_equal(mibif(small, 1:2, k = .5)$selected_indices, 2L)
})

test_that("PCA and Fisher models replay raw feature rows with their training statistics", {
  set.seed(411)
  dat <- cbind(a = 10 + rnorm(12), b = rnorm(12, sd = 4), c = rep(3, 12))
  y <- rep(1:2, 6)
  p <- pca(list(dat), k = 0.5)
  expect_equal(predict(p$pca_result, dat)[, p$selected_indices, drop = FALSE],
               as.matrix(p$selected_features))
  for (ce in c(TRUE, FALSE)) for (sc in c(TRUE, FALSE)) {
    fr <- fisher(list(dat), y, center = ce, scale = sc)
    pc <- fr$pca_result
    expect_equal(predict(pc, dat), pc$x)
    if (ce) expect_equal(pc$center, colMeans(dat)) else expect_false(pc$center)
    if (sc) expect_equal(pc$scale["c"], c(c = 1)) else expect_false(pc$scale)
  }
})

test_that("log variance handles large baselines and integer input without cancellation", {
  d <- rep(c(1, 2, 3, 4), 20)
  z <- cbind(d + 1e10, d + 1e12)
  expect_equal(unname(log_var(z)), rep(log(var(d)), 2))
  z <- matrix(as.integer(50000 + d), ncol = 1)
  expect_equal(unname(log_var(z)), log(var(d)))
  expect_equal(unname(log_var(z * 0)), log(1e-16))
})
