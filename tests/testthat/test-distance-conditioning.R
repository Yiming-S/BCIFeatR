test_that("AIRM keeps small positive generalized eigenvalues in both directions", {
  A <- diag(c(1, 1e-12))
  B <- diag(c(1e-7, 1))
  expected <- sqrt(sum(log(c(1e7, 1e-12))^2))
  for (s in c(1, 1e-12, 1e12)) {
    expect_equal(riemannian_distance(A * s, B * s), expected, tolerance = 1e-12)
    expect_equal(riemannian_distance(B * s, A * s), expected, tolerance = 1e-12)
  }
  # The requested per-covariance floor still applies before whitening.
  clipped <- sqrt(sum(log(c(1e6, 1e-6))^2))
  expect_equal(riemannian_distance(A, B, eps = 1e-6), clipped, tolerance = 1e-12)
})

test_that("AIRM agrees with a noncommuting congruence and extreme relative scales", {
  Tmat <- matrix(c(1, .2, .1, 1), 2)
  A <- Tmat %*% diag(c(1, 1e-9)) %*% t(Tmat)
  B <- Tmat %*% diag(c(1e-8, 1)) %*% t(Tmat)
  expected <- sqrt(sum(log(c(1e8, 1e-9))^2))
  expect_equal(riemannian_distance(A, B), expected, tolerance = 1e-8)
  expect_equal(riemannian_distance(B, A), expected, tolerance = 1e-8)
  for (s in c(1e-200, 1e200)) {
    expect_equal(riemannian_distance(diag(2) * s, diag(2) / s),
                 sqrt(2) * abs(2 * log(s)), tolerance = 1e-12)
  }
})

test_that("well-conditioned AIRM still uses the same whitened spectrum", {
  A <- matrix(c(5, 2, 2, 7), 2)
  B <- diag(c(4, 9))
  W <- .spd_roots(B, 1e-12)$inv_sqrt
  C <- W %*% A %*% W
  ew <- eigen((C + t(C)) / 2, symmetric = TRUE, only.values = TRUE)$values
  expect_identical(riemannian_distance(A, B), sqrt(sum(log(ew)^2)))
})

test_that("RW distance weights are independent of trial order at high spectral ratios", {
  spectra <- rbind(c(1, 1e-12), c(1e-7, 1), c(.3, .7))
  covs <- lapply(1:3, function(i) diag(spectra[i, ]))
  # Simultaneous diagonalization reduces AIRM to Euclidean log-spectrum distances.
  scores <- -rowSums(as.matrix(stats::dist(log(spectra)))) / 2
  w <- exp(scores) / sum(exp(scores))
  expect_equal(.rw_weights(covs, 1e-12), unname(w), tolerance = 1e-12)
  expect_equal(.rw_weights(rev(covs), 1e-12), rev(unname(w)), tolerance = 1e-12)
})

test_that("MDM predicts the true nearest center for anisotropic diagonal covariances", {
  Z <- sqrt(3 / 2) * cbind(c(1, -1, 0, 0), c(0, 0, 1, -1))
  trial <- function(v) Z %*% diag(sqrt(v))
  fit <- mdm_train(list(trial(c(1e-7, 1)), trial(c(1, exp(-1)))), c("B", "D"),
                   cov_type = "cov", epsilon = 1e-12)
  pred <- mdm_predict(fit, trial(c(1, 1e-12)))
  expected <- c(sqrt(sum(log(c(1e7, 1e-12))^2)), abs(log(1e-12) + 1))
  expect_equal(as.numeric(attr(pred, "distances")), expected, tolerance = 1e-12)
  expect_identical(as.character(pred), "D")
})

test_that("RW and unweighted means retain the small end of a wide relative spectrum", {
  A <- diag(c(1, 1e-12))
  B <- diag(c(1e-7, 1))
  eps <- 1e-12
  for (fraction in c(0.01, 0.9, 0.99)) {
    w <- c(fraction, 1 - fraction)
    expected <- exp(w[1] * log(diag(A)) + w[2] * log(diag(B)))
    center <- .rw_mean(list(A, B), w, eps)
    expect_equal(diag(center) / expected, c(1, 1), tolerance = 1e-8)
    expect_equal(w[1] * log_map(center, A, eps) + w[2] * log_map(center, B, eps),
                 matrix(0, 2, 2), tolerance = 1e-8)
  }
  x <- c(rep(list(A), 9), list(B))
  actual <- riemannian_mean(x, epsilon = eps, tol = 1e-8, metric = "riemann")
  expect_equal(diag(actual) / (diag(A)^.9 * diag(B)^.1), c(1, 1), tolerance = 1e-8)
})

test_that("extreme whitened logs agree across distances, tangent mapping and MF", {
  A <- diag(c(1, 1e-12))
  B <- diag(c(1e-7, 1))
  expected <- log(diag(A) / diag(B))
  S <- log_map(B, A)
  expect_equal(S, diag(expected), tolerance = 1e-12)
  expect_equal(sqrt(sum(S^2)), riemannian_distance(A, B), tolerance = 1e-12)
  expect_equal(diag(exp_map(B, S)) / diag(A), c(1, 1), tolerance = 1e-12)
  v <- map_2_tangent_space(list(A), P_omega = B)$S
  expect_equal(as.numeric(v), c(expected[1], 0, expected[2]), tolerance = 1e-12)
  expect_equal(.mf_moment(list(A), B, 0, 1e-12)$S, S, tolerance = 1e-12)
  # Check the right singular vectors with a nondiagonal congruence.
  Q <- matrix(c(3, 4, -4, 3), 2) / 5
  R <- Q %*% diag(c(1e-9, 1)) %*% t(Q)
  L <- Q %*% diag(log(c(1e-9, 1))) %*% t(Q)
  expect_equal(log_map(diag(2), R), L, tolerance = 1e-7)
})
