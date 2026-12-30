test_that("Hjorth ratios are dimensionless across EEG units", {
  t <- (0:255) / 256
  x <- cbind(a = sin(2*pi*8*t), b = 0.02*cos(2*pi*15*t))
  ref <- hjorth_parameters(list(x))
  expected <- apply(x, 2, function(z) {
    m <- sqrt(var(diff(z)) / var(z))
    c(var(z), m, sqrt(var(diff(z, differences = 2)) / var(diff(z))) / m)
  })
  expect_equal(as.vector(ref), as.vector(t(expected)), tolerance = 1e-10)
  for (a in c(1e-3, 1e-6)) {
    res <- hjorth_parameters(list(a*x))
    expect_equal(res[, 1:2]/a^2, ref[, 1:2], tolerance = 1e-10)
    expect_equal(res[, 3:6], ref[, 3:6], tolerance = 1e-10)
    logs <- hjorth_parameters(list(a*x), log_activity = TRUE)
    expect_equal(logs[, 1:2] - 2*log(a), log(ref[, 1:2]), tolerance = 1e-10)
  }
  expect_true(all(is.finite(hjorth_parameters(list(matrix(0, 2, 1)), TRUE))))
})

test_that("SimAM regularization tracks signal scale", {
  set.seed(932)
  x <- matrix(rnorm(128*3), 128, 3)
  for (method in c("vanilla", "robust", "corr")) {
    expect_equal(simAM(x * 1e-6, method) / 1e-6, simAM(x, method),
                 tolerance = 1e-10)
    expect_equal(simAM(x * 0, method), x * 0)
  }
  expect_equal(simAM(x, "corr", lambda = 0), simAM(x, "vanilla"))
  sparse <- matrix(c(1, rep(0, 29)), 10, 3)
  expect_true(all(is.finite(simAM(sparse, "robust"))))
})

test_that("VAR innovations follow squared units and retain rank-one designs", {
  set.seed(21)
  x <- matrix(rnorm(240*3), 240, 3) * 0.01
  y <- x[4:240, ]
  lagged <- cbind(x[3:239, ], x[2:238, ], x[1:237, ])
  ols <- stats::lm.fit(cbind(1, lagged), y)
  fit <- fit_var(x, 3L)
  expect_equal(unname(fit$theta$A), unname(t(ols$coefficients[-1, ])),
               tolerance = 1e-10)
  expect_equal(unname(fit$theta$Q), unname(crossprod(ols$residuals) / nrow(y)),
               tolerance = 1e-10)
  for (z in list(x, cbind(x[, 1], x[, 1], 0))) {
    ref <- extract_mvar(list(z), 1L)
    for (a in c(1e-3, 1e-6)) {
      scaled <- extract_mvar(list(z*a), 1L)
      expect_equal(scaled[, 1:9], ref[, 1:9], tolerance = 1e-9)
      expect_equal(scaled[, 10:12] - 2*log(a), ref[, 10:12], tolerance = 1e-9)
    }
  }
  one <- list(x[, 1, drop = FALSE], x[, 2, drop = FALSE])
  result <- extract_mvar(one, 1L, include_Q = FALSE)
  expect_identical(dim(result), c(2L, 1L))
  expect_equal(unname(result[1, 1]), as.numeric(fit_var(one[[1]], 1L)$theta$A))
  expect_error(extract_mvar(one, 1.5), "positive integer")
  expect_error(fit_var(x, 0), "positive integer")
})

test_that("MSVAR uses a shared training mask and consistent per-trial scaling", {
  set.seed(23)
  x <- lapply(1:8, function(i) cbind(A = rnorm(128), B = rnorm(128), dead = 0))
  y <- rep(1:2, 4)
  fit <- function(data) msvar_train(data, y, seed = 1L,
                                    control = list(maxit = 3L, nseg = 15L))
  m <- fit(x)
  score <- predict(m, x, type = "loglik")
  expect_true(all(is.finite(score)))
  expect_equal(unname(m$active_channels), 1:2)
  live <- lapply(x, function(z) z[, 1:2])
  expect_equal(score, predict(fit(live), live, type = "loglik"))
  scaled <- lapply(x, function(z) z * 1e-6)
  expect_equal(score, predict(fit(scaled), scaled, type = "loglik"), tolerance = 1e-8)
  # A channel ignored during training stays excluded even if it later recovers.
  trial <- x[[1]]
  trial[, 3] <- rnorm(nrow(trial))
  expect_equal(predict(m, trial, type = "loglik"), score[1, , drop = FALSE])
  expect_error(predict(m, trial[, c(2, 1, 3)]), "channel")
  expect_error(predict(m, trial * 0), "nonconstant")
  expect_error(fit(lapply(x, function(z) z*0)), "nonconstant")
  expect_error(predict(m, trial[1:2, ]), "samples")
})

test_that("MSVAR continues to fit with a single active channel", {
  set.seed(75)
  x <- lapply(1:6, function(i) cbind(signal = rnorm(128), dead = 1))
  model <- msvar_train(x, rep(1:2, 3), seed = 2L, p = 2L,
                       control = list(maxit = 2L, nseg = 12L))
  scores <- predict(model, x, type = "loglik")
  expect_identical(dim(scores), c(6L, 2L))
  expect_true(all(is.finite(scores)))
  expect_equal(predict(model, x[[2]], type = "loglik"), scores[2, , drop = FALSE])
  occ <- .msvar_score(model, x, want_occupancy = TRUE)$occ
  expect_equal(rowSums(occ[, 1:2]), rep(1, length(x)))
  expect_equal(rowSums(occ[, 3:4]), rep(1, length(x)))
})

test_that("MSVAR Gaussian scores use normalized initial densities and correct lag order", {
  # With identical, independent Gaussian regimes the exact likelihood is known.
  z <- matrix(c(-1, 0, 1, 2, 0, -1), ncol = 1L)
  theta <- list(mu = matrix(0, 1, 2), A = array(0, c(1, 1, 2, 2)),
                Q = array(1, c(1, 1, 2)), Pi = c(0.5, 0.5), Z = matrix(0.5, 2, 2))
  density <- stats::dnorm(z, log = TRUE)
  expect_equal(skfs_var(z, 2, 2, theta, "mvn")$LL, sum(density))
  expect_equal(skfs_var(z, 2, 2, theta, "conditional")$LL, sum(density[-(1:2)]))
  z[4, ] <- 100
  result <- skfs_var(z, 2, 2, theta, "conditional")
  expect_equal(result$LL, sum(stats::dnorm(z[-(1:2)], log = TRUE)))
  expect_equal(result$Ms[4, ], c(0.5, 0.5))
  expect_identical(Viterbi(theta$Pi, result$Lp, theta$Z, 3L),
                   c(NA_integer_, NA_integer_, rep(1L, 4)))
  expect_true(check_stable_var(matrix(c(0.9, -0.8), 1), 2L))
  expect_false(check_stable_var(matrix(c(0.8, 0.8), 1), 2L))
})
