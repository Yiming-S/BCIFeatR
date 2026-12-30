test_that("changing EEG units preserves covariance shape, TS and MDM decisions", {
  u <- rep(c(-1, 1, -1, 1), 50)
  v <- rep(c(-1, -1, 1, 1), 50)
  x <- list(cbind(20 * u, 5 * v), cbind(5 * u, 20 * v))
  y <- factor(c("L", "R"))
  volts <- lapply(x, function(m) m * 1e-6)
  for (estimator in list(oas_covariance, LW_covariance)) {
    C <- estimator(x[[1L]])
    expect_gt(C[1, 1], 10 * C[2, 2])
    expect_equal(estimator(volts[[1L]]) / 1e-12, C, tolerance = 1e-10)
    expect_equal(estimator(matrix(1, 10, 2)), matrix(0, 2, 2))
  }
  for (metric in c("euclid", "logeuclid", "riemann")) {
    a <- feat_ex_train(x, y, "TS", list(metric = metric))
    b <- feat_ex_train(volts, y, "TS", list(metric = metric))
    expect_equal(a$features, b$features, tolerance = 1e-9)
    expect_gt(abs(b$features[1L, 1L] - b$features[2L, 1L]), 1)
    for (estimator in c("oas", "lw", "cov")) {
      model <- mdm_train(x, y, cov_type = estimator, metric = metric)
      small <- mdm_train(volts, y, cov_type = estimator, metric = metric)
      expect_equal(predict(small, volts), y)
      scale <- if (metric == "euclid") 1e-12 else 1
      expect_equal(predict(small, volts, type = "distance") / scale,
                   predict(model, x, type = "distance"), tolerance = 1e-9)
    }
  }
})

test_that("MDM rejects inconsistent trial shapes and named channel order", {
  x <- list(cbind(C3 = 1:10, C4 = (1:10)^2), cbind(C3 = (1:10)^2, C4 = 1:10))
  m <- mdm_train(x, 1:2)
  expect_error(mdm_train(list(x[[1L]], matrix(1:30, 10, 3)), 1:2), "channel")
  expect_error(mdm_train(x, c(1, 1)), "two classes")
  expect_error(predict(m, x[[1L]][, 2:1]), "channel")
  expect_error(predict(m, unname(x[[1L]])), "channel")
  expect_error(predict(m, matrix(1:30, 10, 3)), "channel")
  expect_equal(predict(m, x[[1L]]), predict(m, x)[1L])
  expect_error(predict(mdm_train(x, 1:2, cov_type = "cov"), x[[1L]][1:2, ]), "samples")
})

test_that("matrix log and exp are inverses at a nonidentity reference", {
  A <- diag(c(4, 9))
  expect_equal(exp_map(A, log_map(A, 2 * A)), 2 * A, tolerance = 1e-12)
  B <- matrix(c(5, 2, 2, 7), 2, 2)
  for (s in c(1, 1e-12)) {
    L <- log_map(s * A, s * B)
    expect_equal(exp_map(s * A, L) / s, B, tolerance = 1e-10)
    expect_equal(riemannian_distance(s * A, s * B), sqrt(sum(L^2)), tolerance = 1e-10)
    expect_equal(riemannian_distance(s * A, s * B), riemannian_distance(B, A),
                 tolerance = 1e-10)
    expect_equal(riemannian_distance(s * A, s * A), 0, tolerance = 1e-10)
  }
  bad <- diag(c(1, -1))
  expect_error(log_map(A, bad), "positive semidefinite")
  expect_error(log_map(A, A, eps = 0), "floor")
})

test_that("the affine mean converges for rotated elongated covariances", {
  set.seed(8)
  covs <- lapply(1:8, function(i) {
    Q <- qr.Q(qr(matrix(rnorm(16), 4, 4)))
    Q %*% diag(c(1000, 3, 2, 1)) %*% t(Q)
  })
  P <- riemannian_mean(covs, metric = "riemann")
  tangent <- map_2_tangent_space(covs, P_omega = P)$S
  expect_lt(sqrt(sum(rowMeans(tangent)^2)), 1e-7)
  expect_warning(riemannian_mean(covs, metric = "riemann", max_iterations = 1L),
                 "max_iterations")
})

test_that("tangent coordinates and filters share the scaled row-major order", {
  A <- diag(c(2, 3, 4))
  L <- matrix(c(.1, .2, .3, .2, .4, .5, .3, .5, .6), 3L)
  B <- exp_map(A, L)
  s <- map_2_tangent_space(list(B), P_omega = A)$S[, 1L]
  expected <- (1:6) / 10 * c(1, sqrt(2), sqrt(2), 1, sqrt(2), 1)
  expect_equal(s, expected, tolerance = 1e-10)
  expect_equal(geodesic_filtering(B, A, rep(1, 6)), B, tolerance = 1e-10)
  expect_equal(geodesic_filtering(B, A, rep(0, 6)), A, tolerance = 1e-10)
  mask <- c(0, 0, 1, 0, 0, 0)
  out <- geodesic_filtering(B, A, mask)
  expect_equal(map_2_tangent_space(list(out), P_omega = A)$S[, 1L],
               expected * mask, tolerance = 1e-10)
  W <- cbind(c(1, 1, 0, 0, 0, 0), c(1, 0, 1, 0, 0, 0))
  projected <- geodesic_filtering(B, A, W)
  expect_equal(map_2_tangent_space(list(projected), P_omega = A)$S[, 1L],
               as.vector(W %*% solve(crossprod(W), crossprod(W, s))), tolerance = 1e-10)
  expect_equal(geodesic_filtering(projected, A, W), projected, tolerance = 1e-10)
})

test_that("FGDA uses the selected mean and projects consistently at EEG scale", {
  covs <- lapply(1:8, function(i) diag(c(i, 9 - i, 1 + i / 8)) * 1e-12)
  y <- rep(1:2, each = 4)
  fit <- fgda_filters(covs, y, metric = "logeuclid")
  expect_equal(fit$P_omega$sqrt %*% fit$P_omega$sqrt / 1e-12,
               riemannian_mean(covs, metric = "logeuclid") / 1e-12, tolerance = 1e-9)
  x <- geodesic_filtering(covs[[1L]], fit$P_omega, fit$W_tilde)
  expect_true(all(eigen(x, symmetric = TRUE)$values > 0))
  expect_equal(geodesic_filtering(x, fit$P_omega, fit$W_tilde) / 1e-12,
               x / 1e-12, tolerance = 1e-9)
  expect_error(fgda_filters(covs, y[-1L]), "label")
})

test_that("BH tests each original coordinate once and marks the all-pass fallback", {
  null <- cbind(diag(21), -diag(21))
  none <- variable_selection(null)
  expect_length(none$indices, 0L)
  expect_equal(none$adjusted_p, rep(1, 21))
  S <- rbind(null, seq(3, 4, length.out = ncol(null)))
  sel <- variable_selection(S)
  expect_identical(sel$indices, 22L)
  expect_equal(sel$S, S[22L, , drop = FALSE])
  expect_equal(sel$adjusted_p,
               p.adjust(apply(S, 1L, function(x) t.test(x)$p.value), method = "BH"))
  expect_error(variable_selection(S, fdr_level = -1), "fdr_level")
  fallback <- riem_var_select(rep(list(diag(3)), 4), fdr_level = 0)
  expect_true(fallback$fallback)
  expect_length(fallback$indices, 0L)
  expect_equal(fallback$W_tilde, rep(1, 6))
})

test_that("filtered features stay finite on low-amplitude trials", {
  set.seed(1)
  z <- lapply(1:20, function(i) matrix(rnorm(800, sd = 20e-6), 200, 4))
  for (method in c("Riemannian", "ACM_TS")) {
    fit <- feat_ex_train(z, rep(1:2, 10), method, list(use_filter = TRUE))
    expect_true(all(is.finite(fit$features)))
    expect_equal(feat_ex_test(z, fit$object, method), fit$features, tolerance = 1e-10)
  }
})

test_that("one-channel geometry and delayed covariance preserve dimensions", {
  covs <- list(matrix(1, 1L), matrix(4, 1L))
  for (metric in c("euclid", "logeuclid", "riemann")) {
    tg <- map_2_tangent_space(covs, metric = metric)
    expect_equal(dim(tg$S), c(1L, 2L))
    expect_equal(dim(tg$P_omega), c(1L, 1L))
    expect_equal(tg$P_omega[1L, 1L], if (metric == "euclid") 2.5 else 2)
  }
  x <- matrix(1:8, 8, 1)
  expect_equal(compute_ACM(x, 2L, 2L), cov(cbind(1:6, 3:8)))
  expect_error(compute_ACM(x, 1.5), "integer")
  expect_error(compute_ACM(x, delay = 1.5), "integer")
  expect_error(compute_ACM(x[1L, , drop = FALSE], order = 1), "rows")
  expect_error(map_2_tangent_space(list(diag(2), diag(3))), "dimensions")
})

test_that("Fisher LDA solves inverse scatter and scores original observations", {
  y <- rep(1:2, each = 3)
  x <- rbind(c(-4, -3, -2, 2, 3, 4), c(-2, 2, 4, 5, 3, 8))
  fit <- fisher_lda(x, y)
  m1 <- rowMeans(x[, y == 1])
  m2 <- rowMeans(x[, y == 2])
  scatter <- tcrossprod(x[, y == 1] - m1) + tcrossprod(x[, y == 2] - m2)
  expected <- solve(scatter, m1 - m2)
  expect_equal(fit$direction, as.vector(expected / sqrt(sum(expected^2))))
  expect_equal(fit$score, as.numeric(scale(as.vector(crossprod(x, expected)))))
  one <- fisher_lda(x[1L, , drop = FALSE], y)
  expect_gt(min(one$score[y == 1]), max(one$score[y == 2]))
  singular <- fisher_lda(matrix(c(-1, -1, 1, 1), 1L), rep(1:2, each = 2))
  expect_true(all(is.finite(singular$score)))
  expect_error(fisher_lda(matrix(1, 2, 6), y), "distinct")
})
