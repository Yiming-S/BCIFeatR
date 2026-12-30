test_that("MSVAR stabilization contracts companion roots for each lag", {
  A <- matrix(c(.5, 0, 2, .5), 2, 2)
  expect_identical(.msvar_stabilize(A, 1L), A)
  expect_true(check_stable_var(t(A), 1L))
  pooled <- (A + t(A)) / 2
  expect_false(check_stable_var(pooled, 1L))
  safe <- .msvar_stabilize(pooled, 1L)
  expect_equal(max(Mod(eigen(safe)$values)), .99, tolerance = 1e-12)
  # Even an unstable previous estimate with the best unconstrained objective
  # cannot be accepted as the regularized coefficient block.
  updated <- regularize_A(pooled, abs(eigen(pooled)$values), diag(2),
                          pooled, pooled, diag(2))
  expect_true(check_stable_var(updated, 1L))

  # Defective eigenvectors cannot be inverted. Radial contraction still works.
  jordan <- matrix(c(1.5, 0, 2, 1.5), 2)
  updated <- regularize_A(jordan, c(1.5, 1.5), diag(2), jordan, .5 * diag(2), diag(2))
  expect_equal(updated, .99 / 1.5 * jordan)
  expect_true(check_stable_var(updated, 1L))

  # The two lag blocks shrink by distinct powers of the contraction factor.
  lag2 <- cbind(.8 * diag(2), .8 * diag(2))
  stable <- .msvar_stabilize(lag2, 2L, limit = .9)
  radius <- max(Mod(polyroot(c(-.8, -.8, 1))))
  expect_equal(stable, cbind((.9 / radius) * lag2[, 1:2],
                             (.9 / radius)^2 * lag2[, 3:4]))
  expect_true(check_stable_var(stable, 2L))
  expect_error(.msvar_stabilize(lag2, 1L), "coefficient matrix")
  expect_error(.msvar_stabilize(A, 1L, limit = 1), "limit")
})

test_that("MSVAR M-step matches weighted regressions with and without fixed parameters", {
  set.seed(153)
  for (n in 1:2) {
    p <- 2L
    N <- 120L
    # Nonzero means distinguish free- and fixed-intercept fits. Use two
    # overlapping regimes with different weights on the same trial.
    Y <- matrix(rnorm(N * n, mean = .4), N, n)
    X <- matrix(rnorm(N * n * p, mean = .25), N, n * p)
    w <- seq(.15, .85, length.out = N)
    W <- cbind(w, 1 - w)
    xx <- array(0, c(n * p, n * p, 2L))
    yx <- array(0, c(n, n * p, 2L))
    yy <- array(0, c(n, n, 2L))
    mx <- matrix(0, n * p, 2L)
    my <- matrix(0, n, 2L)
    for (j in 1:2) {
      wt <- W[, j]
      mx[, j] <- colSums(X * wt) / sum(wt)
      my[, j] <- colSums(Y * wt) / sum(wt)
      xc <- sweep(X, 2, mx[, j]) * sqrt(wt)
      yc <- sweep(Y, 2, my[, j]) * sqrt(wt)
      xx[, , j] <- crossprod(xc)
      yx[, , j] <- crossprod(yc, xc)
      yy[, , j] <- crossprod(yc)
    }
    A <- array(rnorm(n * n * p * 2, sd = .05), c(n, n, p, 2L))
    mu <- matrix(rep(c(-.1, .2), each = n), n, 2L)
    for (fixed in list(NULL, list(A = A), list(mu = mu), list(A = A, mu = mu))) {
      model <- M_var(Ms = rbind(matrix(0, p, 2), W), sum_MCP = yx, sum_MP = yy,
                     sum_MPb = xx, sum_Ms2 = matrix(1, 2, 2), xbar = mx, ybar = my,
                     fixed = fixed, init = "conditional", verbose = FALSE)
      expect_identical(dim(model$A), c(n, n, p, 2L))
      for (j in 1:2) {
        wt <- W[, j]
        if (is.null(fixed$A) && is.null(fixed$mu)) {
          beta <- matrix(stats::lm.wfit(cbind(1, X), Y, wt)$coefficients, ncol = n)
          Aj <- t(beta[-1, , drop = FALSE])
          intercept <- beta[1, ]
        } else if (is.null(fixed$A)) {
          intercept <- fixed$mu[, j]
          beta <- stats::lm.wfit(X, sweep(Y, 2, intercept), wt)$coefficients
          Aj <- t(matrix(beta, ncol = n))
        } else {
          Aj <- matrix(fixed$A[, , , j], nrow = n)
          intercept <- if (is.null(fixed$mu)) {
            colSums((Y - tcrossprod(X, Aj)) * wt) / sum(wt)
          } else fixed$mu[, j]
        }
        residual <- sweep(Y - tcrossprod(X, Aj), 2, intercept)
        Q <- crossprod(residual * sqrt(wt)) / sum(wt)
        expect_equal(matrix(model$A[, , , j], nrow = n), Aj, tolerance = 1e-11)
        expect_equal(model$mu[, j], intercept, tolerance = 1e-11)
        expect_equal(matrix(model$Q[, , j], nrow = n), Q, tolerance = 1e-11)
      }
    }
  }
})
