# Reference calculation for short trials. Enumerate the complete state paths
# and sum their joint probabilities, without using the filter or smoother.
enumerate_msvar <- function(y, theta, init) {
  d <- ncol(y)
  p <- dim(theta$A)[3L]
  states <- seq_along(theta$Pi)
  times <- if (init == "conditional") (p + 1L):nrow(y) else seq_len(nrow(y))
  paths <- as.matrix(expand.grid(rep(list(states), length(times))))
  joint <- log(theta$Pi[paths[, 1L]])
  for (i in seq_along(times)) {
    t <- times[i]
    if (i > 1L) {
      edges <- cbind(paths[, i - 1L], paths[, i])
      joint <- joint + log(theta$Z[edges])
    }
    if (t <= p) {
      joint <- joint + sum(stats::dnorm(y[t, ], log = TRUE))
      next
    }
    # Direct Gaussian density with each lag applied to a column vector.
    emission <- vapply(states, function(j) {
      r <- y[t, ] - theta$mu[, j]
      for (lag in seq_len(p)) {
        r <- r - drop(matrix(theta$A[, , lag, j], d, d) %*% y[t - lag, ])
      }
      Q <- matrix(theta$Q[, , j], d, d)
      -0.5 * (d * log(2 * pi) + log(det(Q)) + sum(r * solve(Q, r)))
    }, numeric(1))
    joint <- joint + emission[paths[, i]]
  }
  mass <- exp(joint - max(joint))
  posterior <- mass / sum(mass)
  Ms <- matrix(0, nrow(y), length(states))
  transitions <- matrix(0, length(states), length(states))
  for (i in seq_along(times)) {
    for (j in states) {
      here <- paths[, i] == j
      Ms[times[i], j] <- sum(posterior[here])
      if (i > 1L) {
        for (k in states) {
          transitions[k, j] <- transitions[k, j] +
            sum(posterior[here & paths[, i - 1L] == k])
        }
      }
    }
  }
  list(LL = max(joint) + log(sum(mass)), Ms = Ms, sum_Ms2 = transitions,
       occupancy = colMeans(Ms[times, , drop = FALSE]))
}

# Asymmetric transitions, correlated noise and distinct lag matrices make
# state order, lag order and matrix transposition observable.
path_y <- cbind(c(-1.2, 0.4, 0.2, -0.8, 0.7, 1.5),
                c(0.7, 0.2, -1.3, 0.6, 1.2, -0.4))
path_theta <- list(
  Pi = c(0.7, 0.3),
  Z = rbind(c(0.87, 0.13), c(0.31, 0.69)),
  mu = cbind(c(-0.1, 0.2), c(0.4, -0.3)),
  A = array(c(0.2, 0.1, -0.3, 0.4, 0.1, 0.05, 0.25, -0.1,
              -0.1, 0.3, 0.4, 0.2, 0.2, -0.2, 0.1, 0.15), c(2, 2, 2, 2)),
  Q = array(c(0.8, 0.2, 0.2, 1.1, 1.2, -0.3, -0.3, 0.7), c(2, 2, 2))
)

test_that("MSVAR filtering, smoothing and transition counts agree with all paths", {
  for (init in c("conditional", "mvn")) {
    # The final smoothed row of each prefix is its filtered distribution.
    for (last in 4:6) {
      y <- path_y[seq_len(last), , drop = FALSE]
      expected <- enumerate_msvar(y, path_theta, init)
      got <- skfs_var(y, 2L, 2L, path_theta, init)
      expect_equal(got$LL, expected$LL, tolerance = 1e-11)
      expect_equal(got$Ms, expected$Ms, tolerance = 1e-11)
      expect_equal(got$sum_Ms2, expected$sum_Ms2, tolerance = 1e-11)
    }
  }
})

test_that("a temporarily unlikely MSVAR path can recover without switching", {
  # Only the two constant paths are possible. Regime 2 trails by 900 log
  # units at t=2 but leads by 200 after the last observation.
  y <- matrix(c(0, -45, 55), ncol = 1)
  theta <- list(Pi = c(0.5, 0.5), Z = diag(2), mu = matrix(c(-10, 10), 1),
                A = array(0, c(1, 1, 1, 2)), Q = array(1, c(1, 1, 2)))
  expected <- enumerate_msvar(y, theta, "conditional")
  got <- skfs_var(y, 2L, 1L, theta, "conditional")
  expect_equal(got$LL, expected$LL, tolerance = 1e-11)
  expect_equal(got$Ms, expected$Ms, tolerance = 1e-11)
  expect_equal(got$sum_Ms2, expected$sum_Ms2, tolerance = 1e-11)
})

test_that("identical emissions preserve nonuniform state probabilities at extreme scales", {
  y <- matrix(c(0, 1e9, -1e9, 1e9), ncol = 1)
  for (M in 2:3) {
    z <- matrix(seq_len(M * M), M, M)
    theta <- list(Pi = seq_len(M) / sum(seq_len(M)), Z = z / rowSums(z),
                  mu = matrix(0, 1, M), A = array(0, c(1, 1, 1, M)),
                  Q = array(1, c(1, 1, M)))
    # Every path shares the same observation density. Evaluate the exact
    # posterior at zero to avoid losing the log prior in a sum near -5e17.
    expected <- enumerate_msvar(0 * y, theta, "conditional")
    got <- skfs_var(y, M, 1L, theta, "conditional")
    expect_equal(got$Ms, expected$Ms, tolerance = 1e-11)
    expect_equal(got$sum_Ms2, expected$sum_Ms2, tolerance = 1e-11)
  }
})

test_that("a regime can be unreachable initially and become reachable later", {
  y <- matrix(c(-0.6, 0.1, 0.4, 0.9, -0.2), ncol = 1)
  theta <- list(Pi = c(1, 0, 0),
                Z = rbind(c(0.8, 0.2, 0), c(0, 0, 1), c(0, 0.1, 0.9)),
                mu = matrix(c(-0.3, 0.2, 0.1), 1),
                A = array(c(0.1, 0.2, -0.4), c(1, 1, 1, 3)),
                Q = array(c(0.5, 1, 1.2), c(1, 1, 3)))
  expected <- enumerate_msvar(y, theta, "conditional")
  got <- skfs_var(y, 3L, 1L, theta, "conditional")
  expect_equal(got$LL, expected$LL, tolerance = 1e-11)
  expect_equal(got$Ms, expected$Ms, tolerance = 1e-11)
  expect_equal(got$sum_Ms2, expected$sum_Ms2, tolerance = 1e-11)
})

test_that("MSVAR feature columns average posteriors over the modeled rows only", {
  second <- path_theta
  second$mu <- -path_theta$mu
  second$Pi <- c(1, 0)
  models <- list(L = path_theta, R = second)
  standardized <- apply(path_y, 2, function(v) {
    z <- v - mean(v)
    z / sqrt(mean(z^2))
  })
  for (init in c("conditional", "mvn")) {
    model <- list(classes = names(models), models = models, M = 2L, p = 2L,
                  control = list(init = init))
    ref <- lapply(models, function(th) enumerate_msvar(standardized, th, init))
    expected <- c(ref$L$LL, ref$R$LL, ref$L$occupancy, ref$R$occupancy)
    got <- .msvar_feature(model, list(path_y), include_occupancy = TRUE)
    expect_identical(colnames(got), c("msvar_LL_L", "msvar_LL_R", "msvar_occ_L_r1",
                                    "msvar_occ_L_r2", "msvar_occ_R_r1", "msvar_occ_R_r2"))
    expect_equal(as.numeric(got), expected, tolerance = 1e-11)
  }
})

test_that("MSVAR initialization counts adjacent states regardless of VAR order", {
  set.seed(5)
  y <- matrix(rnorm(140), 70, 2)
  for (init in c("mvn", "conditional")) {
    set.seed(11)
    fit <- if (init == "mvn") {
      init_msvar(y, 2L, 2L, nseg = 16L, rmv_outliers = FALSE)
    } else {
      init_msvar(y, 2L, 2L, nseg = 16L, rmv_outliers = FALSE, init = "conditional")
    }
    first <- if (init == "conditional") 3L else 1L
    w <- fit$weights
    counts <- matrix(0, 2, 2)
    for (t in first:(nrow(y) - 1L)) counts <- counts + outer(w[t, ], w[t + 1L, ])
    expect_equal(fit$Pi, w[first, ])
    expect_equal(fit$Z, counts / rowSums(counts), tolerance = 1e-11)

    # The first E-step should use that same seed through fit_msvar().
    set.seed(11)
    control <- list(maxit = 1L, nseg = 16L, rmv_outliers = FALSE, init = init)
    first_fit <- fit_msvar(y, 2L, 2L, control = control)
    expect_equal(first_fit$theta$Pi, fit$Pi)
    expect_equal(first_fit$theta$Z, fit$Z, tolerance = 1e-11)
  }
})
