msvar_data <- function() {
  set.seed(621)
  lapply(1:10, function(i) {
    z <- matrix(rnorm((61 + i) * 2L), ncol = 2L)
    colnames(z) <- c("C3", "C4")
    z[, if (i <= 5L) 1L else 2L] <- z[, if (i <= 5L) 1L else 2L] * 3
    z
  })
}

test_that("pooled starts never form lags or transitions across trial boundaries", {
  trials <- list(matrix(1:5, ncol=1), matrix(101:106, ncol=1))
  d <- .msvar_design(trials, 2L)
  expect_equal(d$Y[,1], c(3:5, 103:106))
  expect_equal(d$X[,1], c(2:4, 102:105))
  expect_equal(d$X[,2], c(1:3, 101:104))
  w <- list(matrix(rep(c(.9, .1), 5), 5, 2, byrow = TRUE),
            matrix(rep(c(.2, .8), 6), 6, 2, byrow = TRUE))
  init <- .msvar_group_start(d, w, 2L, "conditional")
  expect_equal(init$Pi, c(.55, .45))
  expected <- 2 * tcrossprod(c(.9, .1)) + 3 * tcrossprod(c(.2, .8))
  expect_equal(init$Z, expected / rowSums(expected))
  power <- .msvar_energy_weights(d, 2L, 2L)
  mass <- Reduce("+", lapply(power, function(m) colSums(m[-(1:2), ])))
  expect_lt(abs(diff(mass)), 1)
  expect_true(all(unlist(power) > 0))
})

test_that("permuting local state labels does not change the aligned start", {
  local <- list(mu = matrix(c(-1,1),1), A = array(.5, c(1,1,1,2)),
                Q = array(.1, c(1,1,2)), weights = cbind(c(.3,.7), c(.7,.3)))
  other <- local
  other$mu <- -local$mu
  other$weights <- local$weights[,2:1]
  expect_equal(unname(.msvar_align(local)), unname(.msvar_align(other)))
})

test_that("each class selects its maximum training likelihood and replays it", {
  x <- msvar_data()
  y <- factor(rep(1:2, each = 5L))
  control <- list(maxit = 4L, nseg = 8L, init = "conditional")
  fit <- msvar_train(x, y, seed = 17, control = control)
  scores <- predict(fit, x, type = "loglik")
  for (cl in levels(y)) {
    z <- fit$diagnostics[[cl]]
    expect_equal(z$selected, names(which.max(z$loglik)))
    expect_equal(max(z$loglik), sum(scores[y == cl, cl]), tolerance = 1e-10)
    expect_equal(sum(z$occupancy), 1, tolerance = 1e-10)
    expect_true(all(is.finite(z$loglik)))
  }
  reverse <- msvar_train(x, factor(y, levels = c("2","1")), seed = 17, control = control)
  expect_equal(predict(reverse, x, type = "loglik")[,levels(y)], scores)
  expect_error(msvar_train(x, y, control = list(maxit = 0)), "maxit")
  expect_error(msvar_train(x, y, control = list(tol = Inf)), "tol")
})

test_that("training RMS retains power and is reused without fitting held-out data", {
  x <- msvar_data()
  y <- rep(1:2, each = 5L)
  params <- list(normalization = "training", seed = 5L,
                 control = list(maxit = 3L, nseg = 10L))
  fit <- feat_ex_train(x, y, "MSVAR", params)
  m <- fit$object$msvar
  z <- do.call(rbind, lapply(x, function(t) sweep(t, 2L, colMeans(t), "-")))
  expect_equal(m$training_rms, sqrt(colMeans(z^2)))
  expect_equal(feat_ex_test(x, fit$object), fit$features)
  idx <- c(1L, 6L)
  expect_equal(feat_ex_test(x[idx], fit$object), fit$features[idx, , drop = FALSE])
  expect_gt(mean(as.integer(predict(m, x)) == y), .9)
  scaled <- lapply(x, function(t) 1e-6*t)
  small <- feat_ex_train(scaled, y, "MSVAR", params)
  expect_equal(fit$features, small$features, tolerance = 1e-8)
  double <- sweep(x[[1]], 2L, c(2, 1), "*")
  pair <- list(x[[1]], double)
  scores <- predict(m, pair, type = "loglik")
  expect_gt(max(abs(scores[1,] - scores[2,])), 1)
  m0 <- msvar_train(x, y, seed = 5L, control = params$control)
  scores <- predict(m0, pair, type = "loglik")
  expect_equal(scores[1,], scores[2,])
  expect_error(msvar_train(x, y, normalization = "bad"), "arg")
})

test_that("fixed transitions and initial probabilities survive a pooled update", {
  x <- msvar_data()[1:2]
  set.seed(12L)
  init <- init_msvar(x[[1]], 2L, 1L, nseg = 12L, rmv_outliers = FALSE)
  init$Pi <- c(.1, .9)
  init$Z <- matrix(c(.9,.1,.2,.8), 2L, byrow = TRUE)
  for (key in c("Pi","Z")) {
    fit <- fit_msvar_multi(x, 2L, 1L, init, control = list(maxit=4L, fixed=init[key]))
    expect_identical(fit$theta[[key]], init[[key]])
  }
})

test_that("VAR scores its actual regularized residual distribution", {
  y <- matrix(rep(c(0, 1), 6), ncol = 1L)
  fit <- fit_var(y, 1L)
  theta <- fit$theta
  residual <- y[-1,1] - theta$mu[1] - theta$A[1,1]*y[-nrow(y),1]
  ll <- stats::dnorm(y[1], log=TRUE) +
    sum(stats::dnorm(residual, sd = sqrt(theta$Q[1,1]), log = TRUE))
  expect_equal(fit$LL, ll)
})
