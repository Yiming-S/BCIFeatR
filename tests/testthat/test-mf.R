mf_scalar_trials <- function(variance) {
  # With two centered observations OAS gives exactly this scalar variance.
  lapply(variance, function(v) matrix(c(-1, 1) * sqrt(v), ncol = 1L))
}

test_that("MF gives all 11 scalar power means and their squared distances", {
  v <- c(1, 2, 3, 4, 8, 9, 10, 11)
  x <- mf_scalar_trials(v)
  y <- factor(rep(c("L", "R"), each = 4L))
  fit <- mf_train(x, y, tol = 1e-10)
  expect_s3_class(fit, "mf")
  expect_identical(fit$powers, c(-1, -.75, -.5, -.25, -.1, 0, .1, .25, .5, .75, 1))
  expect_identical(fit$outlier_iterations, 4L)
  expect_equal(fit$outlier_threshold, 2.5)
  expect_identical(fit$max_iterations, 150L)
  expected <- unlist(lapply(fit$powers, function(h) {
    vapply(split(v, y), function(w) {
      if (h == 0) exp(mean(log(w))) else mean(w^h)^(1 / h)
    }, numeric(1))
  }), use.names = FALSE)
  expect_equal(unlist(fit$means, use.names = FALSE), expected, tolerance = 1e-9)
  expect_equal(expected[c(1, 11, 21)], c(1 / mean(1 / v[1:4]), 24^.25, 2.5))
  expect_true(all(fit$diagnostics$converged))
  d <- predict(fit, x, type = "distance")
  expect_identical(dim(d), c(8L, 22L))
  expect_equal(unname(d), abs(outer(log(v), log(expected), "-")), tolerance = 1e-9)
  expect_equal(predict(fit, x, type = "features"), d^2, tolerance = 1e-12)
  expect_lt(fit$lda$rank, ncol(d))
  expect_identical(predict(fit, x), y)
})

test_that("noncommuting MF means satisfy the whitened equation and congruence", {
  set.seed(192)
  x <- lapply(1:10, function(i) matrix(rnorm(40), 20, 2) %*%
                matrix(c(1, i / 9, -.6, 1 + i / 4), 2))
  y <- rep(1:2, each = 5)
  powers <- c(.5, -1, 0, -.25, 1, 1e-12)
  train <- function(trials) mf_train(trials, y, "cov", powers, tol = 1e-9)
  m <- train(x)
  T <- matrix(c(2, 1, .5, 1), 2)
  mapped <- train(lapply(x, function(X) X %*% T))
  expect_identical(m$diagnostics$power, rep(powers, each = 2))
  for (i in seq_along(m$means)) {
    M <- m$means[[i]]
    h <- m$diagnostics$power[i]
    expect_equal(mapped$means[[i]], t(T) %*% M %*% T, tolerance = 1e-7)
    # Use a Cholesky whitener independent of the symmetric-root solver.
    W <- solve(chol(M))
    group <- x[y == m$diagnostics$class[i]]
    S <- lapply(group, function(X) {
      e <- eigen(t(W) %*% cov(X) %*% W, symmetric = TRUE)
      d <- if (abs(h) < 1e-10) log(e$values) else (e$values^h - 1) / h
      e$vectors %*% diag(d) %*% t(e$vectors)
    })
    expect_lt(max(abs(Reduce(`+`, S) / length(S))), 1e-8)
  }
  expect_equal(m$means[[5L]], m$means[[11L]], tolerance = 1e-8)
})

test_that("MF learns multiclass LDA from the full distance field with empirical priors", {
  set.seed(403)
  x <- lapply(1:27, function(i) matrix(rnorm(90), 30, 3) * (1 + i / 50))
  y <- factor(rep(c("b", "c", "a"), c(7, 8, 9)), levels = c("c", "a", "b"))
  fit <- mf_train(x[1:24], y, "lw", powers = 1)
  train <- predict(fit, x[1:24], type = "features")
  test <- predict(fit, x[25:27], type = "features")
  means <- t(vapply(split(seq_along(y), y),
                    function(i) colMeans(train[i, , drop = FALSE]), numeric(3)))
  pooled <- crossprod(train - means[as.integer(y), ]) / (length(y) - nlevels(y))
  expected <- vapply(seq_len(nlevels(y)), function(k) {
    drop(sweep(test, 2L, means[k, ] / 2) %*% solve(pooled, means[k, ])) +
      log(mean(as.integer(y) == k))
  }, numeric(3))
  scores <- predict(fit, x[25:27], type = "score")
  expect_identical(colnames(scores), levels(y))
  # Scores can differ by the same additive term for every class of a trial.
  expect_equal(unname(scores - scores[, 1L]), expected - expected[, 1L],
               tolerance = 1e-8)
  expect_identical(as.integer(predict(fit, x[25:27])), max.col(expected))
})

test_that("RPME trims per class and power, refits and retains all trials for LDA", {
  a <- 1 / c(seq(1, 1.3, length.out = 12), 5)
  b <- 1 / c(seq(3, 3.4, length.out = 12), 3.6)
  x <- mf_scalar_trials(c(a, b))
  y <- rep(1:2, each = 13)
  m <- mf_train(x, y, powers = c(-1, 0, 1), outlier_iterations = 1)
  expect_equal(m$diagnostics$removed, c(1, 0, 0, 0, 0, 0))
  expect_equal(m$means[[1]][1, 1], 1 / mean(1 / a[1:12]))
  expect_equal(m$means[[3]][1, 1], exp(mean(log(a))))
  expect_equal(unname(m$lda$counts), c(13L, 13L))
  plain <- mf_train(x, y, powers = -1, outlier_iterations = 0)
  expect_equal(plain$means[[1]][1, 1], 1 / mean(1 / a))
  v <- rep(c(1, 5), c(7, 3))
  capped <- mf_train(mf_scalar_trials(c(v, 2 * v)), rep(1:2, each = 10),
                     powers = 1, outlier_threshold = .1)
  expect_equal(capped$diagnostics$removed, c(0L, 0L))
})

test_that("MF test trials cannot affect other predictions or learned parameters", {
  set.seed(31)
  x <- lapply(1:16, function(i) cbind(C3 = rnorm(40), C4 = rnorm(40) * i / 5))
  y <- rep(1:2, each = 7L)
  m <- mf_train(x[1:14], y)
  before <- serialize(m, NULL)
  held <- x[[15]]
  mixed <- list(held, 1e8 * x[[16]], held)
  for (type in c("distance", "score", "features")) {
    expected <- predict(m, held, type = type)
    observed <- predict(m, mixed, type = type)
    expect_equal(observed[c(1, 3), ], rbind(expected, expected), tolerance = 1e-10)
  }
  expect_identical(serialize(m, NULL), before)
  expect_error(predict(m, held[, 2:1]), "channel")
  expect_error(predict(m, unname(held)), "channel")
  volts <- lapply(x, function(X) X * 1e-6)
  m2 <- mf_train(volts[1:14], y)
  expect_equal(predict(m2, volts, type = "features"),
               predict(m, x, type = "features"), tolerance = 1e-8)
  expect_identical(predict(m2, volts), predict(m, x))
})

test_that("MF damps ill-conditioned updates and reports incomplete fits", {
  set.seed(11)
  transforms <- lapply(1:20, function(i) {
    Q <- qr.Q(qr(matrix(rnorm(9), 3)))
    diag(c(1, 1e-2, 2e-5)) %*% t(Q)
  })
  B <- matrix(rnorm(600), 200)
  x <- lapply(transforms, function(T) B %*% T)
  y <- rep(1:2, each = 10)
  m <- mf_train(x, y, cov_type = "cov", outlier_iterations = 0)
  expect_true(all(m$diagnostics$converged))
  expect_lte(max(m$diagnostics$residual), m$tol)
  expect_true(all(is.finite(predict(m, x, type = "score"))))
  expect_warning(short <- mf_train(x, y, "cov", powers = -.25, max_iterations = 1,
                                  outlier_iterations = 0), "did not converge")
  expect_false(all(short$diagnostics$converged))
  expect_true(all(short$diagnostics$iterations <= 1))
})

test_that("MF validates powers, labels, solver settings and degenerate data", {
  x <- mf_scalar_trials(1:6)
  y <- rep(1:2, each = 3)
  for (p in list(NULL, NA_real_, -1.1, c(.5, .5), matrix(1))) {
    expect_error(mf_train(x, y, powers = p), "powers")
  }
  expect_error(mf_train(x, y[-1]), "length")
  expect_error(mf_train(x, rep(1, 6)), "two classes")
  expect_error(mf_train(x, 1:6), "more trials")
  expect_error(mf_train(x, c(NA, y[-1])), "NA")
  expect_error(mf_train(x, y, outlier_iterations = -.1), "outlier_iterations")
  expect_error(mf_train(x, y, outlier_threshold = 0), "outlier_threshold")
  expect_error(mf_train(x, y, epsilon = 0), "floor")
  expect_error(mf_train(x, y, tol = Inf), "tol")
  expect_error(mf_train(x, y, max_iterations = .5), "max_iterations")
  expect_error(mf_train(rep(x[1], 6), y), "within-class variation")
  expect_error(mf_train(mf_scalar_trials(0:5), y), "nonzero variance")
})
