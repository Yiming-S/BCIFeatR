csp_msvar_data <- function() {
  set.seed(52)
  x <- lapply(1:10, function(i) {
    z <- matrix(rnorm((70L + i) * 5L), ncol = 5L)
    colnames(z) <- c("C3", "C4", "Cz", "F3", "F4")
    j <- if (i %% 2L) 1L else 2L
    z[, j] <- z[, j] * 3
    z
  })
  list(train = x[1:8], y = factor(rep(c("left", "right"), 4)), test = x[9:10])
}

test_that("CSP then MSVAR defaults to a pooled scale fitted on training samples", {
  d <- csp_msvar_data()
  control <- list(maxit = 3L, nseg = 10L)
  model <- csp_msvar_train(d$train, d$y, control = control)
  expect_s3_class(model, "csp_msvar")
  expect_s3_class(model$msvar, "msvar")
  expect_identical(model$msvar$normalization, "training")
  expect_identical(dim(model$filter), c(5L, 4L))
  csp <- feat_ex_train(d$train, d$y, "CSP", list(ncomps = 4L))$object
  expect_identical(model$schema, csp$schema)
  expect_equal(model$filter, csp$filter)

  # Reproduce the two-stage fit from raw samples with unequal trial lengths.
  project <- function(x) lapply(x, function(z) z %*% csp$filter)
  train <- project(d$train)
  centered <- lapply(train, function(z) sweep(z, 2, colMeans(z), "-"))
  rms <- sqrt(colMeans(do.call(rbind, centered)^2))
  expect_equal(model$msvar$training_rms, rms, tolerance = 1e-12)
  manual <- msvar_train(train, d$y, control = control, normalization = "training")
  expected <- msvar_predict(manual, project(d$test))
  expect_identical(predict(model, d$test), expected$y_hat)
  scores <- predict(model, d$test, type = "loglik")
  expect_equal(scores, expected$loglik, tolerance = 1e-10)
  expect_equal(predict(model, d$test[[1]], type = "loglik"),
               scores[1, , drop = FALSE])
  expect_equal(predict(model, list(d$test[[1]], 10 * d$test[[2]]), type = "loglik")[1, ],
               scores[1, ])
  expect_gt(max(abs(predict(model, 2 * d$test[[1]], type = "loglik")[1, ] - scores[1, ])), 1)
  expect_equal(predict(unserialize(serialize(model, NULL)), d$test, type = "loglik"), scores)
  expect_equal(model$msvar$training_rms, rms, tolerance = 1e-12)
})

test_that("CSP MSVAR retains the explicit trial mode and the standalone defaults", {
  d <- csp_msvar_data()
  ctl <- list(maxit = 2L, nseg = 8L, segments = "random")
  model <- csp_msvar_train(d$train, d$y, ncomps = 1L, p = 2L,
                           control = ctl, seed = 3L, normalization = "trial")
  expect_identical(dim(model$filter), c(5L, 1L))
  expect_identical(model$msvar$normalization, "trial")
  expect_null(model$msvar$training_rms)
  projected <- lapply(d$train, `%*%`, model$filter)
  direct <- msvar_train(projected, d$y, p = 2L, control = ctl, seed = 3L)
  dispatch <- feat_ex_train(projected, d$y, "MSVAR",
                            list(p = 2L, control = ctl, seed = 3L))
  expect_identical(direct$normalization, "trial")
  expect_identical(dispatch$object$msvar$normalization, "trial")
  scores <- predict(model, d$train, type = "loglik")
  expect_equal(scores, predict(direct, projected, type = "loglik"))
  expect_equal(unname(scores), unname(dispatch$features))
  expect_equal(predict(model, 2 * d$test[[1]], type = "loglik"),
               predict(model, d$test[[1]], type = "loglik"))
})

test_that("default CSP MSVAR is independent of the seed and global random state", {
  d <- csp_msvar_data()
  ctl <- list(maxit = 2L, nseg = 8L)
  set.seed(15L)
  before <- .Random.seed
  a <- csp_msvar_train(d$train, d$y, ncomps = 2L, control = ctl, seed = 1L)
  expect_identical(.Random.seed, before)
  set.seed(27L)
  b <- csp_msvar_train(d$train, d$y, ncomps = 2L, control = ctl, seed = 5L,
                       normalization = "training")
  expect_equal(a$msvar$models, b$msvar$models, tolerance = 1e-12)
  expect_identical(predict(a, d$test), predict(b, d$test))
  expect_equal(predict(a, d$test, type = "loglik"), predict(b, d$test, type = "loglik"),
               tolerance = 1e-12)
  scale_units <- function(x) lapply(x, function(z) z * 1e-6)
  scaled <- csp_msvar_train(scale_units(d$train), d$y, ncomps = 2L, control = ctl)
  expect_equal(predict(a, d$test, type = "loglik"),
               predict(scaled, scale_units(d$test), type = "loglik"), tolerance = 1e-8)
})

test_that("CSP MSVAR checks the original electrodes before projection", {
  d <- csp_msvar_data()
  model <- csp_msvar_train(d$train, d$y, control = list(maxit = 2L, nseg = 8L))
  z <- d$test[[1]]
  expect_error(predict(model, z[, 5:1]), "channel names")
  expect_error(predict(model, unname(z)), "channel names")
  expect_error(predict(model, z[, 1:4]), "5 channels")
  z[1, 1] <- Inf
  expect_error(predict(model, z), "non-finite")
  expect_error(csp_msvar_train(list(), d$y), "trial matrices")
  expect_error(csp_msvar_train(list(d$train), list(d$y)), "trial matrices")
  d$train[[2]] <- d$train[[2]][, 5:1]
  expect_error(csp_msvar_train(d$train, d$y), "channel names")
})
