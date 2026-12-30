test_that("deterministic segments span both ends and never duplicate a window", {
  set.seed(194)
  prior <- .Random.seed
  w <- .msvar_grid(1125, 15, 1125, 20)
  expect_identical(.Random.seed, prior)
  expect_equal(nrow(w), 20L)
  len <- w[, 2] - w[, 1] + 1L
  expect_true(all(len >= 15 & len <= 1125))
  expect_gt(length(unique(len)), 1)
  expect_true(all(vapply(split(w[, 1], len), min, numeric(1)) == 1))
  expect_true(all(vapply(split(w[, 2], len), max, numeric(1)) == 1125))
  expect_true(all(vapply(1:1125, function(j) any(w[, 1] <= j & w[, 2] >= j), logical(1))))
  expect_equal(.msvar_grid(13, 10, 10, 20), cbind(start = 1:4, end = 10:13))
  for (n in c(5L, 25L, 100L)) {
    z <- .msvar_grid(11L, 8L, 11L, n)
    expect_false(any(duplicated(z)))
    expect_true(all(z[, 1] >= 1 & z[, 2] <= 11))
  }
})

test_that("equal energy cannot split identical samples by trial order", {
  e <- c(3, 2, 1, 2, 2, 1, 2, 2)
  w <- .msvar_power_groups(e, 3L)
  idx <- c(8, 6, 7, 4, 2, 1, 5, 3)
  expect_equal(.msvar_power_groups(e[idx], 3L), w[idx, ])
  expect_equal(w[e == 2, ], matrix(rep(w[2, ], each = 5), nrow = 5))
  expect_equal(rowSums(w), rep(1, length(e)))
  expect_true(all(w > 0))
  expect_equal(.msvar_power_groups(rep(4, 12), 3), matrix(1/3, 12, 3))
  expect_equal(.msvar_power_groups(1:4, 2), (diag(2)[c(1,1,2,2), ] + .25) / 1.5)
})

test_that("default starts do not attach random windows to trial positions", {
  set.seed(4)
  x <- lapply(1:8, function(i) matrix(rnorm((60+i)*2), ncol = 2))
  y <- factor(rep(1:2, 4))
  for (init in c("conditional", "mvn")) {
    con <- list(maxit = 3L, init = init, nseg = 9L, tol = 0)
    state <- .Random.seed
    a <- msvar_train(x, y, M = 3L, p = 2L, control = con)
    b <- msvar_train(rev(x), rev(y), M = 3L, p = 2L, control = con, seed = 5L)
    expect_identical(.Random.seed, state)
    expect_equal(predict(a, x, type = "loglik"), predict(b, x, type = "loglik"),
                 tolerance = 1e-8)
    expect_identical(predict(a, x), predict(b, x))
    expect_identical(a$control$segments, "deterministic")
    for (j in 1:2) {
      d <- a$diagnostics[[j]]
      expect_equal(d$loglik, b$diagnostics[[j]]$loglik, tolerance = 1e-8)
      expect_equal(d$iterations, 3L)
      expect_true(d$best_iteration %in% 1:3)
      expect_length(d$failures, 0)
    }
  }
})

test_that("a missing segment start leaves the pooled start usable", {
  x <- lapply(1:4, function(i) matrix(c(-1, 1, -1, 1) * i, ncol = 1L))
  y <- c(1, 1, 2, 2)
  fit <- msvar_train(x, y, p = 2L, control = list(maxit = 1L, tol = 0))
  expect_true(all(is.finite(predict(fit, x, type = "loglik"))))
  for (d in fit$diagnostics) {
    expect_identical(d$selected, "energy")
    expect_identical(d$best_iteration, 1L)
    expect_match(d$failures[["segment"]], "distinct windows")
  }
  expect_error(msvar_train(x, y, control = list(nseg = 0)), "nseg")
  expect_error(msvar_train(x, y, control = list(minlen = 1)), "minlen")
  expect_error(msvar_train(x, y, control = list(segments = "bad")), "arg")
  expect_error(msvar_train(x, y, seed = NA_real_), "seed")
  expect_error(msvar_train(x, y, seed = 1.5), "seed")
})

test_that("random sampling is opt-in and zero tolerance uses the full budget", {
  set.seed(310)
  x <- lapply(1:6, function(i) matrix(rnorm(90), ncol = 1))
  y <- rep(1:2, each = 3)
  ctl <- list(maxit = 7L, tol = 0, nseg = 8L, segments = "random")
  a <- msvar_train(x, y, control = ctl, seed = 1L)
  b <- msvar_train(x, y, control = ctl, seed = 1L)
  c <- msvar_train(x, y, control = ctl, seed = 2L)
  expect_identical(a$models, b$models)
  expect_equal(a$diagnostics[[1]]$loglik["energy"], c$diagnostics[[1]]$loglik["energy"])
  expect_false(isTRUE(all.equal(a$diagnostics[[1]]$loglik["segment"],
                                c$diagnostics[[1]]$loglik["segment"])))
  expect_true(all(vapply(a$diagnostics, function(d) d$iterations == 7L, logical(1))))
  expect_equal(fit_msvar(x[[1]], 2L, 1L, control = ctl)$iters, 7L)
})
