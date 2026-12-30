test_that("sparse segment coverage yields normalized, reachable initial states", {
  set.seed(11)
  y <- rnorm(100L)
  set.seed(4)
  segments <- rand_segments(100L, minlen = 10L, maxlen = 10L, nsegments = 5L)
  covered <- logical(length(y))
  for (i in seq_len(nrow(segments))) {
    covered[segments[i, 1]:segments[i, 2]] <- TRUE
  }
  set.seed(4)
  fit <- init_msvar(y, 2L, 1L, minlen = 10L, maxlen = 10L, nseg = 5L,
                    rmv_outliers = FALSE, init = "conditional")
  expect_equal(rowSums(fit$weights), rep(1, length(y)))
  expect_true(all(fit$weights[!covered, ] == 0.5))
  expect_true(any(fit$weights[covered, ] > 0.99))
  expect_true(all(fit$weights > 0))
  expect_true(all(fit$Pi > 0))
  expect_true(all(fit$Z > 0))
  expect_equal(rowSums(fit$Z), c(1, 1))
})

test_that("an infeasible minimum cluster size retains every fallback segment", {
  set.seed(11)
  x <- matrix(rnorm(160), 80, 2)
  set.seed(23)
  expect_warning(
    fallback <- init_msvar(x, 2L, 1L, nseg = 8L, minclustsize = 9L, rmv_outliers = FALSE),
    "minclustsize"
  )
  set.seed(23)
  regular <- init_msvar(x, 2L, 1L, nseg = 8L, rmv_outliers = FALSE)
  expect_length(fallback$clustsize, 2L)
  expect_equal(sum(fallback$clustsize), 8)
  expect_equal(fallback, regular)
})

test_that("univariate initialization keeps matrix dimensions on short trials", {
  set.seed(25)
  x <- rnorm(4L)
  fit <- init_msvar(x, 2L, 2L, nseg = 4L, rmv_outliers = FALSE, init = "conditional")
  expect_identical(dim(fit$weights), c(4L, 2L))
  expect_identical(dim(fit$mu), c(1L, 2L))
  expect_identical(dim(fit$A), c(1L, 1L, 2L, 2L))
  expect_identical(dim(fit$Q), c(1L, 1L, 2L))
  expect_true(all(is.finite(unlist(fit))))
  expect_equal(rowSums(fit$Z), c(1, 1))
})

test_that("invalid segment settings are rejected before sampling", {
  y <- matrix(seq_len(20), 10, 2)
  expect_error(init_msvar(y, 2L, 2L, minlen = 2L), "minlen")
  expect_error(init_msvar(y, 2L, 2L, minlen = 5L, maxlen = 4L), "minlen")
  expect_error(init_msvar(y, 2L, 2L, maxlen = 11L), "maxlen")
  expect_error(init_msvar(y, 2L, 2L, nseg = 0L), "nseg")
  expect_error(init_msvar(y, 2L, 2L, minclustsize = 1.5), "minclustsize")
  expect_error(init_msvar(y, 2L, 9L), "samples")
  expect_error(init_msvar(y, 2L, 1L, rmv_outliers = NA), "rmv_outliers")
})
