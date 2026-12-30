test_that("TWSB folds are deterministic, stratified and reusable", {
  y <- factor(rep(c("left", "right", "feet"), 6), levels = c("feet", "left", "right", "unused"))
  f <- .twsb_folds(y)
  expected <- as.vector(rbind(c(1:5, 1L), c(2:5, 1:2), c(3:5, 1:3)))
  expect_identical(f, expected)
  expect_identical(.twsb_folds(y), f)
  expect_lte(diff(range(table(f))), 1)
  for (ff in split(f, y, drop = TRUE)) expect_lte(diff(range(tabulate(ff, 5L))), 1)
  expect_identical(.twsb_folds(rep(1:2, each = 4), list(folds = 2)), rep(1:2, 4))
  manual <- rep(3:1, each = 6)
  expect_identical(.twsb_folds(y, list(folds = manual)), manual)
})

test_that("TWSB folds exclude invalid counts, missing folds and training class loss", {
  y <- rep(1:2, 3)
  for (f in list(0, 1, 1.5, 7, c(1, 2), rep(1L, 6), rep(c(1, 3), each = 3),
                 c(1, 1, 2, 1, 2, NA), c(1.5, 1, 2, 1, 2, 2))) {
    expect_error(.twsb_folds(y, list(folds = f)), "fold")
  }
  expect_error(.twsb_folds(y, list(folds = y)), "training split")
  expect_error(.twsb_folds(c(y, 3)), "training split")
  expect_error(.twsb_folds(rep(1, 6)), "two observed classes")
  expect_error(.twsb_folds(c(y, NA)), "NA labels")
  expect_error(.twsb_folds(c(y, Inf)), "finite")
})

test_that("TWSB loss sums the cross-entropies and penalizes every class", {
  # Logits (log(3), 0) and (-log(3), 0) give true-class probabilities 3/4.
  X <- matrix(c(1, -1))
  y <- cbind(1:2, 1:2)
  loss <- .twsb_loss(c(log(3), 0), X, y, 2)
  expect_equal(loss$value, 2 * log(4 / 3) + log(3)^2)
  expect_equal(loss$gradient, c(-0.5 + 2 * log(3), 0.5))
  large <- .twsb_loss(c(-1000, 1000), X, y, 1)
  expect_equal(large$value, 4000 + 1e6)
  expect_true(all(is.finite(large$gradient)))

  X <- matrix(sin(1:12), 4, 3)
  y <- cbind(1:4, c(1, 3, 2, 1))
  w <- cos(1:9)
  objective <- function(v) .twsb_loss(v, X, y, c(0.5, 0.1, 0.01))
  numerical <- apply(diag(9) * 1e-5, 2, function(step) {
    (objective(w + step)$value - objective(w - step)$value) / 2e-5
  })
  expect_equal(objective(w)$gradient, numerical, tolerance = 1e-8)
})

test_that("TWSB validates held-out labels and deterministically resolves zero logits", {
  y <- factor(c("left", "left", "right", "right"), levels = c("right", "left", "other"))
  X <- cbind(c(-2, -1, 1, 2), 0)
  expect_equal(.twsb_score(X, y, X, y), 1)
  expect_equal(.twsb_score(X, y, X, rev(y)), 0)
  expect_equal(.twsb_score(X, y, X[1, , drop = FALSE], "left"), 1)
  expect_equal(.twsb_score(X * 0, y, X, c("left", rep("right", 3))), 0.25)
  expect_error(.twsb_score(X, y, X, rep("other", 4)), "unseen class")
  expect_error(.twsb_score(X, y, X[, 1, drop = FALSE], y), "equal width")
  expect_error(.twsb_score(X, y, X * Inf, y), "finite")
  expect_error(.twsb_score(X, y[-1], X, y), "number of trials")
  expect_error(.twsb_score(X, y, X, y[-1]), "number of trials")
  for (d in list(0, -1, NA, Inf, 1:2)) {
    expect_error(.twsb_score(X, y, X, y, list(penalty = d)), "penalty")
  }
})

test_that("TWSB on a wide rank-deficient matrix agrees with direct Eq. 14 fits", {
  set.seed(1234)
  y <- rep(1:3, 4)
  X <- matrix(rnorm(60), 12, 5)
  X[, 1] <- 4 * X[, 1]
  X <- cbind(X, X[, 2:4], -X, 0)
  validation <- matrix(rnorm(36 * ncol(X)), 36)
  Y <- diag(3)[y, ]
  for (delta in c(0.02, 1, 12)) {
    # Independent fit in original coordinates, numerical derivatives.
    objective <- function(b) {
      z <- X %*% matrix(b, nrow = ncol(X))
      sum(log(rowSums(exp(z)))) - sum(z * Y) + delta * sum(b^2) / 2
    }
    opt <- stats::optim(numeric(ncol(X) * 3), objective, method = "BFGS",
                        control = list(reltol = 1e-12, maxit = 1000))
    expect_equal(opt$convergence, 0)
    logits <- validation %*% matrix(opt$par, nrow = ncol(X))
    expected <- max.col(logits, ties.method = "first")
    expect_equal(.twsb_score(X, y, validation, expected, list(penalty = delta)), 1)
  }
})

test_that("TWSB avoids an all-zero initialization stop for tiny feature units", {
  X <- cbind(c(-1, -1, 1, 1))
  y <- c(1, 1, 2, 2)
  for (a in c(1e-12, 1e-10, 1e-8, 1e-6, 1)) {
    expect_equal(.twsb_score(a * X, y, a * X, y), 1)
  }
  expect_equal(.twsb_score(0 * X, y, X, y), 0.5)
})

test_that("TWSB converges on strongly correlated high-amplitude features", {
  set.seed(4313)
  X <- matrix(rnorm(160), 160, 105) + matrix(rnorm(160 * 105, sd = 0.01), 160)
  y <- rep(1:3, length.out = nrow(X))
  # Joint rescaling of X and sqrt(delta) leaves predictions unchanged.
  val <- matrix(rnorm(30 * 105), 30)
  truth <- rep(1:3, 10)
  score <- .twsb_score(100 * X, y, 100 * val, truth)
  expect_equal(score, .twsb_score(X, y, val, truth, list(penalty = 1e-4)))
})

test_that("TWSB selection averages folds equally and ranks ties by block ID", {
  scores <- rbind(c(0.5, 1), c(0.75, 0.75), c(1, 1))
  fit <- .twsb_select(scores)
  expect_equal(fit$scores, c(0.75, 0.75, 1))
  expect_identical(fit$ranking, c(3L, 1L, 2L))
  expect_identical(fit$selected_blocks, c(3L, 1L))
  expect_identical(fit$fold_scores, scores)
  expect_identical(fit$keep_blocks, 2L)
  expect_equal(fit$penalty, 1)
  all <- .twsb_select(scores, list(keep_blocks = 3, penalty = 0.5))
  expect_identical(all$selected_blocks, fit$ranking)
  expect_equal(all$penalty, 0.5)
  expect_identical(.twsb_select(scores[1, , drop = FALSE])$selected_blocks, 1L)
  for (b in list(0, 4, NA, 0.2, 1:2)) {
    expect_error(.twsb_select(scores, list(keep_blocks = b)), "keep_blocks")
  }
  for (s in list(cbind(1), scores * 2, scores * NA, -scores)) {
    expect_error(.twsb_select(s), "accuracy matrix")
  }
})
