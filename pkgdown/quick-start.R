library(BCIFeatR)
set.seed(12)
y <- factor(rep(c("A", "B"), 18))
t <- (0:127) / 128
x <- lapply(y, function(group) {
  wave <- sin(2 * pi * 10 * t + runif(1, 0, 2 * pi))
  sign <- if (group == "A") 1 else -1
  cbind(ch1 = wave, ch2 = sign * wave) + matrix(rnorm(256, sd = 0.9), 128, 2)
})

fit <- feat_ex_train(x[1:24], y[1:24], "CSP", list(ncomps = 2L))
test <- x[25:36]
before <- log_var(test)
after <- feat_ex_test(test, fit$object, feature = "CSP")
dim(after)
