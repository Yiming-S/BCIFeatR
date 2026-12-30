# Validate each release against its documented defaults without passing them to the learner.
rw <- switch(benchmark_version,
  "0.4.0" = list(order = 6L, ncomps = 4L, bands = list(c(8,13), c(13,30), c(30,45))),
  "0.4.1" = list(order = 3L, ncomps = 2L, bands = list(c(8,12), c(12,16), c(16,24), c(24,30))),
  stop("Unknown benchmark version"))
