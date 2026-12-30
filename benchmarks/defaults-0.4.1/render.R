benchmark_version <- "0.4.1"
source("benchmarks/defaults/render.R", local = TRUE)
if (sys.nframe() == 0L) check_benchmark_readme("--write" %in% commandArgs(TRUE))
