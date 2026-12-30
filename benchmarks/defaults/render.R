# The README and pkgdown home page use the same unrounded results as the viewer.
benchmark_csv <- sprintf("benchmarks/defaults-%s/summary.csv", benchmark_version)
results <- read.csv(benchmark_csv, stringsAsFactors = FALSE)
metrics <- c("accuracy", "BA", "train_s", "test_s", "total_s")
values <- results[c(metrics, paste0(metrics, "_sd"))]
stopifnot(nrow(results) == 40L, all(results$version == benchmark_version),
          all(is.finite(as.matrix(values))), all(values >= 0),
          all(results$accuracy <= 1), all(results$BA <= 1),
          all(abs(results$total_s - results$train_s - results$test_s) < 1e-9),
          all(results$n_subjects == c(zhou = 4, bnci = 9)[results$dataset]),
          length(unique(results$method)) == 20L, all(table(results$dataset, results$method) == 1L))
results <- results[order(-results$accuracy, results$method), ]

method_name <- function(x) {
  labels <- c(MSVAR = "MSVAR + LDA", MSVAR_direct = "MSVAR (direct)", CSP_MSVAR = "CSP + MSVAR")
  ifelse(x %in% names(labels), labels[x], x)
}

benchmark_highlights <- function() {
  datasets <- c(zhou = "Zhou2016", bnci = "BNCI2014-004")
  lines <- vapply(names(datasets), function(key) {
    rows <- results[results$dataset == key, ]
    fast <- which.min(rows$total_s)
    sprintf("| %s | **%s**<br>%.2f ± %.2f | **%s**<br>%.3f |",
            datasets[key], method_name(rows$method[1]), rows$accuracy[1] * 100,
            rows$accuracy_sd[1] * 100, method_name(rows$method[fast]), rows$total_s[fast])
  }, "")
  paste(c(sprintf("We tested BCIFeatR %s defaults on held-out sessions for all 13 participants. Accuracy is the mean ± SD across participants. Time covers training and batch prediction per fold.", benchmark_version),
          "", "| Dataset | Highest mean accuracy (%) | Fastest mean time (s) |",
          "|:--|:--|:--|", lines), collapse = "\n")
}

benchmark_table <- function() {
  z <- subset(results, dataset == "zhou")
  b <- subset(results, dataset == "bnci")
  b <- b[match(z$method, b$method), ]
  score <- function(row) {
    s <- sprintf("%.2f ± %.2f", row$accuracy * 100, row$accuracy_sd * 100)
    ifelse(row$accuracy == max(row$accuracy), paste0("**", s, "**"), s)
  }
  time <- function(row) {
    s <- sprintf("%.3f ± %.3f", row$total_s, row$total_s_sd)
    ifelse(row$total_s == min(row$total_s), paste0("**", s, "**"), s)
  }
  c("| Method | Zhou accuracy (%) | Zhou time (s) | BNCI accuracy (%) | BNCI time (s) |",
    "|:--|--:|--:|--:|--:|",
    sprintf("| `%s` | %s | %s | %s | %s |", method_name(z$method),
            score(z), time(z), score(b), time(b)))
}

check_benchmark_readme <- function(write = FALSE) {
  path <- "README.md"
  lines <- readLines(path, encoding = "UTF-8")
  if (!any(grepl(paste0("**BCIFeatR ", benchmark_version, "**"), lines, fixed = TRUE))) {
    stop("The README benchmark label does not match the selected results.")
  }
  start <- which(lines == "<!-- benchmark table -->")
  end <- which(lines == "<!-- end benchmark table -->")
  stopifnot(length(start) == 1L, length(end) == 1L, start < end)
  updated <- c(lines[seq_len(start)], "", benchmark_table(), "", lines[end:length(lines)])
  if (write) writeLines(updated, path, useBytes = TRUE)
  else if (!identical(updated, lines)) {
    stop(sprintf("Refresh the README with Rscript --vanilla benchmarks/defaults-%s/render.R --write",
                 benchmark_version))
  }
}
