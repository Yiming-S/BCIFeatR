# Run with Rscript benchmarks/numval.R. Requires pkgload, reticulate and a
# Python with scikit-learn and pyriemann (select it with RETICULATE_PYTHON).
script <- if (sys.nframe() && !is.null(sys.frame(1L)$ofile)) {
  sys.frame(1L)$ofile
} else {
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
}
root <- dirname(dirname(normalizePath(script, mustWork = TRUE)))
pkgload::load_all(root, quiet = TRUE, export_all = FALSE, attach_testthat = FALSE)

library(reticulate)
skcov <- import("sklearn.covariance")
prd <- import("pyriemann.utils.distance")
prm <- import("pyriemann.utils.mean")
prt <- import("pyriemann.utils.tangentspace")
cat(sprintf("BCIFeatR %s, R %s, scikit-learn %s, pyriemann %s\n",
            read.dcf(file.path(root, "DESCRIPTION"))[1, "Version"], getRversion(),
            import("sklearn")$`__version__`, import("pyriemann")$`__version__`))

# Fixed regression limits for these seeded cases. BCIFeatR's OAS includes
# 2/p terms omitted in sklearn's variant. Check its scale law separately
# at high precision. The Riemannian mean is an iterative estimate.
limits <- c(OAS_rel = 5e-3, LW_rel = 1e-10, cov_scale_rel = 1e-10,
            distance_abs = 1e-10, mean_F_rel = 1e-7,
            tangent_abs = 1e-10, norm_abs = 1e-10)

# Maximum over trials of max(abs(A - B)) / max(abs(B)). Each reference
# here is nonzero, including at volt scale. An absolute floor masks errors.
cov_error <- function(actual, reference) {
  max(vapply(seq_along(reference), function(i) {
    a <- actual[[i]]
    b <- reference[[i]]
    stopifnot(identical(dim(a), dim(b)))
    max(abs(a - b)) / max(abs(b))
  }, numeric(1)))
}

validate <- function(trials, multiplier) {
  x <- lapply(trials, function(m) m * multiplier)
  oas <- lapply(x, oas_covariance)
  lw <- lapply(x, LW_covariance)
  oas_py <- lapply(x, function(m) skcov$OAS()$fit(m)$covariance_)
  lw_py <- lapply(x, function(m) skcov$LedoitWolf()$fit(m)$covariance_)
  # Estimate again at unit peak amplitude, then restore the original units.
  scaled_cov <- function(f) lapply(x, function(m) {
    peak <- max(abs(m))
    f(m / peak) * peak^2
  })

  # Both geometry implementations receive the same R covariance matrices.
  arr <- simplify2array(oas)
  py_arr <- aperm(arr, c(3, 1, 2))
  r_dist <- vapply(oas[-1L], function(C) {
    riemannian_distance(oas[[1L]], C)
  }, numeric(1))
  py_dist <- vapply(oas[-1L], function(C) {
    prd$distance_riemann(oas[[1L]], C)
  }, numeric(1))
  r_mean <- riemannian_mean(arr, metric = "riemann")
  py_mean <- prm$mean_riemann(py_arr)
  r_ts <- t(map_2_tangent_space(oas, P_omega = py_mean)$S)
  py_ts <- prt$tangent_space(py_arr, py_mean)
  stopifnot(identical(dim(r_ts), dim(py_ts)), identical(dim(r_mean), dim(py_mean)))
  dref <- vapply(oas, riemannian_distance, numeric(1), B = py_mean)

  c(OAS_rel = cov_error(oas, oas_py),
    LW_rel = cov_error(lw, lw_py),
    cov_scale_rel = max(cov_error(oas, scaled_cov(oas_covariance)),
                        cov_error(lw, scaled_cov(LW_covariance))),
    distance_abs = max(abs(r_dist - py_dist)),
    mean_F_rel = norm(r_mean - py_mean, "F") / norm(py_mean, "F"),
    tangent_abs = max(abs(r_ts - py_ts)),
    norm_abs = max(abs(sqrt(rowSums(r_ts^2)) - dref)))
}

set.seed(1)
trials <- replicate(12L, matrix(rnorm(400L * 8L), 400L, 8L), simplify = FALSE)
# Preserve the original draws and vary channel amplitudes to expose cases
# where a fixed numerical threshold forces shrinkage to a scaled identity.
unequal <- lapply(trials, function(m) sweep(m, 2L, seq_len(ncol(m)), "*"))
errors <- rbind(original = validate(trials, 1),
                original_1e_6 = validate(trials, 1e-6),
                unequal = validate(unequal, 1),
                unequal_1e_5 = validate(unequal, 1e-5),
                unequal_1e_6 = validate(unequal, 1e-6))
stopifnot(identical(colnames(errors), names(limits)))
print(rbind(errors, limit = limits), digits = 5)
failed <- which(!is.finite(errors) | sweep(errors, 2L, limits, ">"), arr.ind = TRUE)
if (nrow(failed)) {
  failures <- sprintf("%s/%s", rownames(errors)[failed[, 1L]], names(limits)[failed[, 2L]])
  stop("Numerical checks failed for ", paste(failures, collapse = ", "), call. = FALSE)
}
cat(sprintf("All %d numerical checks passed.\n", length(errors)))
