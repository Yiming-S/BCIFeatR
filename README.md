# BCIFeatR

[Documentation](https://yiming-s.github.io/BCIFeatR/) · [Method selection](https://yiming-s.github.io/BCIFeatR/ALGORITHM_SELECTION_GUIDE.html) · [Benchmarks](https://yiming-s.github.io/BCIFeatR/benchmarks.html) · [EEG tutorial](https://yiming-s.github.io/BCIFeatR/articles/mi-decoding.html) · [Function reference](https://yiming-s.github.io/BCIFeatR/reference/)

<p align="center">
  <img src="man/figures/bcifeatr-cover.svg" alt="BCIFeatR cover: EEG trials flow into feature families and a unified train/test API" width="100%">
</p>

<p align="center">
  <a href="https://github.com/Yiming-S/BCIFeatR/actions/workflows/R-CMD-check.yaml"><img alt="R-CMD-check" src="https://github.com/Yiming-S/BCIFeatR/actions/workflows/R-CMD-check.yaml/badge.svg"></a>
  <img alt="R version" src="https://img.shields.io/badge/R-%3E%3D4.0.0-276DC3">
  <a href="LICENSE"><img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-green.svg"></a>
</p>

**BCIFeatR** is an R toolkit for extracting features from multi-channel EEG
trials in offline brain-computer interface (BCI) decoding pipelines. Its main
goal is a leakage-safe, unified train/test interface: fit feature-specific state
on training trials once, then reuse the fitted object unchanged on held-out
trials.

```r
library(BCIFeatR)

# x_train/x_test: lists of trial matrices, each samples x channels
# y_train: factor or coercible class labels
fit <- feat_ex_train(x_train, y_train, feature = "CSP",
                     params = list(ncomps = 4L))

X_train <- fit$features
X_test  <- feat_ex_test(x_test, fit$object)
```

`feat_ex_train()` and `feat_ex_test()` are snake_case aliases for the original
`featEx4Train()` and `featEx4Test()` entry points; the legacy names remain fully
supported. Since 0.3.5, the fitted object identifies the feature method and
numerical tolerance. An explicit mismatch raises an error. Refit older models
and their downstream classifiers when upgrading.

## Why BCIFeatR?

- **One train/test contract** for log-variance, CSP/FBCSP/FBCSSP, tangent-space,
  Riemannian, ATM, band-power, Hjorth, MVAR, and MSVAR features.
- **Deterministic test transforms** that reuse train-time CSP filters,
  preprocessing statistics, tangent references, and generative models.
- **BCI-oriented utilities** for shrinkage covariance estimation, filter banks,
  feature selection, lightweight classifiers, SimAM attention, and MCCA
  multi-view fusion.
- **[Cross-session benchmarks](#real-data-validation)** comparing 20 methods
  on all 13 participants in Zhou2016 and BNCI2014-004.

## Installation

```r
# Install dependencies first, especially for source/local installs
install.packages("gsignal")

# Install from GitHub
install.packages("remotes")
remotes::install_github("Yiming-S/BCIFeatR", dependencies = TRUE)
```

## Supported feature methods

| Method | Description |
|--------|-------------|
| `logvar` | Log-variance of each channel |
| `logvar_pca` | Log-variance after PCA projection |
| `CSP` | Common Spatial Patterns |
| `FBCSP` | Filter-Bank CSP |
| `FBCSSP` | Per-band CSP followed by a second CSP on the concatenated projections |
| `RW_FBCSP` | Learn per-band spatial filters from Riemannian class means with equal or distance-based trial weights |
| `FB_TS` | Map each time window and frequency band at its own covariance reference |
| `TWSB` | Select time windows and bands by validation accuracy within training |
| `TS` | Tangent-space projection from covariance matrices |
| `ACM_TS` | Augmented Covariance Matrix plus tangent space |
| `Riemannian` | Whitened log map at a fitted reference, with optional filtering |
| `ATM` | Avalanche Transition Matrix |
| `bandpower` | Per-channel log or relative band power over a frequency-band bank |
| `Hjorth` | Per-channel Hjorth activity, mobility, and complexity |
| `MVAR` | Per-trial vector-autoregression coefficients plus residual log-variance |
| `MSVAR` | Per-class Markov-switching VAR log-likelihood features |

For `FBCSSP`, set `ncomps = c(2L, 3L)` for two components per band and
three at the second stage in a full-rank binary problem.

`TS` uses row order and multiplies off-diagonal entries by √2. The default
`Riemannian` transform uses column order with unit weights. Both use an
arithmetic reference by default. Set `metric = "riemann"` for the
affine-invariant mean. See `fit$object$coordinates` for the output order.
For the previous covariance representation, set
`representation = "covariance"` in the `Riemannian` parameters. The default
jitter is now zero. For `Riemannian` and `ACM_TS`, `use_filter = TRUE`
selects tangent variables and `use_filter = "fgda"` fits supervised filters.

## Data format

- **Trials** (`x`): a list of numeric matrices, each `samples x channels`.
  Use the same signal units and electrode order at training and prediction.
  Named electrodes must have unique, nonempty names in the same order across
  all trials. Unnamed matrices are matched by position.
- **Labels** (`y`): a factor or coercible vector with one entry per trial.
- **Sessions**: for multi-session inputs, pass lists of trial-lists and
  label-vectors. Each session is fitted/transformed independently using the
  same feature method.

```r
multi_fit <- feat_ex_train(
  x = list(session1_trials, session2_trials),
  y = list(session1_labels, session2_labels),
  feature = "logvar",
  params = list()
)
```

## Working with frequency bands and time windows

```r
params <- list(fs = 250, frequency_bands = list(c(8, 12), c(12, 24)),
               time_windows = list(c(0, 1), c(0, .5), c(.5, 1)),
               filter_scope = "trial", cov_type = "moment")
full <- feat_ex_train(x_train, y_train, "FB_TS", params)
selected <- feat_ex_train(x_train, y_train, "TWSB", params)
selected$object$selection$scores
selected$object$coordinates
held_out <- feat_ex_test(x_test, selected$object)
```

This example uses the whole trial and its two halves. Both models filter the
whole trial before splitting. By default, `FB_TS` filters inside each window.
`TWSB` ranks blocks with five inner folds and refits the retained blocks on
all training trials. Use one fold ID per training trial to keep sessions
together. See `?filter_bank_features` for the defaults and the alternative
`RW_FBCSP` spatial filters.

`RW_FBCSP` gives trials within each class equal weight by default
(`weighting = "uniform"`). This skips pairwise distance calculations.
Set `weighting = "distance"` to downweight trials far from other members
of their class. Both modes estimate Riemannian class means and spatial
filters from the training trials only. Each band needs at least two
independent signal directions.

```r
rw <- feat_ex_train(x_train, y_train, "RW_FBCSP", list(fs = 250))
rw$object$weighting  # "uniform"
weighted <- feat_ex_train(x_train, y_train, "RW_FBCSP",
                          list(fs = 250, weighting = "distance"))
weighted$object$effective_n
```

## Classifiers

BCIFeatR includes lightweight classifiers for package-level experiments and
baselines.

```r
# Riemannian Minimum Distance to Mean, operating directly on raw trials
mdm <- mdm_train(x_train, y_train, metric = "logeuclid")
y_hat <- predict(mdm, x_test)
dists <- predict(mdm, x_test, type = "distance")

# Riemannian means field, 11 power means per class
field <- mf_train(x_train, y_train)
y_hat <- predict(field, x_test)
squared_distances <- predict(field, x_test, type = "features")
field$diagnostics

# Learn CSP filters and per-component scales from the training trials
joint <- csp_msvar_train(x_train, y_train, M = 2L, p = 1L)
y_hat <- predict(joint, x_test)
joint$msvar$diagnostics

# Standalone Markov-switching VAR classifier
msv <- msvar_train(x_train, y_train, M = 2L, p = 1L)
y_hat <- predict(msv, x_test)
ll <- predict(msv, x_test, type = "loglik")
msv$diagnostics
```

The CSP and MSVAR classifier takes raw trials. Its default
`normalization = "training"` centers each projected trial and learns one RMS
per component across the training set. Prediction reuses these scales,
preserving differences in component power across trials. Standalone
`msvar_train()` and the MSVAR feature default to `normalization = "trial"`.
For trials already projected by hand, request `normalization = "training"`
explicitly to retain relative power.

Since 0.3.7 the default MSVAR fit uses deterministic windows and a pooled
residual energy start. Each class keeps the higher training likelihood.
Diagnostics include both likelihoods, the selected start, the best iteration
and state occupancies. For randomized windows use
`control = list(segments = "random")` and set `seed` for reproducibility.

## Multi-view fusion

Use regularized SUMCOR multiset CCA to align several feature views from the same
trials into a shared representation.

```r
V1 <- feat_ex_train(x_train, y_train, "logvar", list())$features
V2 <- feat_ex_train(
  x_train, y_train, "bandpower",
  list(fs = 250, frequency_bands = list(c(8, 13), c(13, 30)))
)$features

mc <- mcca_train(list(V1, V2), ncomp = 4L)
fused_train <- mcca_transform(mc, list(V1, V2))$consensus
```

## Preprocessing and attention

Channel preprocessing (`none`, `center`, `scale`, or `whiten`) and optional
parameter-free SimAM attention are applied before feature extraction through
`params`.

```r
fit <- feat_ex_train(
  x_train, y_train, "TS",
  params = list(cov_type = "oas",
                preprocess = "whiten",
                simam = "vanilla")
)
```

## Real-data validation

**BCIFeatR 0.4.0** · [Interactive results](https://yiming-s.github.io/BCIFeatR/benchmarks.html) · [Summary CSV](benchmarks/defaults-0.4.0/summary.csv) · [Protocol and code](benchmarks/defaults-0.4.0/)

We classified left versus right hand motor imagery in held-out sessions
from the same participant. Each method made 3,440 test predictions across 21 folds.

- **Zhou2016** included all 4 participants and 14 EEG channels. Each of three
  sessions served once as the test set, giving 1,199 test trials.
- **BNCI2014-004** included all 9 participants and 3 EEG channels. We trained
  on sessions 1–3 and tested on sessions 4–5 together, giving 2,241 test trials.

Values are **mean ± sample SD across participants**. We averaged each
participant's folds first and gave each participant equal weight. Accuracy
is the percentage of correct predictions. Time covers training and batch
prediction for one fold on an Apple M3 Ultra. Bold marks the highest mean
accuracy and shortest mean time in each dataset.

<!-- benchmark table -->

| Method | Zhou accuracy (%) | Zhou time (s) | BNCI accuracy (%) | BNCI time (s) |
|:--|--:|--:|--:|--:|
| `FBCSP` | **86.75 ± 3.51** | 8.957 ± 0.419 | 75.12 ± 13.92 | 3.478 ± 0.351 |
| `RW_FBCSP` | 81.96 ± 8.95 | 17.239 ± 0.750 | 73.50 ± 14.44 | 7.967 ± 0.798 |
| `CSP` | 81.40 ± 8.74 | 0.100 ± 0.005 | 73.36 ± 14.83 | 0.040 ± 0.006 |
| `FB_TS` | 80.84 ± 3.40 | 5.952 ± 0.288 | 74.75 ± 12.36 | 2.391 ± 0.249 |
| `bandpower` | 80.64 ± 6.10 | 5.267 ± 0.224 | 74.85 ± 12.42 | 2.152 ± 0.213 |
| `TWSB` | 79.62 ± 3.40 | 16.157 ± 0.748 | 75.33 ± 13.33 | 6.065 ± 0.444 |
| `MDM` | 77.71 ± 7.30 | 0.195 ± 0.006 | 73.35 ± 13.83 | 0.087 ± 0.009 |
| `FBCSSP` | 77.02 ± 18.34 | 8.947 ± 0.428 | 74.06 ± 14.17 | 3.543 ± 0.387 |
| `CSP + MSVAR` | 76.17 ± 9.02 | 19.021 ± 0.945 | 68.37 ± 14.02 | 27.560 ± 3.054 |
| `Hjorth` | 76.04 ± 6.69 | 0.138 ± 0.009 | 73.91 ± 12.21 | 0.071 ± 0.009 |
| `logvar` | 75.46 ± 8.83 | **0.037 ± 0.002** | 71.83 ± 14.52 | **0.017 ± 0.002** |
| `ACM_TS` | 74.88 ± 9.14 | 0.435 ± 0.019 | 75.79 ± 13.05 | 0.121 ± 0.013 |
| `Riemannian` | 74.57 ± 12.00 | 0.137 ± 0.007 | 73.78 ± 14.10 | 0.066 ± 0.007 |
| `TS` | 74.57 ± 12.00 | 0.136 ± 0.009 | 73.78 ± 14.10 | 0.066 ± 0.006 |
| `MF` | 74.52 ± 7.80 | 2.246 ± 0.344 | 72.83 ± 13.97 | 0.710 ± 0.118 |
| `MSVAR (direct)` | 71.24 ± 10.85 | 33.845 ± 1.558 | 63.11 ± 13.04 | 27.727 ± 2.893 |
| `MSVAR + LDA` | 67.22 ± 14.98 | 35.405 ± 1.610 | 62.84 ± 11.44 | 29.254 ± 3.315 |
| `MVAR` | 66.37 ± 5.39 | 1.170 ± 0.051 | **76.03 ± 12.98** | 0.213 ± 0.022 |
| `logvar_pca` | 63.50 ± 16.62 | 0.326 ± 0.011 | 57.00 ± 6.81 | 0.098 ± 0.010 |
| `ATM` | 57.88 ± 1.45 | 0.195 ± 0.014 | 61.51 ± 7.03 | 0.098 ± 0.008 |

<!-- end benchmark table -->

All 16 feature methods use the same shrinkage LDA. MDM, MF, direct MSVAR
and CSP + MSVAR classify trials directly. We used the 0.4.0 defaults for
all optional arguments, including equal trial weights for `RW_FBCSP`.
Required inputs included 250 Hz, four bands for FBCSP, FBCSSP and bandpower,
and 6 or 3 components for PCA on Zhou or BNCI, respectively.

The original preprocessing attenuates frequencies above 35 Hz on Zhou
and 32 Hz on BNCI, limiting the signal in the default 30–45 Hz band of
`RW_FBCSP`. The [interactive table](https://yiming-s.github.io/BCIFeatR/benchmarks.html)
also reports balanced accuracy and separate training and prediction times.

The [historical report](benchmarks/BCIFeatR_realdata_report.md) covers earlier versions.

## Testing

```r
devtools::test()
```

```sh
# Full source-package check
R CMD build .
R CMD check BCIFeatR_*.tar.gz
```

## References

The Markov-switching VAR engine behind the `MSVAR` feature and the
`msvar_train()` / `msvar_predict()` classifier is adapted from the Degras Lab
`msvar` implementation:

> Degras, D., Ting, C.-M., & Ombao, H. (2022). Markov-switching state-space
> models with applications to neuroimaging. *Computational Statistics & Data
> Analysis*.

## License

MIT - see [LICENSE](LICENSE) for details.

---

**Maintainer:** [Yiming Shen](https://yimings.com.cn) · ORCID [0009-0004-6282-3755](https://orcid.org/0009-0004-6282-3755) · Project page: [yimings.com.cn/portfolio/2026-r-package-bcifeatr/](https://yimings.com.cn/portfolio/2026-r-package-bcifeatr/)
