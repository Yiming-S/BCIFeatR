# BCIFeatR

<!-- version -->

[![R version](https://img.shields.io/badge/R-4.0.0%2B-2557a7)](#installation) [![MIT license](https://img.shields.io/badge/license-MIT-13795b)](LICENSE.html) [![R reference](https://img.shields.io/badge/docs-R_reference-325570)](reference/index.html) [![Feature methods](https://img.shields.io/badge/features-16_methods-535a76)](ALGORITHM_SELECTION_GUIDE.html) [![Zenodo DOI for all versions of BCIFeatR](https://zenodo.org/badge/DOI/10.5281/zenodo.25801326.svg)](https://doi.org/10.5281/zenodo.25801326)

**BCIFeatR is an R package for EEG feature extraction in brain–computer interfaces (BCIs).** Fit spatial filters, measure band power or model temporal dynamics on training trials. Apply the fitted transform to new trials with the same channel order.

[Install](#installation) · [Quick start](#quick-start) · [EEG tutorial](articles/mi-decoding.html) · [Methods](#methods) · [Method selection](ALGORITHM_SELECTION_GUIDE.html) · [R reference](reference/index.html) · [Citation](authors.html#citation) · [Project page](https://yimings.com.cn/portfolio/2026-r-package-bcifeatr/)

![The same 12 simulated test trials before and after common spatial patterns (CSP) projection.](man/figures/csp-example.svg)

Each point is one trial. The classes overlap in channel log variance and separate after CSP projection in this simulation. The axes use different ranges. The quick start below generates both sets of points.

## Cross-session benchmarks

<!-- benchmarks -->

[Compare all 20 methods on both datasets](benchmarks.html) by accuracy, balanced accuracy, training time or prediction time.

## Installation

<!-- install -->

## Quick start

Start with a list of trial matrices. Rows are time samples and columns are EEG channels. Keep one label per training trial.

This example simulates a 10 Hz rhythm in two channels. The channels share the same phase in class A and have opposite phases in class B. Independent noise is added to each channel. The first 24 trials train the filters and the last 12 are held out.

```r
<!-- example -->
# [1] 12  2
```

Each row of `after` holds two CSP log variances for one test trial.
To plot the same feature pairs as in the figure, use the held-out labels to color the points.

```r
group <- y[25:36]
colors <- c("#2056c9", "#bc490c")[group]
plot(before, col = colors, pch = 16, main = "Channel log variance")
plot(after, col = colors, pch = 16, main = "CSP log variance")
```

## Methods

Use [the selection guide](ALGORITHM_SELECTION_GUIDE.html) to choose among 16 values of `feature`. Pass each method's settings in `params` when calling `feat_ex_train()`. Pass the fitted object to `feat_ex_test()` to reuse the training settings.

| Measurement | Feature names |
|:--|:--|
| Channel variance and principal components | `logvar`, `logvar_pca` |
| Frequency content and signal shape | `bandpower`, `Hjorth` |
| Spatial patterns across channels and frequency bands | `CSP`, `FBCSP`, `FBCSSP`, `RW_FBCSP` |
| Covariance structure | `TS`, `ACM_TS`, `Riemannian` |
| Covariance by time window and frequency band | `FB_TS`, `TWSB` |
| Transitions in channel activity | `ATM` |
| Temporal dynamics | `MVAR`, `MSVAR` |

## Choosing windows, bands and a classifier

[`FB_TS`](reference/filter_bank_features.html) retains the requested time windows and bands. `TWSB` ranks them by validation accuracy within the training set. Pass raw trials to [`mf_train()`](reference/mf_train.html) to classify them by their distances to a set of covariance means.

[`RW_FBCSP`](reference/filter_bank_features.html) in 0.4.1 uses four bands (8–12, 12–16, 16–24 and 24–30 Hz), third-order filtering and two components per band. Trials have equal weight within each class. Set `order = 6L` or `weighting = "distance"` independently in `params`. See the [selection guide](ALGORITHM_SELECTION_GUIDE.html#reproduce-the-previous-settings) for the complete 0.4.0 settings. Saved models keep their fitted settings.

## CSP and MSVAR

[`csp_msvar_train()`](reference/csp_msvar_train.html) fits the spatial filters and the switching model together. By default, it learns one scale per component across training trials, preserving differences in power between trials. The standalone [`msvar_train()`](reference/msvar_train.html) scales each trial separately by default. Both have used deterministic initialization since 0.3.7.

## Motor imagery and cross-session evaluation

The [EEG tutorial](articles/mi-decoding.html) walks through signal simulation, feature extraction, classification and feature fusion. For cross-session evaluation, hold out an entire session before fitting the transform. Choose parameters within the training sessions.

**Choosing a representation.** Use `TS` to compare tangent-space features with CSP or band power on the same trials. For optional whitening or direct control over the covariance reference, see [eegwhiten](https://yiming-s.github.io/eegwhiten/) and its [tangent-space example](https://yiming-s.github.io/eegwhiten/articles/eeg-tangent-space.html).

**Comparing sessions.** Keep one row per trial and the same feature columns in both sessions. Use [DA4BCI for R](https://yiming-s.github.io/DA4BCI/) or [DA4BCI for Python](https://yiming-s.github.io/DA4BCI-Python/) to measure the shift and align the features. Compare predictions with and without alignment on the same held-out trials.

[Follow the cross-session classification tutorial in R](https://yimings.com.cn/eeg-cross-session-classification-in-r/) to see how the three packages work together.

## Author and citation

[Yiming Shen](https://yimings.com.cn/) maintains BCIFeatR. Use `citation("BCIFeatR")` in R or copy the [BibTeX entry](authors.html#citation).

<!-- zenodo-citation -->
To cite BCIFeatR 0.4.1, use the Zenodo DOI [10.5281/zenodo.25801327](https://doi.org/10.5281/zenodo.25801327).
<!-- /zenodo-citation -->

For the project across all versions, use [10.5281/zenodo.25801326](https://doi.org/10.5281/zenodo.25801326).

[Version history](news/index.html) · [Report an issue](https://github.com/Yiming-S/BCIFeatR/issues)
