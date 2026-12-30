# Choosing EEG features in BCIFeatR

For left versus right motor imagery, use `bandpower` to locate power
changes at individual electrodes. Try `CSP` to find combinations of
electrodes that separate the classes. Compare `FBCSP` when those
combinations could differ between bands.

## Choose by the signal you want to measure

Pass the feature name and settings to
[`feat_ex_train()`](reference/featEx4Train.html) as `feature` and `params`.
These examples use four channels sampled at 128 Hz.

| Feature | When to use it | What to set |
| --- | --- | --- |
| `logvar` | Compare overall signal variance at each electrode. | Use `list()` for one log variance per channel. |
| `logvar_pca` | Summarize correlated channels before measuring variance. | Set `ncomps = 2L` to keep two principal components. |
| `bandpower` | Compare power by channel and frequency band. | Supply `fs` and `frequency_bands` as shown below. |
| `Hjorth` | Describe activity, mobility and complexity without choosing bands. | Set `log_activity = TRUE` to log-transform activity. |
| `CSP` | Find spatial filters that emphasize class differences in variance. | Try `ncomps = 2L` per class pair. |
| `FBCSP` | Keep separate spatial features for each band. | Add `ncomps = 2L` to the band settings. |
| `FBCSSP` | Combine the band projections through a second CSP fit. | Use the same band settings and `ncomps = 2L` for both stages. |
| `RW_FBCSP` | Learn spatial filters from Riemannian class means in each band. | Set `fs = 128` for this example. The defaults give two components per band and equal trial weights. |
| `FB_TS` | Measure covariance in separate bands and windows. | Set `fs = 128` and `time_windows = list(c(0, .5), c(.5, 1))` for two halves. |
| `TWSB` | Rank time windows and bands by validation accuracy. | Set `fs = 128`. The model keeps half the blocks by default. Use `folds` to group trials by session. |
| `TS` | Compare channel covariances in a tangent space shared across trials. | Use `cov_type = "oas"` for shrinkage. |
| `ACM_TS` | Include associations between channels at different times. | Use `order = 2L` and `delay = 1L` to add a copy shifted by one sample. |
| `Riemannian` | Compare covariance representations with `TS`. | Set `cov_type = "oas"` and check the version notes below. |
| `ATM` | Track transitions between channels during bursts of activity. | Try `z = 2` for the threshold and `bin = 1L` for single-sample bins. |
| `MVAR` | Estimate how past channel values predict the next sample within a trial. | Set `order = 2L` for two lags. |
| `MSVAR` | Model switching dynamics and extract one log likelihood per class. | Try two regimes (`M = 2L`) and one lag (`p = 1L`). |

See the [filter-bank reference](reference/filter_bank_features.html) for the filter order,
time units and output columns. To classify raw trials directly with 11 covariance
means per class, use [`mf_train()`](reference/mf_train.html) and `predict()`.
Check `model$diagnostics` for convergence and the trials excluded from each mean.

## Fit on training trials and reuse the transform

Supply a list of numeric matrices with samples in rows and channels in
columns. Keep electrode order and units consistent. Use one training label
per trial. The `ATM` extractor also accepts `y = NULL`.

This example uses simulated trials. Set `fs` to your recording rate in Hz
and keep each band strictly between zero and half that rate.

```r
library(BCIFeatR)
set.seed(7)
x <- replicate(16, matrix(rnorm(256 * 4), 256, 4), simplify = FALSE)
y <- factor(rep(c("left", "right"), 6))
bands <- list(c(8, 13), c(13, 30))
params <- list(fs = 128, frequency_bands = bands)

fit <- feat_ex_train(x[1:12], y, "bandpower", params)
z <- feat_ex_test(x[13:16], fit$object, feature = "bandpower")
dim(z)
# [1] 4 8
```

Each of the four held-out trials yields eight features, one per channel
and band. Train the classifier on `fit$features` and `y`, then predict
from `z`.

For cross-session evaluation, hold out a whole session before choosing
bands or component counts. Tune those choices within the training sessions.
Refit on the pooled training trials and use the held-out labels only for
scoring. The [motor imagery tutorial](articles/mi-decoding.html) shows
how to fit a classifier.

## Choose RW_FBCSP settings

In 0.4.1, supply the sampling rate in Hz. The defaults use four bands
(8–12, 12–16, 16–24 and 24–30 Hz), third-order filtering and two
components per band. This gives eight features for two classes.
To change only the filter order, use `list(fs = 128, order = 6L)`.

By default, each trial in a class has equal weight (`weighting = "uniform"`).
Set `weighting = "distance"` to downweight trials far from their peers.
This computes all within-class pairwise distances in each band. Both
options use Riemannian class means and the same log variance proportions.
Check `rw$object$effective_n` in the example below for the effective trial counts.

### Reproduce the previous settings

Use the simulated trials above to compare the 0.4.1 and 0.4.0 defaults. For your own
recordings, replace 128 with the sampling rate in Hz. The 45 Hz upper
edge requires a sampling rate above 90 Hz.

```r
rw <- feat_ex_train(x[1:12], y, "RW_FBCSP", list(fs = 128))
z <- feat_ex_test(x[13:16], rw$object)
params_040 <- list(
  fs = 128,
  frequency_bands = list(c(8, 13), c(13, 30), c(30, 45)),
  order = 6L, ncomps = 4L, weighting = "uniform"
)
rw_040 <- feat_ex_train(x[1:12], y, "RW_FBCSP", params_040)
z_040 <- feat_ex_test(x[13:16], rw_040$object)
c(current = ncol(z), previous = ncol(z_040))
```

The channel count and the smallest training rank across bands cap
`ncomps`. For example, the three BNCI2014-004 channels allow at most
three components per band. If you already have a fitted 0.4.0 object,
`feat_ex_test()` reuses its saved bands, filter order, component count
and spatial filters. Keep the classifier trained on those features.

## Check the package version

In 0.3.4, specify `feature` in
[`feat_ex_test()`](reference/featEx4Test.html). In 0.3.7, the fitted
object also supplies the feature name. The default `Riemannian` features
use covariance entries in 0.3.4 and a whitened log map relative to the
training reference in 0.3.7. Default `MSVAR` initialization uses random
segments in 0.3.4 and deterministic starting points in 0.3.7. When
changing the feature settings, refit the extractor and classifier together.
