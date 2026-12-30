# BCIFeatR 0.4.1

* `RW_FBCSP` now uses four bands (8–12, 12–16, 16–24 and 24–30 Hz),
  third-order filtering and two spatial components per band and contrast.
  Binary classification produces eight features. Trials still receive equal
  weight within each class. Distance weighting remains available.
* Set `order = 6L` for sixth-order filtering. To reproduce the 0.4.0 defaults,
  also set `ncomps = 4L` and
  `frequency_bands = list(c(8, 13), c(13, 30), c(30, 45))`.
  Existing fitted objects reuse their saved settings. Refit both the feature
  extractor and its downstream classifier to adopt the new defaults.

# BCIFeatR 0.4.0

* `FB_TS` estimates separate tangent references for each time window and
  frequency band. The fitted object records the source of every column.
* `TWSB` evaluates blocks with regularized softmax regression on inner
  training splits. It refits the retained blocks on the entire training set.
* `RW_FBCSP` uses equal trial weights by default (`weighting = "uniform"`)
  when estimating each band's Riemannian class means. Set
  `weighting = "distance"` to downweight trials far from others in their class.
  Each fitted object records weights and effective sample sizes.
  It excludes directions with no training power before regularization.
  Odd component counts use the more discriminative remaining spectral end.
* Affine-invariant distances and logarithmic maps use a matrix
  factorization when whitening would lose precision in small eigenvalues.
  This also applies to the class means in `RW_FBCSP` and `mf_train()`.
* `mf_train()` fits a Riemannian means field and an LDA classifier.
  `predict()` returns labels, scores, distances or squared-distance features.
* The 13 earlier feature methods retain their existing defaults.

# BCIFeatR 0.3.7

* `csp_msvar_train()` learns CSP filters and per-component training scales
  together. Pass raw trials to `predict()` to reuse both. This classifier
  retains relative component power by default. Standalone `msvar_train()`
  and the MSVAR feature still default to per-trial scaling.
* MSVAR now places windows of several lengths at evenly spaced positions
  within each trial. Together with the pooled energy start this removes
  random draws from the default fit. Use `control = list(segments = "random")`
  for random segments, with `seed` to reproduce a draw.
* Tied residual energies share quantile weights. If too few distinct
  segments are available, training uses the pooled start and records the
  reason. A zero EM tolerance now uses the full iteration budget.

# BCIFeatR 0.3.6

* MSVAR fits each class from two starting points. One uses the power of
  whitened VAR residuals. The other aligns states from random segments by
  innovation variance. Both pool weighted observations within each class
  and preserve trial boundaries. The higher training likelihood wins.
  `model$diagnostics` reports both likelihoods, the selected start, iteration
  count and effective state occupancies. Refit models to use the new starts.
* Per-trial RMS normalization remains the default. Set
  `normalization = "training"` to learn channel scales across training trials
  and preserve relative power at prediction. Both options center each trial.
* The MSVAR forward recursion retains log probabilities across observations.
  Smoothing handles unreachable states, conditional initialization starts
  at p + 1, and transitions are between adjacent samples for all lag orders.
* Corrected fixed-parameter updates, stability checks, segment initialization
  and VAR likelihoods for regularized innovation covariances.

# BCIFeatR 0.3.5

Refit the feature extractor and downstream classifier together when upgrading.
Older manifold filters use incompatible coordinates and require refitting.

* OAS, Ledoit-Wolf and SPD operations use scale-relative thresholds.
  Log and exponential maps now share whitened coordinates. The iterative
  affine-invariant mean has a separate convergence tolerance and step control.
* Tangent filtering now uses a consistent coordinate order, off-diagonal
  weights and an orthogonal FGDA projection. Variable selection applies
  Benjamini-Hochberg correction to the original coordinates. A fallback to
  all coordinates is recorded separately from statistical discoveries.
* The default Riemannian features now use the fitted reference and log map.
  The earlier covariance representation remains available with
  `representation = "covariance"`. Jitter is off by default.
* The test transform infers the trained method and checks channel order,
  feature width and tolerance. Training validates covariance caches against
  the actual fold by default and excludes them from saved metadata.
* CSP excludes directions with zero pooled variance. FBCSSP now honors both
  stage counts and handles unequal band ranks. Filter-bank interfaces agree
  on sample variance. Single-feature outputs keep one row per trial.
* MIBIF treats class labels as categories. Fisher projection and PCA reuse
  training coordinates. Band power now handles a single channel and tiny
  positive powers. Hjorth and SimAM adapt to the input scale.
* VAR estimates innovations directly from residuals. MSVAR uses the same
  per-trial normalization for initialization, fitting and scoring, omits
  globally flat channels and evaluates Gaussian emissions in log space.
  Conditional regime occupancy excludes the lag-only samples.
* Added regression tests and a leave-one-session-out vignette example.
  Compared 0.3.4 and 0.3.5 on Zhou2016 and BNCI2014-004.

# BCIFeatR 0.3.4

Robustness fix from real-data testing (zhou2016, BNCI2014-004).

* The MSVAR EM no longer crashes on degenerate / low-dimensional inputs. When a
  regime collapses (zero responsibility) the M-step previously divided by zero,
  producing `NaN` sufficient statistics that aborted `kmeans()`/`svd()` with
  "infinite or missing values in 'x'" — this hit `CSP -> MSVAR` on the
  3-channel BNCI2014-004 data (7/9 subjects). The M-step now floors the
  responsibility totals, sanitizes non-finite statistics, falls back to a benign
  `A = 0, Q = I` update for empty regimes, keeps cluster-seed covariances SPD,
  and guards the k-means seeding. MSVAR now runs on every subject (it degrades
  gracefully to chance on data with no usable regime dynamics rather than
  erroring). Well-conditioned fits are numerically unchanged.

# BCIFeatR 0.3.3

Documentation and release-hygiene polish (no code-behavior changes).

* Added a `vignette("mi-decoding")` — an end-to-end, simulated motor-imagery
  decoding walkthrough (feature families, classifiers, preprocessing/SimAM,
  MCCA fusion, cross-session input).
* Added runnable `@examples` to many more exported functions (now covers the
  primary entry points, classifiers, covariance/Riemannian utilities, CSP,
  ATM, ACM, and band-pass helpers).
* `inst/CITATION` now derives the version from the package metadata instead of
  hardcoding it.
* snake_case aliases (`feat_ex_train`, `lw_covariance`, `compute_acm`, ...) are
  now direct bindings to their camelCase counterparts, so argument defaults can
  never drift between the two names.
* DESCRIPTION gains `Language: en-US`; README shows the `print()` methods.

# BCIFeatR 0.3.2

Correctness release from a second deep review.

## Bug fixes

* **FBCSP / FBCSSP now band-pass each trial per band at feature-extraction
  time.** Previously the per-band spatial filters (learned on band-passed data)
  were applied to the *broadband* trial, discarding band selectivity; on a weak
  narrow-band signal with strong out-of-band nuisance this collapsed accuracy to
  chance (~0.54 vs ~0.85 once fixed). Note: FBCSP/FBCSSP feature *values* change
  (to the correct ones).
* **`mibif()` no longer silently mis-selects features on balanced designs.**
  With equal rows per session the class vector collapsed to a matrix, which
  `infotheo::discretize()` mis-shaped, zeroing every mutual information and
  returning arbitrary (first) features. Fixed the row-label expansion.
* `pca()` and `fisher()` no longer crash on a constant/zero-variance column
  (e.g. sparse ATM features); the scale is floored as in `logvar_pca`.
* `msvar_train()` validates `M >= 2` and requires at least two trials per class,
  with clear messages instead of cryptic dimension/k-means errors.
* `freqBandSelect()` no longer crashes on single-channel input.

# BCIFeatR 0.3.1

Polish release from an internal improvement review (bug fixes, performance,
consistency, and packaging). No backward-incompatible changes.

## Bug fixes

* `FBCSP` / `FBCSSP` no longer error when a `channels` subset is supplied; the
  subset is now applied consistently at train and test time.
* `mdm_predict()` measures distance with the same geometry used to build the
  class means (Frobenius for `euclid`, log-Euclidean for `logeuclid`,
  affine-invariant for `riemann`), so the nearest-mean rule is coherent for
  every metric (previously the distance was always affine-invariant).
* The `Riemannian` tie-breaking jitter is now batch-invariant: a trial yields
  the same features whether transformed alone or within a larger batch.
* `logvar_pca` no longer crashes on a constant/dead channel.
* `mdm_train(cov_type = "cov")` errors clearly on rank-deficient (p >= n) trials
  instead of producing silent garbage; use `oas`/`lw` shrinkage instead.
* SimAM's `robust` variant is auto-scaled to the data (consistent MAD), so its
  default no longer collapses the signal; `lambda` is a scale-invariant relative
  bandwidth.
* The vendored MSVAR Viterbi decode now runs in log space (no underflow on long
  trials); an uninitialized `LLflag` in the EM loop was fixed.

## New

* S3 `predict()` and `print()` methods for `mdm`, `msvar`, and `mcca` objects
  (e.g. `predict(model, x)`, `predict(model, x, type = "distance"/"loglik")`).
* Runnable `@examples` on the primary entry points; an `inst/CITATION`; a
  `NEWS.md`; and a GitHub Actions R-CMD-check workflow.

## Performance

* ATM time-binning vectorized (~68x faster).
* CSP class-mean covariances cached across one-vs-one pairs (~`nclass - 1`x,
  multiplied per band in FBCSP).
* `logvar_transform()` uses the vectorized column-variance helper (~4x faster).
* `mdm_predict()` precomputes per-class quantities once instead of per trial.

# BCIFeatR 0.3.0

## New features

* New dispatcher feature methods in `featEx4Train()` / `featEx4Test()`:
  `bandpower` (per-channel log/relative band power), `Hjorth`
  (activity/mobility/complexity), `MVAR` (vector-autoregression coefficients),
  and `MSVAR` (per-class Markov-switching VAR log-likelihood).
* New classifiers `mdm_train()` / `mdm_predict()` (Riemannian Minimum Distance
  to Mean) and `msvar_train()` / `msvar_predict()` (generative Markov-switching
  VAR).
* New multi-view fusion `mcca_train()` / `mcca_transform()` (regularized SUMCOR
  multiset CCA) and parameter-free `simAM()` attention (also via `params$simam`).
* New `fit_var()` and `splitTimeRange()`; `freqBandSelect()` is now functional.

## Other

* Removed the unused `geigen` dependency (hard deps are `stats` + `gsignal`).
