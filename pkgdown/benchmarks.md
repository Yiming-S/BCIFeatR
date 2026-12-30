# Cross-session benchmarks

We tested the BCIFeatR {{version}} defaults on left versus right hand motor imagery in Zhou2016 and BNCI2014-004. Each of the 20 methods used the same 21 train/test splits and made 3,440 predictions on held-out trials.

<div id="benchmark-results" data-summary="benchmarks/summary.csv"></div>

<div id="benchmark-fallback">

Values are means ± sample SD across participants. Times cover training and batch prediction in seconds per fold. Bold marks the highest accuracy and shortest time in each dataset.

<!-- benchmark table -->

</div>

## How to read the results

**Accuracy** is the percentage of trials classified correctly. **Balanced accuracy** gives equal weight to the two class recalls. We computed each score per fold, averaged folds within a participant, then averaged participants equally. The sample standard deviation measures differences between participants. Each method ran once per fold.

**Time** is elapsed wall time on an Apple M3 Ultra with four independent folds running in parallel. Training includes method-specific filtering, feature extraction and model fitting. Prediction includes the test transform and classification of the entire held-out set. Total time sums these two measurements within each fold. Loading and common preprocessing are excluded.

## Session splits

| Dataset | Participants | Channels | Training and testing | Test trials |
|:--|--:|--:|:--|--:|
| Zhou2016 | 4 | 14 | Train on two sessions and test on the third, rotating through all three | 1,199 |
| BNCI2014-004 | 9 | 3 | Train on sessions 1–3 and test on sessions 4–5 together | 2,241 |

For each participant, every model was fitted using only that participant's training sessions. We used these same datasets to select the new `RW_FBCSP` defaults, so the comparison describes performance on these specific splits.

## Settings

All 16 [feature methods](ALGORITHM_SELECTION_GUIDE.html) used the same shrinkage LDA classifier. MSVAR + LDA uses class log likelihoods as features. Direct MSVAR predicts by maximum likelihood. CSP + MSVAR learns spatial filters and component scales on the training trials. MDM and MF classify by covariance distances.

We used the package defaults for every optional argument. Where required, we supplied the sampling rate (250 Hz), four bands (8–12, 12–16, 16–24 and 24–30 Hz for FBCSP, FBCSSP and bandpower), and the PCA component count (6 for Zhou and 3 for BNCI).

**RW_FBCSP** received only the sampling rate. Its defaults use the same four bands, third-order filtering, two components per band and equal weights within each class. The [0.4.0 benchmark](https://github.com/Yiming-S/BCIFeatR/tree/main/benchmarks/defaults-0.4.0) used three bands including 30–45 Hz, sixth-order filtering and up to four components per band. The [selection guide](ALGORITHM_SELECTION_GUIDE.html#reproduce-the-previous-settings) shows how to reproduce those settings.

With the new settings, mean `RW_FBCSP` accuracy rose from 81.96% to 87.19% on Zhou2016 and from 73.50% to 76.50% on BNCI2014-004. Accuracy increased for 10 of the 13 participants and decreased for three.

[Read the protocol and run the benchmark](https://github.com/Yiming-S/BCIFeatR/tree/main/benchmarks/defaults-{{version}}) · [View the full table on GitHub](https://github.com/Yiming-S/BCIFeatR#real-data-validation)
