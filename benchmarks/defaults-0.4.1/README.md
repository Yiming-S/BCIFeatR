# Cross-session motor imagery with BCIFeatR 0.4.1

[Compare the methods](https://yiming-s.github.io/BCIFeatR/benchmarks.html) · [Download the summary](summary.csv) · [View the package source used for this run](https://github.com/Yiming-S/BCIFeatR/tree/c7f554186bc8c6f1ec648b7b78f965671cf5cadb)

We compared 16 feature extractors and four classifiers on left versus right hand imagery. Every participant had a separate model for every held-out split. Each of the 20 methods was trained from scratch on 21 splits. The same participants and sessions informed the choice of the new RW_FBCSP defaults. The results describe these splits. The [previous comparison](../defaults-0.4.0/) used the same preprocessing, splits, classifier and timing protocol.

## Data and session boundaries

| Dataset | Participants | Training | Testing | Test trials per method |
|:--|--:|:--|:--|--:|
| [Zhou2016](https://moabb.neurotechx.com/docs/generated/moabb.datasets.Zhou2016.html) | 4 | Two sessions | The remaining session, rotating three times | 1,199 |
| [BNCI2014-004](https://moabb.neurotechx.com/docs/generated/moabb.datasets.BNCI2014_004.html) | 9 | Sessions 1–3 | Sessions 4–5 together | 2,241 |

Both datasets were sampled at 250 Hz. We used a fifth-order Butterworth bandpass with forward and backward filtering within each session. The common preprocessing follows the earlier BCIFeatR benchmark.

- **Zhou2016** used the MOABB 1.2.0 BIDS derivative. We joined both EDF runs in each session, filtered 14 EEG channels at 8–35 Hz and retained the two hand labels. Each epoch contains 1,250 samples. To match the earlier extraction exactly, the first R index within a run is `round(onset_seconds * 250) + 250`. Session numbers in the results start at 1 and correspond to BIDS folders `ses-0` through `ses-2`.
- **BNCI2014-004** used the MATLAB training and evaluation files for BCI Competition IV dataset 2b. We retained C3, Cz and C4, filtered at 8–32 Hz, excluded trials flagged as artifacts and took 1,125 samples starting at `trial + 750` (3–7.5 s from trial onset).

## Defaults and required inputs

[run.R](run.R) calls `feat_ex_train()` and `feat_ex_test()` for each of the 16 feature methods. All share the [same LDA](../realdata_bench.R) with training-set standardization, Ledoit–Wolf covariance shrinkage and empirical class priors. The four direct classifiers receive the same preprocessed trials. We supplied only the inputs required by each interface.

| Method | Inputs in addition to trials and training labels |
|:--|:--|
| logvar_pca | `ncomps = min(6, n_channels)`, giving 6 on Zhou and 3 on BNCI |
| FBCSP, FBCSSP, bandpower | 250 Hz and bands of 8–12, 12–16, 16–24 and 24–30 Hz |
| FB_TS, TWSB, RW_FBCSP | 250 Hz |
| All others | No additional settings |

- **RW_FBCSP** received only `fs = 250`. The fitted objects used equal trial weights, third-order filtering and two components in each of the four bands listed above. This gives eight features for both datasets. [The shared runner](../defaults/run.R) checks the fitted parameters against the [release settings](../defaults/settings.R) after timing. To use sixth-order filtering, add `order = 6L`. To reproduce 0.4.0, also set `frequency_bands = list(c(8, 13), c(13, 30), c(30, 45))` and `ncomps = 4L`.
- **FB_TS** used one full trial window and four bands. **TWSB** also considered both half windows, ranking the 12 blocks on five inner training folds and selecting six.
- **MSVAR** uses the two class log likelihoods as features for LDA. **MSVAR_direct** selects the class with the highest log likelihood. Both scale each trial separately. **CSP_MSVAR** learns spatial filters and component scales across training trials. All three use deterministic initialization, two regimes, order one and at most ten EM iterations.
- **MDM** used the Riemannian distance. **MF** used eleven power means per class. Both used OAS covariance estimates.

## Metrics and timing

Each fold contributes its fraction of correct predictions (`accuracy`) and the mean recall of the two classes (`BA`). We first averaged the folds for each participant, then took the unweighted mean and sample standard deviation across participants (4 or 9). The same aggregation applies to all timing fields. Scores in the CSV are fractions. Multiply by 100 to obtain the table values. The rows use `zhou` and `bnci` for the two datasets.

We measured elapsed seconds with `Sys.time()` once per method and split. Training (`train_s`) includes method-specific filtering, feature extraction, internal selection and fitting. Prediction (`test_s`) covers the full test batch including transforms. We summed the two times within each fold (`total_s`) before computing the standard deviation. Loading, common preprocessing, an explicit garbage collection before each fit, scoring and saving are excluded. Timing differences reflect the machine, data sizes and concurrent work. The SD measures variation across participants. Each fold has one timing observation per method.

The run used R 4.4.2 on macOS 27.2.1 (Apple M3 Ultra, 96 GiB), with four independent worker processes and the thread limits below. We shuffled method order within each split using a fixed seed derived from its position in the sorted file list.

## Reproduce the comparison

Use a checkout containing these scripts and the package commit shown below. Install R packages `gsignal` (0.3-7), `edfReader` (1.2.1) and `R.matlab` (3.7.0). Set `ZHOU_DIR` to the directory with `sub-1` through `sub-4`, and `BNCI_DIR` to the directory containing `B01T.mat`, `B01E.mat` through `B09E.mat`. Keep the raw recordings outside the repository.

From the repository root on macOS or Linux, run the following commands. Use `BCI_WORKERS=1` on systems without fork support.

```sh
set -e
b=benchmarks/defaults-0.4.1
prep=benchmarks/defaults-0.4.0
work=$(mktemp -d)
mkdir "$work/src" "$work/lib" "$work/cache" "$work/raw" "$work/results"
git archive c7f554186bc8c6f1ec648b7b78f965671cf5cadb | tar -xf - -C "$work/src"
R CMD INSTALL -l "$work/lib" "$work/src"

export BCI_WORKERS=4 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla "$prep/prepare.R" "$prep/loaders.R" "$ZHOU_DIR" "$BNCI_DIR" "$work/cache"
Rscript --vanilla "$b/run.R" "$work/lib" "$work/cache" "$work/raw"
Rscript --vanilla "$b/summarize.R" "$work/cache" "$work/raw" "$work/results"
python3 -B "$b/verify.py" "$work/results"
```

We rebuilt all 21 splits from the recordings with the [loader](../defaults-0.4.0/loaders.R) and [preparation checks](../defaults-0.4.0/prepare.R) used to verify 0.4.0. We then independently loaded the same recordings with the original 0.4.0 reader. All 80,723,625 signal values across the splits matched exactly, as did the labels, channels and trial order. The preparation step also checks the shapes and rejects duplicate trials within each split. To resume an interrupted run, reuse the same working directory only with unchanged data, package and settings.

[summarize.R](summarize.R) checks the saved predictions against the held-out labels, validates the fitted model diagnostics and writes `folds.csv`, `subjects.csv` and `summary.csv`. [verify.py](verify.py) uses only Python's standard library to recompute both scores from the 420 confusion matrices, check the split sizes, and verify all five means and SDs. The public table contains dataset-level summaries. The scripts keep trial data and intermediate results in the working directory.
