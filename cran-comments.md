## Submission summary

BCIFeatR is a feature-extraction toolkit for EEG-based brain-computer interfaces
(CSP, filter banks, weighted spatial filters, tangent space, time and band
selection, band power, Hjorth and VAR features, MDM, MF and MSVAR classifiers,
MCCA fusion and SimAM attention).

## Test environments

* Local check of BCIFeatR 0.4.1 on macOS 27.2.1, arm64, R 4.4.2.

## R CMD check results

0 errors | 0 warnings | 0 notes

* `R CMD check BCIFeatR_0.4.1.tar.gz` completed with status OK, including
  1,308 passing test assertions, examples and vignette rebuilding.

## Downstream dependencies

Reverse dependencies were not checked in this local run.

## Notes

* Runtime dependencies are `stats` and `gsignal`; `infotheo`, `knitr`,
  `rmarkdown`, and `testthat` are Suggests (all uses are guarded).
* The Markov-switching VAR engine is adapted from the authors' `msvar`
  implementation; the method reference (Degras, Ting & Ombao, 2022) is cited in
  `inst/CITATION` and the relevant help pages.
