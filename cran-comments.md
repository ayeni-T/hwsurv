## Submission

This is a new submission.

## Test environments

* local Windows 11 x64, R 4.6.2 (R CMD check --as-cran)
* local Linux (Ubuntu), R 4.3.3
* win-builder, R-devel (2026-12-14 r91093 ucrt)

## R CMD check results

Local Windows (R 4.6.2): 0 errors | 0 warnings | 0 notes

win-builder (R-devel): 0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  New submission.
  Possibly misspelled words in DESCRIPTION: Gompertz, HWW, Holm, Scheffe.
  These are spelled correctly: Gompertz, Holm and Scheffe are the names of
  statisticians (the Gompertz distribution, Holm's step-down procedure and
  Scheffe's simultaneous bands), and HWW is the abbreviation of the
  hazard-weighted Weibull model, defined in the first sentence of the
  Description field.

## Notes for the reviewer

* The suggested package 'flexsurv' is used only for the generalized F baseline
  in tv_reg() and is checked with requireNamespace().
* Examples that refit models over grids or baselines are wrapped in \donttest{}
  because they take more than 5 seconds; all of them pass with --run-donttest.
