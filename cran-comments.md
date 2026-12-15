## Submission

This is a new submission.

## Test environments

* local Linux (Ubuntu), R 4.3.3
* local Windows 11, R 4.4.3 (to be run by the maintainer)
* win-builder, R-devel (to be run by the maintainer)

## R CMD check results

0 errors | 0 warnings | 1 note

* New submission.

## Notes for the reviewer

* The suggested package 'flexsurv' is used only for the generalized F baseline in tv_reg() and is checked with requireNamespace().
* Examples that refit models over grids or baselines are wrapped in \donttest{} because they take more than 5 seconds.
