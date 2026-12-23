## Submission

hbal 1.3.1, an update to hbal 1.3.0, which is currently on CRAN.

## Reason for this submission

Bug fixes; no new functions and no change of defaults.

* att(dr = FALSE) with the default method reported a standard error that
  changed when a constant was added to the outcome. It was reported by a user
  and is now the heteroskedasticity-robust (HC0) standard error of the weighted
  difference in means.
* hbal(exclude = ) compared the names supplied with internal names, so it could
  do nothing or remove the wrong interactions. Results of calls that use this
  argument can change.
* hbal(expand.degree = 3) could assign penalties to the wrong group of terms
  when a term was dropped for collinearity after the expansion.
* Some covariate labels in the output of hbal() were wrong or empty.
* att(method = "elnet") stopped with an error when there was one covariate, and
  its p-value was wrong when the estimate was negative.
* The compiled code now calls R_forceSymbols(dll, TRUE), in response to the
  NOTE on native routine registration on r-devel-linux-x86_64-fedora-clang.
* The help page ?hbal no longer prints its description twice, and the
  Description field now says that series expansion and cross-validation are
  options rather than defaults.

## Test environments

* local: macOS (aarch64), R 4.5.3, 'estimatr' 2.1.0 (the current CRAN version);
  the test suite was also run with 'estimatr' 1.0.6
* GitHub Actions: ubuntu-latest (R-devel, R-release, R-oldrel-1),
  windows-latest (R-release), macOS-latest (R-release)
* win-builder (R-devel): TODO

## R CMD check results

0 errors | 0 warnings | 0 notes on win-builder and GitHub Actions.

The local check gives one note, "unable to verify current time", which comes from
that machine and not from the package.

## Reverse dependencies

None. tools::package_dependencies("hbal", reverse = TRUE) returns character(0).

## Bundled data

Unchanged from 1.3.0. Both datasets are released under CC0 1.0; their sources
and licenses are documented in ?lalonde and ?contenderJudges.
