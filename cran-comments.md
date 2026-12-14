# CRAN comments for oalasso 1.0.1

## Purpose of this release

This release fixes the test failure reported under "Additional issues"
(BLIS) on the CRAN check results page. Only one test and the version
metadata changed. The package code and its results are the same as in
1.0.0.

The failing test compared the weighted absolute mean difference (wAMD)
path of `oal()` with an independent reimplementation inside the test
suite, using a relative tolerance of 1e-8. 'glmnet' stops at its default
convergence threshold (`thresh = 1e-7`), so the two implementations can
differ by more than 1e-8 when their inputs differ only by floating-point
rounding. Under BLIS, an alternative implementation of the basic linear
algebra subprograms (BLAS), the wAMD at one grid point differed by about
4e-8.

I reproduced a difference of the same size (4.8e-8) on my machine by
perturbing the outcome-model coefficients by a relative 1e-15. The
difference shrank to 2.3e-11 when I tightened `thresh` to 1e-14.

The test now uses a relative tolerance of 1e-6. Omitting either factor of
the penalty-scale constant shifts the wAMD by 1e-3 or more at seven or
more of the nine grid points of the test data, so the test still detects
the errors it was written to detect.

## Test environments

* local: Windows 11 x64, R 4.6.2
* local: Windows 11 x64, R 4.4.2, with 'glmnet' 5.2 and with 'glmnet' 4.1-9
* GitHub Actions: ubuntu-latest (R devel, release, oldrel-1),
  windows-latest (R release), macos-latest (R release)
* win-builder: R Under development (unstable) (2026-12-12 r91071 ucrt)
* win-builder: R version 4.6.2 (2026-10-29 ucrt)

## R CMD check results

Local (R 4.6.2), GitHub Actions and win-builder (R-devel and R-release):
0 errors | 0 warnings | 0 notes.

Local (R 4.4.2): 0 errors | 0 warnings | 1 note. The note is "unable to
verify current time", a known local-clock check artifact that is
unrelated to the package.

## Reverse dependencies

There are no reverse dependencies on CRAN.
