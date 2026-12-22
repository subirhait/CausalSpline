## Update from 0.1.0 to 0.2.0

This update corrects errors in the estimators and diagnostics. The main
change is that `method = "dr"` averaged two estimates and was not doubly
robust. It now uses an augmented pseudo-outcome regression (Kennedy et al.,
2017). Results can differ from 0.1.0. All changes are listed in NEWS.md.

The package URL and BugReports fields have changed because the GitHub account
was renamed.

## Test environments

* Windows 11 (local), R 4.6.0
* win-builder, R-devel (2026-12-21 r91136 ucrt)
* win-builder, R-release
* GitHub Actions: macOS, Windows and Ubuntu (release); Ubuntu (devel, oldrel-1)

## R CMD check results

0 errors | 0 warnings | 1 note

* Possibly misspelled words in DESCRIPTION: "et", "al". These are part of the
  citation "Kennedy et al. (2017)" and are spelled correctly.

## Reverse dependencies

There are no reverse dependencies on CRAN.
