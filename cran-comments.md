## Submission

This is an update of markovchain 1.2.1 (published on 2026-11-22), version
1.2.3. Version 1.2.2 was never submitted; its changes are included here.
Sorry for the short interval since the last release. This update:

* fixes the check failure on R builds without long double (the "noLD" check)
  reported by Prof. Ripley: the test of `verifyMarkovProperty(method =
  "simulation")` compared with `expect_identical()` a sum computed in R in
  `double` precision with the same sum accumulated in `long double` in the C++
  code; it now uses `expect_equal()` with tolerance `1e-12` when
  `capabilities("long.double")` is `FALSE`. Normal builds are unaffected;
* fixes `verifyMarkovProperty()`, whose counts of the triples of consecutive
  states had the first and third dimensions exchanged. The statistic, the
  degrees of freedom and the p-values of `method = "G"` and `"Pearson"` are not
  affected; the returned `observed`, `expected` and `transitionMatrix`, and the
  p-values of `method = "simulation"` for chains that are not reversible, are;
* collates the R sources explicitly, so that the S4 methods on the class
  `markovchain` are defined after the class and no message is printed while the
  package is loaded;
* exports the method `sort()` for `markovchain` objects, which was documented
  but could only be called as `markovchain:::sort()`.

No existing exported function, signature or default has changed. The changes
are listed in NEWS.md.

## Test environments

TO DO before submitting, to be filled in with the results of the final check of
1.2.3 (the results of 1.2.1 do not apply to this version):

* local check (`devtools::check(args = "--as-cran")`)
* GitHub Actions: ubuntu-latest, windows-latest, macos-latest
* win-builder (R-devel)
* a build with `--disable-long-double`, for the noLD fix

## R CMD check results

TO DO: results of the check of 1.2.3. For 1.2.1 they were 0 errors | 0 warnings
| 2 notes, which are expected to be the same:

* checking installed package size ... NOTE
  the size of libs is due to the compiled C++ code (Rcpp, RcppArmadillo,
  RcppParallel), almost all of it debugging information: the shared library
  is about 1.1Mb once stripped.

* checking for GNU extensions in Makefiles ... NOTE
  GNU make is a SystemRequirements.

## Reverse dependencies

TO DO: run revdepcheck before submitting.
