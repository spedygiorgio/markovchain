## Submission

DRAFT for the release of 1.3.0.

This is an update of markovchain 1.2.3 (published on 2026-11-29), whose CRAN
checks are all OK, including the noLD issue fixed in that version. This update
mostly adds functionality, much of it for continuous time Markov chains, and
was in large part contributed by Mauricio Ricardo Delgado Quintero (added as
`ctb`). In summary:

* new functions for continuous time chains: occupation times (also discounted
  and over an infinite horizon), absorption times, probabilities and rewards,
  birth-death processes with closed-form steady states, chains built from
  events (`ctmcFromEvents()`, `dtmcFromEvents()`), uniformization in
  `probabilityatT()`, `is.CTMCergodic()`;
* maximum likelihood estimation from panel data (`ctmcFitPanel()`), with
  standard errors and intervals for functions of the fit
  (`ctmcPanelProperties()`), and `ctmc` methods for functions that only existed
  for discrete time chains (classes, hitting probabilities, first passage and
  recurrence times, Kemeny's constant, spectral gap);
* phase-type distributions (`phaseType()`, `fitPhaseType()`), quasi-stationary
  distributions, delta method and bootstrap standard errors and confidence
  intervals for properties of estimated chains, sensitivity and elasticity of
  the stationary distribution;
* textbook models: bounded random walks, binomial thinning chains, chains
  embedded in M/G/1/K and GI/M/1/K queues, finite and infinite horizon Markov
  decision processes (the last two marked experimental);
* `freq2Generator()` computes the Kreinin-Sidelnikova regularizations
  internally and no longer needs the suggested package 'ctmcd' (kept in
  Suggests for the tests that compare the two);
* parts of the code rewritten in C++ or vectorized, with unchanged results;
* two new vignettes: a guided tour of the functions for continuous time chains
  and a set of worked examples checked against the literature.

Bug fixes: `steadyStates()` on a `ctmc` returns a real matrix (it returned a
complex one with zero imaginary parts); `is.CTMCirreducible()` works for
generators given by columns; the default estimate of `freq2Generator()`
(`method = "QO"`) no longer sets the smallest off-diagonal rate of each row to
zero, a bug of 'ctmcd' 1.4.4, so its results can differ from earlier versions;
`impreciseProbabilityatT(useRCpp = FALSE)` no longer ignores its argument `i`.

No exported function has been removed and no existing argument or default has
changed; `bootstrapProperties()`, `ctmcFit()` and `probabilityatT()` have new
arguments at the end. The changes
are listed in NEWS.md.

## Test environments

TO DO before submitting, to be filled in with the results of the final check of
the new version (the results of 1.2.3 do not apply to it):

* local check (`devtools::check(args = "--as-cran")`)
* GitHub Actions: ubuntu-latest (release, devel, 4.4), windows-latest
  (release, devel), macos-latest
* win-builder (R-devel)
* a build with `--disable-long-double`, to confirm the noLD fix of 1.2.3

## R CMD check results

TO DO: results of the check of the new version. For 1.2.1 they were 0 errors |
0 warnings | 2 notes, which are expected to be the same:

* checking installed package size ... NOTE
  the size of libs is due to the compiled C++ code (Rcpp, RcppArmadillo,
  RcppParallel), almost all of it debugging information: the shared library
  is about 1.1Mb once stripped.

* checking for GNU extensions in Makefiles ... NOTE
  GNU make is a SystemRequirements.

## Reverse dependencies

TO DO: run revdepcheck before submitting. Reverse imports on CRAN: dtms, HVT,
modesto; reverse suggests: aqp, CADF, lifecontingencies.
