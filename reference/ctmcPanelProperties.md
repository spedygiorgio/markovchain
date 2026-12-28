# Confidence intervals for properties of a continuous time chain fitted to panel data

Gives standard errors and confidence intervals for functions of the
generator estimated by [`ctmcFitPanel()`](ctmcFitPanel.md), such as the
mean time to absorption, the stationary distribution or the absorption
probabilities, by the delta method or by a bootstrap over subjects.

## Usage

``` r
ctmcPanelProperties(
  fit,
  statistics = "meanAbsorptionTime",
  method = c("delta", "bootstrap"),
  level = 0.95,
  data = NULL,
  nboot = 200L,
  seed = NULL,
  transform = "identity"
)
```

## Arguments

- fit:

  An object returned by [`ctmcFitPanel()`](ctmcFitPanel.md).

- statistics:

  Either a character vector of built-in statistics, among
  `"steadyStates"`, `"meanAbsorptionTime"` and
  `"absorptionProbabilities"` (the default is `"meanAbsorptionTime"`),
  or a named list mixing those names and functions that take a `ctmc`
  object and return numbers, as in
  [`deltaMethodProperties()`](deltaMethodProperties.md).

- method:

  `"delta"` (the default) or `"bootstrap"`.

- level:

  The confidence level.

- data:

  For `method = "bootstrap"`, the observations the chain was fitted to,
  in the form given to [`ctmcFitPanel()`](ctmcFitPanel.md).

- nboot:

  Number of bootstrap replicates (at least 2).

- seed:

  An optional whole number. When given, the replicates are drawn after
  `set.seed(seed)` and the caller's random number stream is left
  untouched.

- transform:

  `"identity"`, `"log"` or `"logit"`, once or for each component,
  applied to the Wald intervals of `method = "delta"` as in
  [`deltaMethodProperties()`](deltaMethodProperties.md). The bootstrap
  intervals are percentile intervals and ignore it.

## Value

An object of class `ctmcPanelProperties`, a list with the `estimate` of
every statistic, its standard error `se` and the matrix of confidence
limits `ci`, the `method` and `level`, and the fitted `chain`. With
`method = "delta"` it also has the covariance matrix `vcov` of the
statistics and their `jacobian` with respect to the free rates (named
`"from->to"`). With `method = "bootstrap"` it has the matrix of
`replicates` (one row per replicate, `NA` when omitted), the number of
replicates `failures` in which each statistic could not be computed and
the number `unconverged` of refits whose EM algorithm stopped before
converging, which are omitted, and the number `closed` of the other
refits with a state that the model lets the chain leave but whose rates
were all estimated at zero.

## Details

`method = "delta"` propagates the covariance matrix of the rates
returned by [`ctmcFitPanel()`](ctmcFitPanel.md) (`fit$vcov`, from the
Hessian of the log likelihood) to the statistics through their Jacobian,
computed with the closed formulas of
[`markovSensitivity()`](markovSensitivity.md) for the built-in
statistics and by central differences for functions. It is fast and
deterministic, but it is a large sample approximation. The normal
approximation fails for a rate on the boundary of the parameter space
(see [`ctmcFitPanel()`](ctmcFitPanel.md)). A transition that is allowed
but was estimated at zero is not known to be impossible: such rates are
held fixed at their estimates, with a warning, so the intervals ignore
their uncertainty and can be too narrow.

`method = "bootstrap"` resamples the subjects with replacement, refits
the model of `fit` (same states, allowed transitions and `deathExact`)
to each sample, starting the EM algorithm from the estimate, with the
rates close to zero raised a little so that they can move, and tolerance
`max(tol, 1e-8)`, and takes the standard deviation and the percentiles
of the statistics over the replicates. A refit that fails or does not
converge is omitted and counted, with a warning when they are more than
5%. When every rate of leaving a state is estimated at zero, the state
is absorbing in that refit, and a time to absorption would count the
time to it. The statistics that depend on this are omitted, with a
warning; the others, such as a transition probability, are kept. The
bootstrap needs a few seconds per hundred replicates for a few hundred
subjects, but it does not rely on the normal approximation. The
intervals of the two methods should be close when the sample is large.
When they are not, neither is safe: the sample is small for the model or
a rate is close to zero, where the bootstrap can fail too.

## See also

[`ctmcFitPanel()`](ctmcFitPanel.md),
[`deltaMethodProperties()`](deltaMethodProperties.md) and
[`bootstrapProperties()`](bootstrapProperties.md) for exactly observed
paths, [`markovSensitivity()`](markovSensitivity.md).

Other continuous time Markov chains:
[`ExpectedTime()`](ExpectedTime.md), [`ctmcAnalysis`](ctmcAnalysis.md),
[`ctmcFit()`](ctmcFit.md), [`ctmcFitPanel()`](ctmcFitPanel.md),
[`freq2Generator()`](freq2Generator.md),
[`generatorToTransitionMatrix()`](generatorToTransitionMatrix.md),
[`impreciseProbabilityatT()`](impreciseProbabilityatT.md),
[`is.CTMCergodic()`](is.CTMCergodic.md),
[`is.CTMCirreducible()`](is.CTMCirreducible.md),
[`is.TimeReversible()`](is.TimeReversible.md),
[`occupationTime()`](occupationTime.md),
[`probabilityatT()`](probabilityatT.md), [`rctmc()`](rctmc.md),
[`transition2Generator()`](transition2Generator.md)

## Examples

``` r
Q <- matrix(c(-0.3, 0.2, 0.1,
               0.1, -0.4, 0.3,
               0,    0,   0), 3, byrow = TRUE,
            dimnames = list(c("healthy", "ill", "dead"), c("healthy", "ill", "dead")))
set.seed(1)
visits <- do.call(rbind, lapply(1:100, function(id) {
  times <- cumsum(c(0, runif(5, 0.5, 2)))
  state <- character(length(times))
  state[1] <- "healthy"
  for (k in seq_along(times)[-1]) {
    P <- expm::expm(Q * (times[k] - times[k - 1]))
    state[k] <- sample(colnames(Q), 1, prob = P[state[k - 1], ])
  }
  data.frame(subject = id, time = times, state = state)
}))
fit <- ctmcFitPanel(visits, states = colnames(Q), allowed = Q > 0)
ctmcPanelProperties(fit)
#> Delta method intervals for a continuous time Markov chain fitted to panel data (3 states)
#> 
#>                            estimate     se  2.5% 97.5%
#> meanAbsorptionTime.healthy    7.680 0.9299 5.857 9.503
#> meanAbsorptionTime.ill        5.487 1.1640 3.205 7.768
#> 
#> Wald 95% intervals.
ctmcPanelProperties(fit, "meanAbsorptionTime", method = "bootstrap",
                    data = visits, nboot = 20, seed = 1)
#> Bootstrap (subjects) intervals for a continuous time Markov chain fitted to panel data (3 states)
#> 
#>                            estimate     se  2.5% 97.5%
#> meanAbsorptionTime.healthy    7.680 0.8584 6.986 9.520
#> meanAbsorptionTime.ill        5.487 0.9711 4.245 7.128
#> 
#> Percentile 95% intervals.
```
