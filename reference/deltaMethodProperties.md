# Delta method confidence intervals for properties of an estimated chain

Estimates a discrete or continuous time Markov chain from data by
maximum likelihood and gives asymptotic (delta method) standard errors,
covariances and Wald confidence intervals for smooth functions of it:
the stationary distribution, the mean absorption times, the absorption
probabilities, Kemeny's constant, the entropy rate, or any function of
the chain. It is the fast, asymptotic counterpart of
[`bootstrapProperties()`](bootstrapProperties.md), and also covers
continuous time chains.

## Usage

``` r
deltaMethodProperties(
  data,
  statistics = "steadyStates",
  model = c("dtmc", "ctmc"),
  level = 0.95,
  possibleStates = character(),
  absorbing = character(),
  structuralZeros = NULL,
  jacobianMethod = c("auto", "analytic", "numeric"),
  transform = "identity"
)
```

## Arguments

- data:

  For `model = "dtmc"`: an observed sequence, a list of independent
  sequences, or a square matrix of transition counts with the states as
  row and column names. For `model = "ctmc"`: one trajectory as in
  [`ctmcFit()`](ctmcFit.md), `list(states, times)` (the states visited
  and the times at which they were entered; without endTime the last
  sojourn is not observed), a list of such trajectories, or the
  sufficient statistics `list(transitions = , holdingTimes = )`: a
  matrix of the numbers of jumps between states and the total time spent
  in each state.

- statistics:

  Either a character vector of built-in statistics or a named list whose
  elements are such names or functions of the chain (a `markovchain` or
  a `ctmc` object) returning a numeric vector of fixed length. Built-in
  for `"dtmc"`: `"steadyStates"` (the default), `"meanAbsorptionTime"`,
  `"absorptionProbabilities"`, `"kemenyConstant"`, `"entropyRate"`,
  `"slem"`, `"spectralGap"`, `"relaxationTime"`; for `"ctmc"`:
  `"steadyStates"`, `"meanAbsorptionTime"`, `"absorptionProbabilities"`.
  Absorption probabilities are flattened and named `"from->to"`.

- model:

  `"dtmc"` (default) or `"ctmc"`.

- level:

  The confidence level.

- possibleStates:

  Optional states to include even if not observed.

- absorbing:

  Optional states known to be absorbing: their rows are fixed, not
  estimated, so data that stop at absorption can be used. They must not
  be left in the data. Other states need outgoing DTMC counts or
  positive CTMC exposure.

- structuralZeros:

  Optional logical matrix with rows and columns named by all states in
  any order. TRUE marks transitions known to be impossible before
  observing the data. The default imposes only the absorbing rows and
  CTMC diagonal constraints.

- jacobianMethod:

  Auto uses analytical derivatives for steadyStates, meanAbsorptionTime,
  absorptionProbabilities, entropyRate and kemenyConstant where
  available, and central differences for other or custom statistics.
  Analytic rejects unsupported statistics. Numeric forces central
  differences.

- transform:

  Use identity, log (positive), or logit (interior probability), once or
  per output in order. Invalid domains warn and return missing limits.
  For exact CTMC paths a named third element endTime includes final
  exposure.

## Value

An object of class `"markovchainDeltaMethod"`: a list with `estimate`,
`se`, `ci` (a matrix of lower and upper limits), `vcov` (the estimated
covariance matrix of the statistics), `jacobian`, `chain` (the estimated
`markovchain` or `ctmc`), `counts` (and `holdingTimes` for a `ctmc`),
`model` and `level`. The observedCounts matrix preserves raw data. For
compatibility, counts includes the unit self-count used to fix each DTMC
absorbing row. The samplingZeros matrix flags allowed but unobserved
transitions. Jacobian columns identify positive fitted parameters by
origin and destination (P for probabilities and Q for rates).

## Details

In discrete time the estimate is \\\hat P\_{ij} = n\_{ij} / n_i\\; the
rows are asymptotically independent and normal, row \\i\\ with
covariance \\(\mathrm{diag}(p_i) - p_i p_i^\top) / n_i\\ (Anderson and
Goodman 1957). In continuous time the estimate of a rate is \\\hat
q\_{ij} = n\_{ij} / T_i\\, the number of jumps from \\i\\ to \\j\\ over
the time spent in \\i\\; the rates are asymptotically independent and
normal with variances \\q\_{ij} / E\[T_i\]\\, estimated by \\n\_{ij} /
T_i^2\\ (Albert 1962). For a statistic \\g\\, the delta method gives the
covariance \\J \Sigma J^\top\\, where \\\Sigma\\ is the covariance of
the estimated parameters and \\J\\ the Jacobian of \\g\\ with respect to
them, and the interval \\\hat g \pm z \hat\sigma\\.

For the fitted chain, logLik gives the conditional path log likelihood
given starting states, without count combinatorial factors. Degrees of
freedom count allowed rates or row probabilities minus one per free DTMC
row, retaining sampling zeros. AIC and BIC use these nominal counts. BIC
uses DTMC transitions or independent CTMC paths. It is unavailable for
aggregated CTMC data and uninformative for one path. Use comparable
designs and regular models only. The vcov and confint methods concern
the requested statistics on their original scale. By default confint
uses the fitted confidence level. Supply transform to confint for all
components before selecting parm.

The diagnostics list flags rare positive counts below five, fewer than
five departures, and exit probabilities or rates at most 0.01 per chosen
time unit. These thresholds are descriptive. A Jacobian singular value
ratio above 1e8 can reflect redundant outputs or scaling. Inspect zero
standard errors and boundary warnings before interpreting intervals.
Neither transformations nor resampling guarantee valid boundary
inference.

Counts must be finite non-negative integers with matching, unique,
non-empty state names. CTMC jump counts exclude self-transitions. Use
finite non-negative exposures named once per state, positive for each
origin with jumps. Trajectories represent exact jump times, not panel
observations. Times must be finite and nondecreasing. A state change
requires positive elapsed time. Repeated observations of the same state
add exposure without a jump.

A zero count on an allowed transition puts the estimate on the boundary.
The plug-in variance there is zero and can understate uncertainty.
Adding zero parameters to the Jacobian cannot restore regular Wald
inference. Rare transitions can also give poor coverage. For built-in
spectral statistics a warning flags near-zero SLEM or tied moduli within
the square root of machine precision. This conservative diagnostic
includes conjugate pairs and cannot establish differentiability. Check
custom statistics separately.

Numerical Jacobian entries use central differences with relative steps
of about \\6 \times 10^{-6}\\ on positive estimated parameters only. A
perturbed transition matrix is normalized by rows, which does not change
the result because the covariance of a row is orthogonal to the vector
of ones.

The intervals are asymptotic: they assume many observed transitions out
of every state, and a statistic that is a smooth function of the chain
near the estimate (the second largest eigenvalue modulus, and so the
spectral gap and the relaxation time, is not smooth where two
eigenvalues share it). For positive quantities with skewed sampling
distributions, such as mean absorption times from few observations, the
bootstrap may be more accurate.

## References

Anderson, T. W. and Goodman, L. A. (1957). Statistical inference about
Markov chains. *The Annals of Mathematical Statistics*, 28(1), 89-110.

Albert, A. (1962). Estimating the infinitesimal generator of a
continuous time, finite state Markov process. *The Annals of
Mathematical Statistics*, 33(2), 727-753.

## See also

[`bootstrapProperties()`](bootstrapProperties.md),
[`steadyStates()`](steadyStates.md),
[`meanAbsorptionTime()`](meanAbsorptionTime.md),
[`absorptionProbabilities()`](absorptionProbabilities.md)

## Author

Mauricio Ricardo Delgado Quintero

## Examples

``` r
data(rain)
deltaMethodProperties(rain$rain)
#> Delta method for a discrete time Markov chain on 3 states
#> 
#>                  estimate      se   2.5%  97.5%
#> steadyStates.0     0.5009 0.02175 0.4583 0.5435
#> steadyStates.1-5   0.2694 0.01413 0.2417 0.2971
#> steadyStates.6+    0.2297 0.01857 0.1934 0.2661
#> 
#> Wald 95% intervals.
deltaMethodProperties(rain$rain, statistics = c("steadyStates", "kemenyConstant"))
#> Delta method for a discrete time Markov chain on 3 states
#> 
#>                  estimate      se   2.5%  97.5%
#> steadyStates.0     0.5009 0.02175 0.4583 0.5435
#> steadyStates.1-5   0.2694 0.01413 0.2417 0.2971
#> steadyStates.6+    0.2297 0.01857 0.1934 0.2661
#> kemenyConstant     2.7450 0.09486 2.5590 2.9310
#> 
#> Wald 95% intervals.

# sequences that stop when a customer churns (absorbing state "churn")
set.seed(1)
P <- matrix(c(0.7, 0.2, 0.1,
              0.3, 0.6, 0.1,
              0, 0, 1), 3, byrow = TRUE,
            dimnames = list(c("basic", "premium", "churn"), c("basic", "premium", "churn")))
customers <- new("markovchain", transitionMatrix = P)
paths <- lapply(1:200, function(i) {
  s <- rmarkovchain(30, customers, t0 = "basic", include.t0 = TRUE)
  s[seq_len(match("churn", s, nomatch = length(s)))]
})
deltaMethodProperties(paths, statistics = "meanAbsorptionTime", absorbing = "churn")
#> Delta method for a discrete time Markov chain on 3 states
#> 
#>                            estimate     se  2.5% 97.5%
#> meanAbsorptionTime.basic      9.341 0.6359 8.094 10.59
#> meanAbsorptionTime.premium    9.426 0.6846 8.084 10.77
#> 
#> Wald 95% intervals.

# continuous time: a trajectory as in ctmcFit()
traj <- list(c("a", "b", "c", "a", "b", "a", "c", "b", "c", "a"),
             c(0, 0.8, 2.1, 2.4, 4, 5, 5.9, 8.2, 9, 9.7))
deltaMethodProperties(traj, model = "ctmc")
#> Delta method for a continuous time Markov chain on 3 states
#> 
#>                estimate     se     2.5%  97.5%
#> steadyStates.a   0.3402 0.1800 -0.01259 0.6930
#> steadyStates.b   0.3196 0.1743 -0.02213 0.6613
#> steadyStates.c   0.3402 0.1800 -0.01259 0.6930
#> 
#> Wald 95% intervals.
```
