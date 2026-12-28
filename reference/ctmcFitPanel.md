# Fit a continuous time Markov chain to panel data

Maximum likelihood estimation of the generator of a continuous time
Markov chain observed only at discrete, possibly irregular, times (panel
data): each subject is seen in some state at a few times, and what
happens between two observations is unknown. This is the usual design of
studies on disease progression, credit ratings or the condition of
equipment. [`ctmcFit()`](ctmcFit.md) needs instead the exact times of
every jump.

## Usage

``` r
ctmcFitPanel(
  data,
  subject = "subject",
  time = "time",
  state = "state",
  states = NULL,
  allowed = NULL,
  init = NULL,
  maxIter = 10000L,
  tol = 1e-12,
  se = TRUE,
  name = "",
  deathExact = NULL
)
```

## Arguments

- data:

  The observations, either a data frame with one row per observation and
  columns for the subject, the time and the state (named by `subject`,
  `time` and `state`), or a list with one element per subject, each a
  list of two vectors of equal length: the states observed and the times
  of the observations (the layout of the trajectories of
  [`ctmcFit()`](ctmcFit.md), here read as snapshots and not as jumps).

- subject, time, state:

  Names of the columns of `data` (when it is a data frame) with the
  subject identifier, the observation time and the observed state.

- states:

  Optional character vector of the states of the chain, in the order
  wanted for the result. It must contain every observed state; states
  never observed may be added. Default: the observed states, sorted.

- allowed:

  Optional logical matrix, with one row and one column per state (in the
  order of `states`), `TRUE` for the instantaneous transitions \\i \to
  j\\ that are possible. The diagonal is ignored. A row with no `TRUE`
  declares an absorbing state. Default: all transitions are possible, or
  those with a positive rate in `init` when it is given.

- init:

  Optional starting generator (a matrix by rows, with the states as
  names, or a [`ctmc`](ctmc-class.md) object). Default: a crude estimate
  that treats every observed change of state as a single jump.

- maxIter:

  Maximum number of iterations of the EM algorithm.

- tol:

  Convergence tolerance: the algorithm stops when the relative change of
  the log likelihood between two iterations is at most `tol` and no rate
  changes by more than `sqrt(tol)` times the largest exit rate. The
  default is small because the EM algorithm approaches the maximum
  slowly: a looser tolerance stops while the rates can still move in
  their fourth significant digit.

- se:

  Logical: compute standard errors of the rates (from a numerical
  Hessian of the log likelihood)?

- name:

  Optional name of the fitted chain.

- deathExact:

  Absorbing states whose time of entry is known exactly, typically death
  (the `deathexact` argument of msm): `NULL` or `FALSE` (the default:
  every observation is a panel snapshot), `TRUE` (all the absorbing
  states declared by `allowed`), or a character vector of states, each
  of which must be absorbing (a row of `allowed` with no `TRUE`). An
  observation in one of these states, following one in another state, is
  the time of the jump into it; see Details.

## Value

An object of class `ctmcPanelFit`, a list with

- `estimate`:

  the fitted [`ctmc`](ctmc-class.md) object (generator by rows);

- `logLik`:

  the maximized log likelihood;

- `iterations`, `converged`:

  the number of EM iterations and whether the tolerance was reached;

- `se`:

  the matrix of standard errors of the rates (`NA` for transitions that
  are not allowed, for estimates on the boundary, and when
  `se = FALSE`);

- `vcov`:

  the covariance matrix of the free rates (named `"from->to"`), or
  `NULL` when `se = FALSE`;

- `allowed`:

  the logical matrix of the transitions whose rates were estimated;

- `closed`:

  the states that `allowed` lets the chain leave but whose rates were
  all estimated at zero, up to the tolerance of the algorithm (a
  character vector, usually empty): the expected number of exits is
  below 0.001 and the exit rate below `1e-4` times the largest one;

- `deathExact`:

  the states whose entry times were treated as exact (a character
  vector, empty by default);

- `df`, `nobs`:

  the number of free rates and of observed intervals;

- `intervals`:

  the transition counts by interval length: a list with the distinct
  `lengths`, the array `counts` (from, to, length) of the panel
  intervals and the array `exact` of the same layout for the intervals
  that end with an exactly observed entry into a state of `deathExact`
  (all zero by default);

- `args`:

  the names of the columns and the tolerances used, which
  [`ctmcPanelProperties()`](ctmcPanelProperties.md) needs to refit the
  model.

[`logLik()`](https://rdrr.io/r/stats/logLik.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`coef()`](https://rdrr.io/r/stats/coef.html) (the free rates) and
[`print()`](https://rdrr.io/r/base/print.html) methods are available, so
[`AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`BIC()`](https://rdrr.io/r/stats/AIC.html) work too.

## Details

The likelihood is conditional on the first observation of each subject,
as in the msm package: an interval of length \\d\\ from state \\a\\ to
state \\b\\ contributes \\P(d)\_{ab}\\, with \\P(d) = \exp(Qd)\\. It is
maximized by the EM algorithm of Bladt and Sorensen (2005). With
complete paths the estimate would be \\\hat q\_{ij} = N\_{ij} / T_i\\,
the number of jumps from \\i\\ to \\j\\ over the time spent in \\i\\;
the E-step replaces \\N\_{ij}\\ and \\T_i\\ by their expectations given
the observations, and the M-step takes their ratio. For all the
intervals of one length the expectations are a block of a single matrix
exponential of order \\2n\\ (Van Loan 1978), computed in C++ with
Armadillo, so the cost of an iteration grows with the number of distinct
interval lengths, not with the number of observations. Rates that start
at zero stay at zero, which is how `allowed` is enforced. Each iteration
increases the likelihood; the algorithm can be slow when some rate tends
to zero.

The standard errors come from the numerical Hessian of the log
likelihood with respect to the logarithms of the free rates (with
[`stats::optimHess()`](https://rdrr.io/r/stats/optim.html)), transformed
to the rates by the delta method; they are `NA` for rates on the
boundary, where the normal approximation fails: those below `1e-8` times
the largest rate, or so small that the data say nothing about their
logarithm beyond rounding error. The errors of the other rates are then
those of the model with these rates held fixed. No standard errors are
given, with a warning, when the algorithm has not converged or when the
observed information of the other rates is not positive definite.

With `deathExact`, an interval of length \\d\\ from state \\a\\ that
ends with the entry into an absorbing state \\b\\ of `deathExact`
contributes instead the density of the time of the jump: the chain is in
some unknown state \\k \neq b\\ just before \\d\\ and then jumps to
\\b\\, so the contribution is \$\$\sum\_{k \neq b} P(d)\_{ak} q\_{kb} =
(P(d) Q)\_{ab},\$\$ as for the observations of type 3 (`deathexact`) of
msm. In the EM algorithm the expectations over \\\[0, d)\\ keep the same
form, with the column of \\Q\\ into \\b\\ in place of the indicator of
the final state, and the final jump adds its expected origin to the jump
counts. Intervals between two observations in the same absorbing state
carry no information and are treated as usual. The likelihood, its
maximum and `logLik` change with `deathExact`, so fits with and without
it are not comparable by likelihood.

Censored states (an observation known only to be in one of several
states), exact times of entry into non-absorbing states and covariates,
which msm handles, are not supported.

## References

Bladt, M. and Sorensen, M. (2005). Statistical inference for discretely
observed Markov jump processes. *Journal of the Royal Statistical
Society: Series B*, 67(3), 395-410.

Kalbfleisch, J. D. and Lawless, J. F. (1985). The analysis of panel data
under a Markov assumption. *Journal of the American Statistical
Association*, 80(392), 863-871.

Van Loan, C. F. (1978). Computing integrals involving the matrix
exponential. *IEEE Transactions on Automatic Control*, 23(3), 395-404.

Jackson, C. H. (2011). Multi-state models for panel data: the msm
package for R. *Journal of Statistical Software*, 38(8), 1-29.

## See also

[`ctmcFit()`](ctmcFit.md) for exactly observed paths,
[`freq2Generator()`](freq2Generator.md) for a single matrix of
transition frequencies over a fixed period.

Other continuous time Markov chains:
[`ExpectedTime()`](ExpectedTime.md), [`ctmcAnalysis`](ctmcAnalysis.md),
[`ctmcFit()`](ctmcFit.md),
[`ctmcPanelProperties()`](ctmcPanelProperties.md),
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
# an illness-death model observed at irregular visits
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
allowed <- Q > 0
fit <- ctmcFitPanel(visits, states = colnames(Q), allowed = allowed)
fit
#> Continuous time Markov chain fitted to panel data (500 intervals, 4 free rates)
#> Log likelihood: -299.8381 (converged after 24 EM iterations)
#> 
#> Generator:
#>         healthy     ill   dead
#> healthy -0.2418  0.1562 0.0856
#> ill      0.1578 -0.4031 0.2453
#> dead     0.0000  0.0000 0.0000
fit$se
#>           healthy        ill       dead
#> healthy        NA 0.02583202 0.01885639
#> ill     0.0538932         NA 0.06260904
#> dead           NA         NA         NA

# when the time of death is recorded exactly, the visit in "dead" is at
# that time (here, for illustration, moved back by a random amount)
deaths <- visits
set.seed(2)
firstDead <- deaths$state == "dead" & !duplicated(deaths[c("subject", "state")])
deaths$time[firstDead] <- deaths$time[firstDead] - runif(sum(firstDead), 0, 0.4)
fitExact <- ctmcFitPanel(deaths, states = colnames(Q), allowed = allowed,
                         deathExact = "dead")
fitExact
#> Continuous time Markov chain fitted to panel data (500 intervals, 4 free rates)
#> Log likelihood: -318.7336 (converged after 73 EM iterations)
#> Exact times of entry into: dead 
#> 
#> Generator:
#>         healthy     ill   dead
#> healthy -0.2365  0.1920 0.0445
#> ill      0.1376 -0.4656 0.3281
#> dead     0.0000  0.0000 0.0000
```
