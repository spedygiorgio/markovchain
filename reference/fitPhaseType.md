# Fit a continuous phase-type distribution by the EM algorithm

Maximum likelihood estimation of a continuous phase-type distribution
with a given number of phases from positive observations, some of which
may be right-censored, by the EM algorithm of Asmussen, Nerman and
Olsson (1996), with censoring as in Olsson (1996).

## Usage

``` r
fitPhaseType(
  x,
  nPhases,
  structure = c("general", "coxian"),
  censored = NULL,
  weights = NULL,
  init = NULL,
  maxIter = 1000L,
  tol = 1e-08,
  seed = NULL
)

# S3 method for class 'phaseTypeFit'
print(x, digits = 4, ...)

# S3 method for class 'phaseTypeFit'
logLik(object, ...)
```

## Arguments

- x:

  Positive observations (times); for
  [`print()`](https://rdrr.io/r/base/print.html), a `"phaseTypeFit"`
  object.

- nPhases:

  Number of phases, a positive integer.

- structure:

  `"general"` (any initial distribution and sub-generator) or `"coxian"`
  (start in the first phase, move only to the next phase or to
  absorption). Ignored when `init` is given.

- censored:

  Optional logical vector, `TRUE` for the right-censored observations
  (the time is only known to exceed `x`).

- weights:

  Optional non-negative weights (frequencies) of the observations.

- init:

  Optional starting `"phaseType"` object (continuous). Zeros in its
  initial distribution and sub-generator stay zero, so it fixes the
  structure of the fit.

- maxIter:

  Maximum number of EM iterations.

- tol:

  The iterations stop when the log-likelihood increases by less than
  `tol` times its absolute value.

- seed:

  Optional whole number for the random starting point.

- digits:

  Significant digits to print.

- ...:

  Not used.

- object:

  A `"phaseTypeFit"` object.

## Value

An object of class `"phaseTypeFit"`: a list with `estimate` (the fitted
`"phaseType"` object), `logLik`, `iterations`, `converged`, `df` (number
of free parameters), `nobs` and `structure`.

## Details

Each iteration computes, for every distinct observation \\y\\, the
expected number of starts in each phase, the expected time spent in each
phase, the expected number of jumps between phases and of exits from
each phase, given the observation (the E-step), and sets the parameters
to the corresponding ratios (the M-step); the likelihood increases at
every iteration. The conditional expectations need \\e^{Sy}\\ and the
integral \\\int_0^y e^{S(y-u)} s \alpha e^{Su} du\\, which are blocks of
one matrix exponential of order \\2p\\ (Van Loan 1978), computed in C++
with Armadillo. Repeated observations are grouped, so data with ties are
faster.

Phase-type laws are not identifiable (different parameters give the same
law) and the likelihood has local maxima: try several `seed`s and keep
the fit of largest log-likelihood. The number of phases can be chosen
with [`AIC()`](https://rdrr.io/r/stats/AIC.html) or
[`BIC()`](https://rdrr.io/r/stats/AIC.html), which use the
[`logLik()`](https://rdrr.io/r/stats/logLik.html) method; the number of
free parameters is \\p^2 + p - 1\\ for a general structure and \\2p -
1\\ for a Coxian one.

## References

Asmussen, S., Nerman, O. and Olsson, M. (1996). Fitting phase-type
distributions via the EM algorithm. *Scandinavian Journal of
Statistics*, 23(4), 419-441.

Olsson, M. (1996). Estimation of phase-type distributions from censored
data. *Scandinavian Journal of Statistics*, 23(4), 443-460.

Van Loan, C. F. (1978). Computing integrals involving the matrix
exponential. *IEEE Transactions on Automatic Control*, 23(3), 395-404.

## See also

[`phaseType()`](phaseType.md)

## Author

Mauricio Ricardo Delgado Quintero

## Examples

``` r
# lifetimes from an Erlang law with 3 phases of rate 2, some censored at 2
set.seed(1)
life <- rgamma(300, shape = 3, rate = 2)
observed <- pmin(life, 2)
fit <- fitPhaseType(observed, nPhases = 3, structure = "coxian",
                    censored = life > 2, seed = 1)
fit
#> Phase-type fit by EM (coxian structure): log-likelihood -299.43772, 760 iterations
#> 
#> Continuous phase-type distribution with 3 phases
#> Initial probabilities:
#> 1 2 3 
#> 1 0 0 
#> Sub-generator:
#>        1      2      3
#> 1 -1.584  1.584  0.000
#> 2  0.000 -1.699  1.699
#> 3  0.000  0.000 -3.536
#> Mean 1.503, standard deviation 0.9083
mean(fit$estimate)   # the Erlang mean is 1.5
#> [1] 1.502798
AIC(fit)
#> [1] 608.8754
```
