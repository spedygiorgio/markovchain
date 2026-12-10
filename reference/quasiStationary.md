# Quasi-stationary distribution of an absorbing Markov chain

For a discrete or continuous time Markov chain that is eventually
absorbed, the quasi-stationary distribution is the distribution over the
transient states that is preserved while the chain survives: started
from it, the chain is in it at every later time, given that it has not
been absorbed. It is also the limit of the distribution of the chain
conditioned on not being absorbed yet (Darroch and Seneta 1965, 1967),
the "long run" behaviour of a population that goes extinct, an epidemic
that dies out, or a system that eventually fails.

## Usage

``` r
quasiStationary(object)
```

## Arguments

- object:

  A [`markovchain`](markovchain-class.md) or a [`ctmc`](ctmc-class.md)
  object with transient states.

## Value

A list with:

- `distribution`:

  The quasi-stationary distribution, named by the transient states.

- `qProcess`:

  The stationary distribution of the chain conditioned on never being
  absorbed.

- `survival`:

  Discrete time only: \\\rho\\, the probability of not being absorbed in
  one step from the quasi-stationary distribution.

- `decayRate`:

  Continuous time only: \\\theta\\, the rate of absorption from the
  quasi-stationary distribution.

- `meanAbsorptionTime`:

  The expected time to absorption from the quasi-stationary
  distribution.

- `absorption`:

  The probabilities of being absorbed in each of the other states,
  starting from the quasi-stationary distribution.

## Details

Let \\M\\ be the block of the transition matrix (discrete time) or of
the generator (continuous time) between the transient states, which must
form a single communicating class. By the Perron-Frobenius theorem, its
eigenvalue \\\rho\\ of largest real part is real, with positive left and
right eigenvectors \\u\\ and \\v\\. The quasi-stationary distribution is
\\u\\ normalized to sum 1.

In discrete time, \\\rho \< 1\\ is the probability of surviving one more
step from the quasi-stationary distribution, so the time to absorption
from it is geometric with mean \\1/(1 - \rho)\\; if the transient class
is aperiodic, \\P(X_n = j \mid T \> n) \to u_j\\ from any transient
initial state. In continuous time \\\rho = -\theta \< 0\\, the time to
absorption from it is exponential with rate \\\theta\\ (the decay
parameter) and mean \\1/\theta\\, and \\P(X_t = j \mid T \> t) \to
u_j\\.

The distribution of the chain conditioned on never being absorbed (the
\\Q\\-process, Darroch and Seneta's doubly limiting conditional
distribution, the limit of \\P(X_t = j \mid T \> t + s)\\ as \\s\\ and
then \\t\\ grow) is stationary with probabilities proportional to \\u_j
v_j\\.

The transient states are those of
[`transientStates()`](structuralAnalysis.md) for a `markovchain`; for a
`ctmc`, those whose communicating class can be left. The eigenvectors
are computed with [`eigen()`](https://rdrr.io/r/base/eigen.html).

## References

Darroch, J. N. and Seneta, E. (1965). On quasi-stationary distributions
in absorbing discrete-time finite Markov chains. *Journal of Applied
Probability*, 2(1), 88-100.

Darroch, J. N. and Seneta, E. (1967). On quasi-stationary distributions
in absorbing continuous-time finite Markov chains. *Journal of Applied
Probability*, 4(1), 192-196.

van Doorn, E. A. and Pollett, P. K. (2013). Quasi-stationary
distributions for discrete-state models. *European Journal of
Operational Research*, 230(1), 1-14.

Nasell, I. (2011). Extinction and Quasi-stationarity in the Stochastic
Logistic SIS Model. Lecture Notes in Mathematics 2022. Springer.

## See also

[`phaseType()`](phaseType.md) (the time to absorption from the
quasi-stationary distribution is a phase-type law with one effective
phase), [`meanAbsorptionTime()`](meanAbsorptionTime.md),
[`absorptionProbabilities()`](absorptionProbabilities.md)

## Author

Mauricio Ricardo Delgado Quintero

## Examples

``` r
# stochastic logistic SIS epidemic in a population of 20: infection rate
# 2 * k * (20 - k) / 20, recovery rate k, extinction at 0 infected
N <- 20
k <- 0:(N - 1)
sis <- birthDeathCTMC(lambda = 2 * k * (N - k) / N, mu = 1:N)
q <- quasiStationary(sis)
round(q$distribution, 4)
#>      1      2      3      4      5      6      7      8      9     10     11 
#> 0.0152 0.0220 0.0312 0.0434 0.0582 0.0749 0.0915 0.1053 0.1133 0.1129 0.1031 
#>     12     13     14     15     16     17     18     19     20 
#> 0.0853 0.0632 0.0411 0.0231 0.0108 0.0041 0.0012 0.0002 0.0000 
q$meanAbsorptionTime   # expected time to extinction from quasi-stationarity
#> [1] 65.68542

# discrete time: a gambler's fortune before ruin or success
quasiStationary(gamblersRuin(6, 0.45))
#> $distribution
#>         1         2         3         4         5 
#> 0.1624873 0.2545686 0.2658882 0.2082834 0.1087725 
#> 
#> $qProcess
#>          1          2          3          4          5 
#> 0.08333333 0.25000000 0.33333333 0.25000000 0.08333333 
#> 
#> $survival
#> [1] 0.8616844
#> 
#> $meanAbsorptionTime
#> [1] 7.229842
#> 
#> $absorption
#>         0         6 
#> 0.6461165 0.3538835 
#> 
```
