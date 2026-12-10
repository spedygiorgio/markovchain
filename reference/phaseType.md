# Phase-type distributions

A phase-type distribution is the law of the time until absorption of a
Markov chain whose states are some transient *phases* and absorbing
states. `phaseType()` builds one from a continuous time chain (a
[`ctmc`](ctmc-class.md), giving a continuous phase-type law) or a
discrete time one (a [`markovchain`](markovchain-class.md), giving a
discrete phase-type law) and an initial distribution, or directly from
the initial distribution and the matrix of rates (or probabilities)
between phases. `dphasetype()`, `pphasetype()`, `qphasetype()` and
`rphasetype()` give its density (or probability function), distribution
function, quantiles and random draws, and `phaseTypeMoments()` its
moments.

## Usage

``` r
phaseType(x, initial, type = c("continuous", "discrete"))

dphasetype(x, ph, log = FALSE)

pphasetype(q, ph, lower.tail = TRUE, log.p = FALSE)

qphasetype(p, ph, lower.tail = TRUE)

rphasetype(n, ph, seed = NULL)

phaseTypeMoments(ph, k = 1:2)

# S3 method for class 'phaseType'
mean(x, ...)
```

## Arguments

- x:

  For `phaseType()`: a [`ctmc`](ctmc-class.md) object, a
  [`markovchain`](markovchain-class.md) object, or a square matrix: the
  sub-generator \\S\\ of a continuous law (non-negative off the
  diagonal, rows summing to at most 0) or the sub-stochastic matrix
  \\T\\ of a discrete one. For `dphasetype()`: the points. For
  [`mean()`](https://rdrr.io/r/base/mean.html): a `"phaseType"` object.

- initial:

  The initial distribution: a probability vector over the states of the
  chain or over the phases (by name or in their order), or the name of
  the starting state. Mass on absorbing states is an atom at 0.

- type:

  With a matrix `x`, `"continuous"` or `"discrete"`.

- ph:

  A `"phaseType"` object.

- log, log.p:

  Logical: give the logarithm of the density or probability?

- q:

  Quantiles.

- lower.tail:

  Logical: \\P(X \le q)\\ (default) or \\P(X \> q)\\?

- p:

  Probabilities.

- n:

  Number of draws.

- seed:

  Optional whole number; the draws are made after `set.seed(seed)` and
  the caller's random number stream is left untouched.

- k:

  Orders of the moments, positive integers.

- ...:

  Not used.

## Value

`phaseType()`: an object of class `"phaseType"`, a list with `alpha`,
`S` (the matrix between phases), `exit` (the exit rates or
probabilities), `atom` (\\\alpha_0\\) and `type`. `dphasetype()`,
`pphasetype()`, `qphasetype()`: numeric vectors of the length of their
first argument. `rphasetype()`: `n` draws. `phaseTypeMoments()`: the
moments of orders `k`, named by them.
[`mean()`](https://rdrr.io/r/base/mean.html) of a `"phaseType"` object
gives its mean.

## Details

For a chain with transient phases \\1, \ldots, p\\, let \\\alpha\\ be
the initial probabilities of the phases (the rest, \\\alpha_0 = 1 -
\alpha 1\\, is the probability of starting absorbed) and \\S\\ the block
of the generator between phases, with exit rates \\s = -S 1\\. The time
\\X\\ until absorption has survival function \\P(X \> x) = \alpha e^{Sx}
1\\, density \\\alpha e^{Sx} s\\ for \\x \> 0\\ and moments \\E\[X^k\] =
k!\\\alpha (-S)^{-k} 1\\. In discrete time, with \\T\\ the block of the
transition matrix between phases and \\t = 1 - T 1\\, \\P(X \> x) =
\alpha T^x 1\\, \\P(X = x) = \alpha T^{x-1} t\\ for \\x = 1, 2,
\ldots\\, and the factorial moments are \\E\[X(X-1)\cdots(X-k+1)\] =
k!\\\alpha T^{k-1} (I - T)^{-k} 1\\, from which the ordinary ones follow
with the Stirling numbers of the second kind (Neuts 1981, Bladt and
Nielsen 2017).

For a chain, the phases are its transient states: the states with a
non-zero exit rate for a `ctmc` (every one of them must reach an
absorbing state), the transient states for a `markovchain`; absorption
is entering any other state. Every phase must lead to absorption, so
that \\S\\ and \\I - T\\ are invertible.

The density of a continuous law and the distribution functions are
computed with the matrix exponential
([`expm::expm()`](https://rdrr.io/pkg/expm/man/expm.html)); a discrete
law uses matrix powers. `qphasetype()` inverts the distribution function
numerically (by [`uniroot()`](https://rdrr.io/r/stats/uniroot.html) in
continuous time, by accumulating the probabilities in discrete time).
`rphasetype()` simulates the chain until absorption.

Exponential, Erlang, hyperexponential and Coxian laws are continuous
phase-type laws; geometric and negative binomial laws are discrete ones.
[`fitPhaseType()`](fitPhaseType.md) estimates a continuous law from
data.

## References

Neuts, M. F. (1981). Matrix-Geometric Solutions in Stochastic Models: An
Algorithmic Approach. Johns Hopkins University Press. Chapter 2.

Bladt, M. and Nielsen, B. F. (2017). Matrix-Exponential Distributions in
Applied Probability. Springer. Chapters 1 and 3.

## See also

[`fitPhaseType()`](fitPhaseType.md),
[`meanAbsorptionTime()`](meanAbsorptionTime.md),
[`quasiStationary()`](quasiStationary.md)

## Author

Mauricio Ricardo Delgado Quintero

## Examples

``` r
# the machine of ?ctmcAbsorption: time until failure from a working state
states <- c("W", "D", "F1", "F2")
gen <- matrix(c(-0.6, 0.5, 0, 0.1,
                0.2, -1.5, 1, 0.3,
                0, 0, 0, 0,
                0, 0, 0, 0), nrow = 4, byrow = TRUE,
              dimnames = list(states, states))
machine <- new("ctmc", states = states, byrow = TRUE, generator = gen)
life <- phaseType(machine, initial = "W")
life
#> Continuous phase-type distribution with 2 phases
#> Initial probabilities:
#> W D 
#> 1 0 
#> Sub-generator:
#>      W    D
#> W -0.6  0.5
#> D  0.2 -1.5
#> Mean 2.5, standard deviation 2.092
mean(life)                      # meanAbsorptionTime(machine)["W"]
#> [1] 2.5
phaseTypeMoments(life, 1:3)
#>        1        2        3 
#>  2.50000 10.62500 64.92188 
pphasetype(c(1, 5, 10), life)   # probability of failure within 1, 5, 10 years
#> [1] 0.2463297 0.8881879 0.9908119
qphasetype(0.5, life)           # median lifetime
#> [1] 1.942649
dphasetype(2, life)
#> [1] 0.2271107
rphasetype(5, life, seed = 1)
#> [1] 0.8614142 1.3575369 4.8249476 4.7191943 1.7245404

# an Erlang law with 3 phases of rate 2 is a gamma law
S <- matrix(c(-2, 2, 0, 0, -2, 2, 0, 0, -2), 3, byrow = TRUE)
erlang <- phaseType(S, initial = c(1, 0, 0))
all.equal(pphasetype(1.3, erlang), pgamma(1.3, shape = 3, rate = 2))
#> [1] TRUE

# discrete time: steps until a gambler with 2 euros is ruined or reaches 4
ruin <- gamblersRuin(4, 0.5)
steps <- phaseType(ruin, initial = "2")
dphasetype(0:6, steps)
#> [1] 0.000 0.000 0.500 0.000 0.250 0.000 0.125
mean(steps)
#> [1] 4
```
