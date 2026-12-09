# Build a binomial thinning chain (INAR(1), discrete time infinite server queue)

Constructs the [`markovchain`](markovchain-class.md) of a population
observed at the end of each period in which each member stays,
independently, with probability `survival`, and then new members arrive,
up to a capacity: \$\$X\_{n+1} = \min\\u, \mathrm{Bin}(X_n, \alpha) +
A\_{n+1}\\,\$\$ with \\\alpha\\ the survival probability and
\\A\_{n+1}\\ independent, identically distributed arrivals; the arrivals
that do not fit are lost. Examples are passengers occupying the seats of
a bus between stations, customers in a discrete time system with
unlimited servers, or a perishable stock. Without the capacity this is
the first order integer autoregressive model INAR(1) of Al-Osh and
Alzaid (1987).

## Usage

``` r
thinningChain(
  survival,
  arrivals,
  upper,
  states = NULL,
  name = "Binomial thinning chain"
)
```

## Arguments

- survival:

  The probability \\\alpha\\ that each member stays from one period to
  the next, a number in \\\[0, 1\]\\.

- arrivals:

  The distribution of the number of arrivals in a period, in one of two
  forms: a numeric vector of probabilities named by the non-negative
  integer numbers of arrivals (for example
  `c("0" = 0.5, "1" = 0.3, "2" = 0.2)`), or a function returning its
  distribution function \\F(k) = P(A \le k)\\ at integer `k`
  (vectorized), such as `function(k) ppois(k, 2)`, exact for
  distributions of infinite support.

- upper:

  The capacity \\u\\, a positive integer: the states are \\0, 1, \ldots,
  u\\.

- states:

  An optional character vector of the `upper + 1` unique state names.
  Defaults to `as.character(0:upper)`.

- name:

  Name of the chain.

## Value

A row-stochastic [`markovchain`](markovchain-class.md) object on
`upper + 1` states.

## Details

The members leave before the new ones arrive, so an arrival stays at
least until the end of its period. The transition probabilities are
\$\$P\_{ij} = \sum\_{b=0}^{\min(i, j)} \binom{i}{b} \alpha^b
(1-\alpha)^{i-b} P(A = j - b), \quad j \< u,\$\$ and \\P\_{iu} =
\sum\_{b=0}^{i} \binom{i}{b} \alpha^b (1-\alpha)^{i-b} P(A \ge u - b)\\.

With Poisson(\\\mu\\) arrivals and no capacity, the stationary
distribution is Poisson(\\\mu / (1 - \alpha)\\); a large `upper`
approximates it.

## References

Al-Osh, M. A. and Alzaid, A. A. (1987). First-order integer-valued
autoregressive (INAR(1)) process. Journal of Time Series Analysis 8(3),
261-275.

McKenzie, E. (1985). Some simple models for discrete variate time
series. Water Resources Bulletin 21(4), 645-650.

## See also

[`birthDeath()`](birthDeath.md), [`gamblersRuin()`](gamblersRuin.md)

## Author

Mauricio Ricardo Delgado Quintero

## Examples

``` r
# Two preferential seats in a bus: each occupant gets off at a station with
# probability 0.4, and passengers who need them arrive at the station at
# rate 0.2 a minute, a bus passing every 3 minutes (those who find the
# seats taken take another bus).
seats <- thinningChain(survival = 1 - 0.4, arrivals = function(k) ppois(k, 3 * 0.2),
                       upper = 2)
seats
#> Binomial thinning chain 
#>  A  3 - dimensional discrete Markov Chain defined by the following states: 
#>  0, 1, 2 
#>  The transition matrix  (by rows)  is defined as follows: 
#>            0         1         2
#> 0 0.54881164 0.3292870 0.1219014
#> 1 0.21952465 0.4610018 0.3194736
#> 2 0.08780986 0.3161155 0.5960746
#> 
steadyStates(seats)
#>              0         1         2
#> [1,] 0.2542077 0.3735922 0.3722002
```
