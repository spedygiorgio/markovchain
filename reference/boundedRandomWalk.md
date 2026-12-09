# Build a bounded random walk (discrete time queue, inventory or dam)

Constructs the [`markovchain`](markovchain-class.md) of a random walk on
the integers `lower, ..., upper` with independent, identically
distributed integer increments, held at the boundaries: \$\$X\_{n+1} =
\min\\u, \max\\l, X_n + \xi\_{n+1}\\\\.\$\$ This is the chain of a
discrete time queue with a finite buffer (arrivals minus departures in a
period), of an inventory with a capacity and lost sales, or of a finite
dam (Moran's model): the Lindley recursion with two barriers.

## Usage

``` r
boundedRandomWalk(
  increments,
  lower = 0,
  upper,
  states = NULL,
  name = "Bounded random walk"
)
```

## Arguments

- increments:

  The distribution of the increment \\\xi\\, in one of two forms:

  - a numeric vector of probabilities whose names are the integer
    increments, for an increment with finite support (for example
    `c("-1" = 0.3, "0" = 0.2, "1" = 0.5)`);

  - a function returning the distribution function \\F(k) = P(\xi \le
    k)\\ at integer `k` (vectorized), for any distribution, of finite
    support or not; for instance `function(k) ppois(k + 1, 2)` for a
    Poisson(2) number of arrivals minus one departure.

- lower, upper:

  The integer boundaries \\l \< u\\.

- states:

  An optional character vector of the `upper - lower + 1` unique state
  names. Defaults to `as.character(lower:upper)`.

- name:

  Name of the chain.

## Value

A row-stochastic [`markovchain`](markovchain-class.md) object on
`upper - lower + 1` states.

## Details

From state \\x\\, the walk moves to \\x + k\\ with probability \\P(\xi =
k)\\ when \\l \< x + k \< u\\; all the probability of \\x + \xi \le l\\
goes to \\l\\ and all that of \\x + \xi \ge u\\ to \\u\\. Only the
increments between \\-(u - l)\\ and \\u - l\\ matter, the two tails
being always held at a boundary, so with a distribution function the
transition matrix is exact for distributions of infinite support; with a
vector, the probabilities must sum to 1.

## References

Moran, P. A. P. (1954). A probability theory of dams and storage
systems. Australian Journal of Applied Science 5, 116-124.

Feller, W. (1968). An Introduction to Probability Theory and Its
Applications, Vol. 1, 3rd ed. Wiley. Chapter XIV.

## See also

[`birthDeath()`](birthDeath.md), [`gamblersRuin()`](gamblersRuin.md),
[`toBoundedChain()`](toBoundedChain.md)

## Author

Mauricio Ricardo Delgado Quintero

## Examples

``` r
# Simple random walk on 0..4 held at the boundaries
boundedRandomWalk(c("-1" = 0.4, "0" = 0.2, "1" = 0.4), lower = 0, upper = 4)
#> Bounded random walk 
#>  A  5 - dimensional discrete Markov Chain defined by the following states: 
#>  0, 1, 2, 3, 4 
#>  The transition matrix  (by rows)  is defined as follows: 
#>     0   1   2   3   4
#> 0 0.6 0.4 0.0 0.0 0.0
#> 1 0.4 0.2 0.4 0.0 0.0
#> 2 0.0 0.4 0.2 0.4 0.0
#> 3 0.0 0.0 0.4 0.2 0.4
#> 4 0.0 0.0 0.0 0.4 0.6
#> 

# Discrete time queue with buffer 5: a Poisson(3) number of arrivals per
# period, and one departure with probability 0.3 (an arrival may be served
# in the period it arrives); the increment is arrivals minus departures.
p <- 0.3
queue <- boundedRandomWalk(function(k) (1 - p) * ppois(k, 3) + p * ppois(k + 1, 3),
                           lower = 0, upper = 5)
steadyStates(queue)
#>                 0           1            2            3          4         5
#> [1,] 1.139758e-09 6.90904e-08 4.244137e-06 0.0002607055 0.01601441 0.9837206
```
