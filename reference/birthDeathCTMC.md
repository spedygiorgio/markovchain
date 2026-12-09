# Build a continuous time birth-death Markov chain

Constructs a [`ctmc`](ctmc-class.md) object for a birth-death process in
continuous time: a chain on the states \\0, 1, \ldots, n-1\\ (for
example the number of customers in a queue, of infected people or of
machines under repair) that, from state \\k\\, can only jump to \\k+1\\
(a "birth", at rate \\\lambda_k\\) or to \\k-1\\ (a "death", at rate
\\\mu_k\\). It is the continuous time counterpart of
[`birthDeath()`](birthDeath.md), with rates instead of probabilities.

## Usage

``` r
birthDeathCTMC(lambda, mu, states = NULL, name = "Birth-death CTMC")
```

## Arguments

- lambda:

  A numeric vector of length \\n-1\\ of non-negative birth rates:
  `lambda[k]` is the rate of the jump from the `k`-th state to the next
  one (from \\k-1\\ to \\k\\ with the default names).

- mu:

  A numeric vector of non-negative death rates, the same length as
  `lambda`: `mu[k]` is the rate of the jump from the `(k + 1)`-th state
  back to the `k`-th one (from \\k\\ to \\k-1\\ with the default names).

- states:

  An optional character vector of \\n\\ = `length(lambda) + 1` unique
  state names. Defaults to `as.character(0:(n - 1))`, the size of the
  population.

- name:

  Name of the chain.

## Value

A [`ctmc`](ctmc-class.md) object on \\n\\ states, stored by rows.

## Details

The generator is tridiagonal: \\Q\_{k,k+1} = \lambda_k\\, \\Q\_{k+1,k} =
\mu_k\\ and each diagonal entry is minus the sum of the other entries of
its row. As for [`birthDeath()`](birthDeath.md), `lambda` and `mu` have
one element per pair of adjacent states, so there is no birth rate for
the last state nor death rate for the first one to be ignored.

When all the rates are positive the chain is irreducible and its
stationary distribution follows from the detailed balance equations,
\$\$\pi\_{k+1} = \pi_k \frac{\lambda_k}{\mu_k};\$\$
[`steadyStates()`](steadyStates.md) uses this closed form, computed on
the log scale, for every `ctmc` whose generator is that of an
irreducible birth-death process, whether it was built by this function
or not. This is exact up to rounding error and takes a linear time,
where the general method computes the eigenvectors of a dense matrix.

Common queueing and population models are birth-death processes (with
\\K\\ the largest population and states \\0, \ldots, K\\):

- M/M/c/K queue, arrivals at rate \\\lambda\\ and \\c\\ servers of rate
  \\\mu\\: `lambda = rep(lambda, K)`, `mu = pmin(1:K, c) * mu`;

- finite source (machine repair) model, \\K\\ machines failing at rate
  \\\lambda\\ each and \\c\\ repairers: `lambda = (K:1) * lambda`,
  `mu = pmin(1:K, c) * mu`;

- M/M/\\\infty\\ queue truncated at \\K\\: `lambda = rep(lambda, K)`,
  `mu = (1:K) * mu`.

## References

Kulkarni, V. G. (2011). Introduction to Modeling and Analysis of
Stochastic Systems, 2nd ed. Springer. Chapter 7.

Gross, D., Shortle, J. F., Thompson, J. M. and Harris, C. M. (2008).
Fundamentals of Queueing Theory, 4th ed. Wiley.

## See also

[`birthDeath()`](birthDeath.md) for the discrete time version,
[`steadyStates()`](steadyStates.md), [ctmc](ctmc-class.md)

## Author

Mauricio Ricardo Delgado Quintero

## Examples

``` r
# M/M/3/10 queue: arrivals at rate 2, three servers of rate 1
queue <- birthDeathCTMC(lambda = rep(2, 10), mu = pmin(1:10, 3) * 1)
pi <- steadyStates(queue)
pi
#>             0         1         2         3         4         5         6
#> [1,] 0.113072 0.2261439 0.2261439 0.1507626 0.1005084 0.0670056 0.0446704
#>               7          8          9          10
#> [1,] 0.02978027 0.01985351 0.01323567 0.008823783
# mean number in the system and probability that an arrival is lost
sum(pi * 0:10)
#> [1] 2.710452
pi[, "10"]
#>          10 
#> 0.008823783 

# Five machines failing at rate 0.1 each, two repairers of rate 0.5
repair <- birthDeathCTMC(lambda = (5:1) * 0.1, mu = pmin(1:5, 2) * 0.5)
steadyStates(repair)
#>              0         1         2          3           4            5
#> [1,] 0.3927113 0.3927113 0.1570845 0.04712535 0.009425071 0.0009425071
```
