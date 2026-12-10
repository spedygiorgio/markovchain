# Build the embedded Markov chain of an M/G/1/K or GI/M/1/K queue

Constructs the [`markovchain`](markovchain-class.md) embedded in a
single server queue with capacity \\K\\ (customers in the system,
including the one in service; arrivals that find it full are lost):

- M/G/1/K:

  Poisson arrivals at rate `rate` and general service times, observed
  just after each departure. The state is the number of customers left
  behind, \\0, \ldots, K - 1\\.

- GI/M/1/K:

  General interarrival times and exponential service at rate `rate`,
  observed just before each arrival. The state is the number of
  customers the arrival finds, \\0, \ldots, K\\.

## Usage

``` r
embeddedQueueChain(
  type = c("M/G/1", "GI/M/1"),
  rate,
  distribution,
  capacity,
  states = NULL,
  name = NULL
)
```

## Arguments

- type:

  `"M/G/1"` (default) or `"GI/M/1"`.

- rate:

  The rate of the exponential side: the arrival rate \\\lambda\\ for
  `"M/G/1"`, the service rate \\\mu\\ for `"GI/M/1"`.

- distribution:

  The distribution of the general times (service times for `"M/G/1"`,
  interarrival times for `"GI/M/1"`), in one of three forms: a positive
  number, for deterministic times; a numeric vector of probabilities
  named by the possible times (for example `c("1" = 0.5, "3" = 0.5)`),
  for a discrete distribution; or a function returning the density at
  `t` (vectorized), for a continuous distribution on \\(0, \infty)\\,
  such as `function(t) dgamma(t, 2, 4)`.

- capacity:

  The capacity \\K\\, a positive integer.

- states:

  An optional character vector of state names. Defaults to the numbers
  of customers.

- name:

  Name of the chain.

## Value

A row-stochastic [`markovchain`](markovchain-class.md) object, on
`capacity` states for `"M/G/1"` and `capacity + 1` states for
`"GI/M/1"`.

## Details

The probability of \\k\\ Poisson events (arrivals in an M/G/1 queue,
potential service completions in a GI/M/1 queue) during one general time
\\T\\ is \$\$w_k = E\left\[ e^{-\nu T} (\nu T)^k / k! \right\],\$\$ with
\\\nu\\ = `rate`, computed exactly for deterministic and discrete times
and with [`stats::integrate()`](https://rdrr.io/r/stats/integrate.html)
for densities.

In the M/G/1/K chain, from \\i \ge 1\\ the next departure leaves
\\\min(i - 1 + A, K - 1)\\ customers, \\A\\ being the arrivals during
the service, and from 0 it leaves \\\min(A, K - 1)\\. In the GI/M/1/K
chain, an arrival that finds \\i\\ customers leaves \\n = \min(i + 1,
K)\\, and the next one finds \\n\\ minus the services completed in
between, at most \\n\\. The last column (the full system), respectively
the first (the empty system), is computed as one minus the rest of the
row, so the rows sum to 1 exactly and the error of the integration only
affects the other entries.

## References

Kulkarni, V. G. (2011). Introduction to Modeling and Analysis of
Stochastic Systems, 2nd ed. Springer. Section 7.6.

Gross, D., Shortle, J. F., Thompson, J. M. and Harris, C. M. (2008).
Fundamentals of Queueing Theory, 4th ed. Wiley. Chapter 6.

## See also

[`birthDeathCTMC()`](birthDeathCTMC.md) for the M/M/1/K queue in
continuous time, [`steadyStates()`](steadyStates.md).

## Author

Mauricio Ricardo Delgado Quintero

## Examples

``` r
# M/D/1/5: arrivals at rate 0.8 an hour, services of exactly 1 hour
md1 <- embeddedQueueChain("M/G/1", rate = 0.8, distribution = 1, capacity = 5)
md1
#> M/G/1/5 embedded chain 
#>  A  5 - dimensional discrete Markov Chain defined by the following states: 
#>  0, 1, 2, 3, 4 
#>  The transition matrix  (by rows)  is defined as follows: 
#>          0         1         2          3           4
#> 0 0.449329 0.3594632 0.1437853 0.03834274 0.009079858
#> 1 0.449329 0.3594632 0.1437853 0.03834274 0.009079858
#> 2 0.000000 0.4493290 0.3594632 0.14378527 0.047422596
#> 3 0.000000 0.0000000 0.4493290 0.35946317 0.191207865
#> 4 0.000000 0.0000000 0.0000000 0.44932896 0.550671036
#> 
steadyStates(md1)
#>              0         1         2         3          4
#> [1,] 0.2365814 0.2899401 0.2240565 0.1509148 0.09850727

# M/G/1/10 with Erlang-2 service times of mean 1/2 hour
mg1 <- embeddedQueueChain("M/G/1", rate = 1.5,
                          distribution = function(t) dgamma(t, shape = 2, rate = 4),
                          capacity = 10)

# GI/M/1/4: interarrival times of 1 or 3 minutes, services at rate 0.6
gim1 <- embeddedQueueChain("GI/M/1", rate = 0.6,
                           distribution = c("1" = 0.5, "3" = 0.5), capacity = 4)
steadyStates(gim1)
#>              0         1         2       3          4
#> [1,] 0.3479334 0.2582984 0.1889917 0.13166 0.07311653
```
