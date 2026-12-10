# Infinite horizon Markov decision processes

Solves a stationary Markov decision process over an infinite horizon,
with the same input as [`finiteHorizonMDP()`](finiteHorizonMDP.md): the
expected total discounted reward is maximized (`type = "discounted"`),
solving the Bellman equation \$\$v(s) = \max\_{a \in A(s)} \left\\ r(s,
a) + \delta \sum\_{s'} p(s' \mid s, a) \\ v(s') \right\\,\$\$ or the
long run average reward per period (`type = "average"`), solving \$\$g +
h(s) = \max\_{a \in A(s)} \left\\ r(s, a) + \sum\_{s'} p(s' \mid s, a)
\\ h(s') \right\\.\$\$ With `criterion = "min"` the rewards are costs
and the maximum is replaced by a minimum.

This function is experimental: its arguments and the structure of its
result may change in future versions.

## Usage

``` r
infiniteHorizonMDP(
  transitions,
  rewards,
  discount,
  type = c("discounted", "average"),
  method = c("policy", "value"),
  criterion = c("max", "min"),
  tol = 1e-08,
  maxIter = 10000
)
```

## Arguments

- transitions:

  A named list with one square matrix per action, whose row `s` is the
  distribution of the next state when the action is taken in state `s`;
  [`markovchain`](markovchain-class.md) objects and sparse matrices
  (from the `Matrix` package) are accepted. Matrices with row and column
  names are matched by state name, and it is an error if their names are
  not the same set of states; matrices without names are matched by
  position. The names of the actions are those of the list.

- rewards:

  The immediate rewards: a matrix with one row per state and one column
  per action, matched to the actions by name if it has column names and
  to the states by name if it and the matrices have row names, otherwise
  by position. A reward `NA`, or `-Inf` when maximizing (`Inf` when
  minimizing), means that the action is not allowed in that state: its
  row of the transition matrix is then ignored, and may be zero.

- discount:

  Discount factor \\\delta\\ in \\\[0, 1)\\, for `type = "discounted"`.

- type:

  `"discounted"` (default) for the expected total discounted reward, or
  `"average"` for the long run average reward per period.

- method:

  `"policy"` (default) for policy iteration, or `"value"` for value
  iteration (relative value iteration with `type = "average"`).

- criterion:

  `"max"` (default) to maximize rewards, or `"min"` to minimize costs.

- tol:

  For value iteration, the tolerance of the stopping rule (see Details).
  Also the tolerance for the rows of the transition matrices of allowed
  actions to sum to 1.

- maxIter:

  Maximum number of iterations.

## Value

A list with elements

- value:

  With `type = "discounted"`, the optimal expected total discounted
  reward (or cost) from each state, a named vector.

- gain, bias:

  With `type = "average"`, the optimal average reward (or cost) per
  period and the bias (relative values) of each state, with the bias of
  the first state equal to 0.

- policy:

  The optimal action in each state, a named character vector.

- iterations, converged:

  The number of iterations and whether the stopping rule was met before
  `maxIter`.

- type, method, criterion, discount:

  The arguments.

## Details

Policy iteration (Puterman 1994, Sections 6.4 and 8.6) evaluates the
current policy exactly, solving \\(I - \delta P\_\pi) v = r\_\pi\\, or,
with `type = "average"`, \\g 1 + (I - P\_\pi) h = r\_\pi\\ with \\h\\ of
the first state equal to 0, and improves it greedily, keeping the
current action when it is still optimal; it ends in a finite number of
iterations with an optimal policy and its exact value. The average
reward case assumes a unichain model (every stationary policy has a
single recurrent class); otherwise the evaluation system may be singular
and an error is given.

Value iteration (Section 6.3) stops when \\\max_s \|v\_{k+1}(s) -
v_k(s)\| \< \epsilon (1 - \delta) / (2 \delta)\\, with \\\epsilon\\ =
`tol`, which guarantees that the returned policy is \\\epsilon\\-optimal
and that the returned values are within \\\epsilon / 2\\ of the optimal
ones. Relative value iteration (Section 8.5.5) is applied to the
aperiodic transformation \\\tilde P = (P + I) / 2\\, \\\tilde r = r /
2\\, which has the same optimal policies and half the gain, and stops
when the span of \\v\_{k+1} - v_k\\ is less than `tol`.

The optimal policy can be turned into a Markov chain with
[`inducedChain()`](inducedChain.md), to study it with the methods for
[`markovchain`](markovchain-class.md) objects.

## References

Puterman, M. L. (1994). Markov Decision Processes: Discrete Stochastic
Dynamic Programming. Wiley. Chapters 6 and 8.

Howard, R. A. (1960). Dynamic Programming and Markov Processes. MIT
Press.

## See also

[`finiteHorizonMDP()`](finiteHorizonMDP.md) for a finite number of
epochs, possibly non-homogeneous; [`inducedChain()`](inducedChain.md).

## Author

Mauricio Ricardo Delgado Quintero

## Examples

``` r
# Puterman (1994), Section 3.1: in state s1 action a1 earns 5 and moves to
# s1 or s2 with probability 1/2, action a2 earns 10 and moves to s2;
# s2 only allows a1, earns -1 and stays.
states <- c("s1", "s2")
a1 <- matrix(c(0.5, 0.5, 0, 1), 2, byrow = TRUE, dimnames = list(states, states))
a2 <- matrix(c(0, 1, 0, 0), 2, byrow = TRUE, dimnames = list(states, states))
rewards <- cbind(a1 = c(5, -1), a2 = c(10, NA))
infiniteHorizonMDP(list(a1 = a1, a2 = a2), rewards, discount = 0.95)
#> $value
#>         s1         s2 
#>  -8.571429 -20.000000 
#> 
#> $policy
#>   s1   s2 
#> "a1" "a1" 
#> 
#> $iterations
#> [1] 2
#> 
#> $converged
#> [1] TRUE
#> 
#> $type
#> [1] "discounted"
#> 
#> $method
#> [1] "policy"
#> 
#> $criterion
#> [1] "max"
#> 
#> $discount
#> [1] 0.95
#> 
infiniteHorizonMDP(list(a1 = a1, a2 = a2), rewards, discount = 0.95,
                   method = "value")
#> $value
#>         s1         s2 
#>  -8.571429 -20.000000 
#> 
#> $policy
#>   s1   s2 
#> "a1" "a1" 
#> 
#> $iterations
#> [1] 432
#> 
#> $converged
#> [1] TRUE
#> 
#> $type
#> [1] "discounted"
#> 
#> $method
#> [1] "value"
#> 
#> $criterion
#> [1] "max"
#> 
#> $discount
#> [1] 0.95
#> 

# Machine replacement, minimizing the average cost per period: a machine
# in condition 1 (new) to 4 (bad) is kept or replaced by a new one.
cond <- as.character(1:4)
keep <- matrix(c(0.5, 0.4, 0.1, 0,
                 0,   0.5, 0.4, 0.1,
                 0,   0,   0.6, 0.4,
                 0,   0,   0,   1), 4, byrow = TRUE, dimnames = list(cond, cond))
replace <- matrix(keep[1, ], 4, 4, byrow = TRUE, dimnames = list(cond, cond))
costs <- cbind(keep = c(0, 10, 30, 80), replace = 40)
sol <- infiniteHorizonMDP(list(keep = keep, replace = replace), costs,
                          type = "average", criterion = "min")
sol
#> $gain
#> [1] 15.55556
#> 
#> $bias
#>        1        2        3        4 
#>  0.00000 28.88889 40.00000 40.00000 
#> 
#> $policy
#>         1         2         3         4 
#>    "keep"    "keep" "replace" "replace" 
#> 
#> $iterations
#> [1] 2
#> 
#> $converged
#> [1] TRUE
#> 
#> $type
#> [1] "average"
#> 
#> $method
#> [1] "policy"
#> 
#> $criterion
#> [1] "min"
#> 
steadyStates(inducedChain(list(keep = keep, replace = replace), sol))
#>              1         2         3          4
#> [1,] 0.2777778 0.4444444 0.2333333 0.04444444
```
