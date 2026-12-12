# Finite horizon Markov decision processes by backward induction

Solves a finite horizon Markov decision process (stochastic dynamic
programming), possibly non-homogeneous: the transition probabilities and
the rewards may change from one decision epoch to the next. The optimal
values and an optimal policy are computed by backward induction on the
Bellman equations \$\$v_t(s) = \max\_{a \in A(s)} \left\\ r_t(s, a) +
\delta \sum\_{s'} p_t(s' \mid s, a) \\ v\_{t+1}(s') \right\\, \quad t =
T, \dots, 1,\$\$ with \\v\_{T+1}\\ the terminal value. With
`criterion = "min"` the rewards are costs and the maximum is replaced by
a minimum.

This function is experimental: its arguments and the structure of its
result may change in future versions.

## Usage

``` r
finiteHorizonMDP(
  transitions,
  rewards,
  horizon,
  discount = 1,
  terminalValue = 0,
  tol = sqrt(.Machine$double.eps),
  criterion = c("max", "min")
)
```

## Arguments

- transitions:

  The transition probabilities, in one of three forms:

  - a named list with one square matrix per action, whose row `s` is the
    distribution of the next state when the action is taken in state `s`
    (a homogeneous process, the same at every epoch);
    [`markovchain`](markovchain-class.md) objects are accepted in place
    of the matrices;

  - a list of `horizon` such lists, element `t` being used at epoch `t`
    (a non-homogeneous process);

  - a function of the epoch `t` returning such a list.

  All the matrices have the same states. Matrices with row and column
  names (such as `markovchain` objects) are matched by state name and
  reordered to the states of the first action of epoch 1, and it is an
  error if their names are not the same set of states; matrices without
  names are matched by position. The names of the actions are those of
  the list.

- rewards:

  The immediate rewards, in one of three forms: a matrix with one row
  per state and one column per action (columns matched to the actions by
  name, if named, otherwise by position; rows matched to the states by
  name when both have names, otherwise by position), a list of `horizon`
  such matrices, or a function of the epoch `t` returning one. A reward
  `NA`, or `-Inf` when maximizing (`Inf` when minimizing), means that
  the action is not allowed in that state at that epoch: its row of the
  transition matrix is then ignored, and may be zero.

- horizon:

  The number of decision epochs \\T\\. It can be omitted when
  `transitions` or `rewards` is a list of epochs, whose length is then
  used.

- discount:

  Discount factor \\\delta\\, a number in \\(0, 1\]\\ (default 1, no
  discounting).

- terminalValue:

  Value \\v\_{T+1}\\ of each state after the last epoch (salvage value):
  a single number or a vector with one element per state, matched to the
  states by name when both have names, otherwise by position. Default 0.

- tol:

  Tolerance for the rows of the transition matrices of allowed actions
  to sum to 1.

- criterion:

  `"max"` (default) to maximize expected total rewards, or `"min"` to
  minimize expected total costs, `rewards` and `terminalValue` being
  then costs.

## Value

A list with elements

- value:

  A matrix with one row per state and `horizon + 1` columns: column `t`
  is the optimal expected total (discounted) reward, or cost with
  `criterion = "min"`, from epoch `t` to the end, \\v_t\\; column
  `horizon + 1` is `terminalValue`.

- policy:

  A character matrix with one row per state and `horizon` columns: the
  optimal action in each state at each epoch.

- discount, horizon, criterion:

  The arguments.

## Details

Every state must have at least one allowed action at every epoch. When
several actions attain the optimum (up to rounding error,
`sqrt(.Machine$double.eps)` relative), the first one, in the order of
the actions, is returned in `policy`; all of them are optimal.

The cost of each epoch is one product of a transition matrix by the
value vector per action, so sparse matrices (from the `Matrix` package)
can be used for large state spaces.

## References

Puterman, M. L. (1994). Markov Decision Processes: Discrete Stochastic
Dynamic Programming. Wiley. Chapter 4.

Bellman, R. (1957). Dynamic Programming. Princeton University Press.

## Author

Mauricio Ricardo Delgado Quintero

## Examples

``` r
# A machine is "good", "worn" or "broken". Each period it can be run
# ("run") or repaired ("repair"); running a broken machine is not allowed.
# Wear accelerates after epoch 3, so the process is non-homogeneous.
states <- c("good", "worn", "broken")
runEarly <- matrix(c(0.8, 0.2, 0,
                     0,   0.7, 0.3,
                     0,   0,   1), 3, byrow = TRUE,
                   dimnames = list(states, states))
runLate <- matrix(c(0.6, 0.3, 0.1,
                    0,   0.5, 0.5,
                    0,   0,   1), 3, byrow = TRUE,
                  dimnames = list(states, states))
repair <- matrix(c(1, 0, 0), 3, 3, byrow = TRUE,
                 dimnames = list(states, states))
transitions <- function(t) {
  list(run = if (t <= 3) runEarly else runLate, repair = repair)
}
rewards <- cbind(run = c(10, 6, NA), repair = c(-5, -5, -8))
sol <- finiteHorizonMDP(transitions, rewards, horizon = 6)
sol$policy
#>        1        2        3        4        5        6       
#> good   "run"    "run"    "run"    "run"    "run"    "run"   
#> worn   "repair" "repair" "run"    "repair" "run"    "run"   
#> broken "repair" "repair" "repair" "repair" "repair" "repair"
sol$value[, 1]
#>    good    worn  broken 
#> 44.8688 32.3560 29.3560 
```
