# Build a continuous time Markov chain from events

Builds the [`ctmc`](ctmc-class.md) of a system described by several
variables (for example the number of customers in each station of a
network) from a list of events, each with the change it makes to the
variables and its rate, as these models are usually written: "a customer
arrives at rate \\\lambda\\, adding one to the first variable; each busy
server finishes at rate \\\mu\\, ...". The generator over all the states
of `space` is assembled from the events.

## Usage

``` r
ctmcFromEvents(
  space,
  events,
  outside = c("error", "drop"),
  sep = ",",
  name = "CTMC from events"
)
```

## Arguments

- space:

  The state space: a data frame or a matrix with one named column per
  variable and one row per state, the values being numbers (for example
  `expand.grid(x = 0:N, y = 0:N)`, keeping the rows with `x + y <= N`).

- events:

  A named list of events. Each event is a list with elements

  `change`

  :   The change of the state when the event occurs: a numeric vector
      with one element per variable (in the order of the columns of
      `space`, or named after them), or a function of the state
      returning one, for changes that depend on the state (such as "a
      vehicle takes `min(y, m)` items").

  `rate`

  :   The rate of the event: a non-negative number, or a function of the
      state returning one (for example `function(s) mu * s[["x"]]`).

  The functions receive the state as a named numeric vector.

- outside:

  What to do when an event of positive rate leads outside `space`:
  `"error"` (default), since it usually reveals a missing boundary
  condition, or `"drop"`, to ignore the event in that state (the event
  is blocked, as an arrival to a full system), which is the usual way to
  truncate an infinite state space.

- sep:

  Separator of the values of the variables in the state names.

- name:

  Name of the chain.

## Value

A [`ctmc`](ctmc-class.md) object stored by rows.

## Details

The rate from state \\s\\ to state \\s' \neq s\\ is the sum of the rates
of the events that lead from \\s\\ to \\s'\\; events that leave the
state unchanged (such as a vehicle arriving at an empty platform) do not
appear in the generator, and the diagonal makes each row sum to zero.
The states are named after the values of the variables joined by `sep`,
for instance `"2,1"`.

## References

Kulkarni, V. G. (2011). Introduction to Modeling and Analysis of
Stochastic Systems, 2nd ed. Springer. Chapter 6.

## See also

[`steadyStates()`](steadyStates.md),
[`probabilityatT()`](probabilityatT.md),
[`generatorToTransitionMatrix()`](generatorToTransitionMatrix.md)

## Author

Mauricio Ricardo Delgado Quintero

## Examples

``` r
# People dancing (x) and resting (y) in a zone of capacity 4: arrivals at
# rate 1, each dancer leaves at rate 0.2 and gets tired at rate 0.5, each
# resting person ends the rest at rate 1 and then dances again or leaves
# with probability 1/2.
N <- 4
space <- subset(expand.grid(x = 0:N, y = 0:N), x + y <= N)
events <- list(
  arrival = list(change = c(1, 0), rate = function(s) if (sum(s) < N) 1 else 0),
  leave   = list(change = c(-1, 0), rate = function(s) 0.2 * s[["x"]]),
  tired   = list(change = c(-1, 1), rate = function(s) 0.5 * s[["x"]]),
  back    = list(change = c(1, -1), rate = function(s) 0.5 * s[["y"]]),
  goHome  = list(change = c(0, -1), rate = function(s) 0.5 * s[["y"]])
)
zone <- ctmcFromEvents(space, events)
pi <- as.numeric(steadyStates(zone))
# mean number of people in the zone
sum(pi * rowSums(space))
#> [1] 2.524743
```
