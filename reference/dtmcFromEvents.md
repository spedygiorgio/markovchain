# Build a discrete time Markov chain from events

The discrete time counterpart of
[`ctmcFromEvents()`](ctmcFromEvents.md): builds the
[`markovchain`](markovchain-class.md) of a system described by several
variables from a list of events, each with the change it makes to the
variables and its probability in one step, which may depend on the
state. At most one event occurs in each step; with the remaining
probability the state does not change.

## Usage

``` r
dtmcFromEvents(
  space,
  events,
  outside = c("error", "drop", "clamp"),
  sep = ",",
  name = "DTMC from events"
)
```

## Arguments

- space:

  The state space: a data frame or a matrix with one named column per
  variable and one row per state, the values being numbers.

- events:

  A named list of events. Each event is a list with elements

  `change`

  :   The change of the state when the event occurs: a numeric vector
      with one element per variable (in the order of the columns of
      `space`, or named after them), or a function of the state
      returning one.

  `prob`

  :   The probability of the event in one step: a number in \\\[0,
      1\]\\, or a function of the state returning one.

  The functions receive the state as a named numeric vector. In each
  state the probabilities of the events must add up to at most 1.

- outside:

  What to do when an event of positive probability leads outside
  `space`: `"error"` (default), since it usually reveals a missing
  boundary condition; `"drop"`, to block the event, so that the state
  does not change (as an arrival to a full system); or `"clamp"`, to
  move each variable to the nearest value between its minimum and
  maximum in `space` (as sales that cannot take a stock below zero), the
  resulting state having to be in `space`.

- sep:

  Separator of the values of the variables in the state names.

- name:

  Name of the chain.

## Value

A row-stochastic [`markovchain`](markovchain-class.md) object.

## Details

The probability of going from \\s\\ to \\s' \neq s\\ is the sum of the
probabilities of the events that lead from \\s\\ to \\s'\\; the
probability of staying in \\s\\ is one minus the sum of the others, so
it includes the events that leave the state unchanged and those blocked
or clamped to \\s\\. The states are named after the values of the
variables joined by `sep`, for instance `"2,1"`.

Independent changes in the same step (an arrival and a departure, say)
are written as one event per combination, with the product of the
probabilities.

## See also

[`ctmcFromEvents()`](ctmcFromEvents.md),
[`boundedRandomWalk()`](boundedRandomWalk.md),
[`thinningChain()`](thinningChain.md)

## Author

Mauricio Ricardo Delgado Quintero

## Examples

``` r
# Two machines, each up (1) or down (0): each machine that is up fails in
# a day with probability 0.1, and a single repairman fixes one machine
# that is down with probability 0.6 a day, the first one if both are down.
space <- expand.grid(m1 = 0:1, m2 = 0:1)
events <- list(
  fail1   = list(change = c(-1, 0), prob = function(s) 0.1 * s[["m1"]]),
  fail2   = list(change = c(0, -1), prob = function(s) 0.1 * s[["m2"]]),
  repair1 = list(change = c(1, 0), prob = function(s) if (s[["m1"]] == 0) 0.6 else 0),
  repair2 = list(change = c(0, 1),
                 prob = function(s) if (s[["m2"]] == 0 && s[["m1"]] == 1) 0.6 else 0)
)
machines <- dtmcFromEvents(space, events)
machines
#> DTMC from events 
#>  A  4 - dimensional discrete Markov Chain defined by the following states: 
#>  0,0, 1,0, 0,1, 1,1 
#>  The transition matrix  (by rows)  is defined as follows: 
#>     0,0 1,0 0,1 1,1
#> 0,0 0.4 0.6 0.0 0.0
#> 1,0 0.1 0.3 0.0 0.6
#> 0,1 0.1 0.0 0.3 0.6
#> 1,1 0.0 0.1 0.1 0.8
#> 
steadyStates(machines)
#>       0,0       1,0       0,1  1,1
#> [1,] 0.04 0.1371429 0.1028571 0.72

# Inventory of at most 3 units: a unit is sold with probability 0.3 a day
# and 2 units arrive with probability 0.2 (the excess is returned)
stock <- dtmcFromEvents(data.frame(units = 0:3), list(
  sale  = list(change = -1, prob = 0.3),
  order = list(change = 2, prob = 0.2)), outside = "clamp")
stock
#> DTMC from events 
#>  A  4 - dimensional discrete Markov Chain defined by the following states: 
#>  0, 1, 2, 3 
#>  The transition matrix  (by rows)  is defined as follows: 
#>     0   1   2   3
#> 0 0.8 0.0 0.2 0.0
#> 1 0.3 0.5 0.0 0.2
#> 2 0.0 0.3 0.5 0.2
#> 3 0.0 0.0 0.3 0.7
#> 
```
