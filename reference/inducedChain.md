# Markov chain induced by a policy of a Markov decision process

Builds the [`markovchain`](markovchain-class.md) followed by a Markov
decision process under a stationary deterministic policy: row `s` of its
transition matrix is row `s` of the matrix of the action the policy
takes in `s`. It lets an optimal policy, or a heuristic one such as an
\\(s, S)\\ inventory rule, be studied with
[`steadyStates()`](steadyStates.md),
[`meanFirstPassageTime()`](meanFirstPassageTime.md) and the other
methods for Markov chains.

## Usage

``` r
inducedChain(transitions, policy, states = NULL, name = "Induced MDP chain")
```

## Arguments

- transitions:

  A named list with one transition matrix per action, as in
  [`infiniteHorizonMDP()`](infiniteHorizonMDP.md).

- policy:

  The action taken in each state: a character vector of action names or
  an integer vector of action positions, with one element per state
  (matched to the states by name if it has names, otherwise by
  position), or the result of
  [`infiniteHorizonMDP()`](infiniteHorizonMDP.md).

- states:

  Optional names of the states, used when the matrices have no names.
  Defaults to the names of the matrices, or `1, ..., n`.

- name:

  Name of the chain.

## Value

A row-stochastic [`markovchain`](markovchain-class.md) object.

## See also

[`infiniteHorizonMDP()`](infiniteHorizonMDP.md),
[`finiteHorizonMDP()`](finiteHorizonMDP.md)

## Author

Mauricio Ricardo Delgado Quintero

## Examples

``` r
cond <- as.character(1:4)
keep <- matrix(c(0.5, 0.4, 0.1, 0,
                 0,   0.5, 0.4, 0.1,
                 0,   0,   0.6, 0.4,
                 0,   0,   0,   1), 4, byrow = TRUE, dimnames = list(cond, cond))
replace <- matrix(keep[1, ], 4, 4, byrow = TRUE, dimnames = list(cond, cond))
# replace only when the machine is in condition 4
rule <- inducedChain(list(keep = keep, replace = replace),
                     c("keep", "keep", "keep", "replace"))
rule
#> Induced MDP chain 
#>  A  4 - dimensional discrete Markov Chain defined by the following states: 
#>  1, 2, 3, 4 
#>  The transition matrix  (by rows)  is defined as follows: 
#>     1   2   3   4
#> 1 0.5 0.4 0.1 0.0
#> 2 0.0 0.5 0.4 0.1
#> 3 0.0 0.0 0.6 0.4
#> 4 0.5 0.4 0.1 0.0
#> 
steadyStates(rule)
#>              1         2         3         4
#> [1,] 0.1754386 0.2807018 0.3684211 0.1754386
```
