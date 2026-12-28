# Absorption times, probabilities and rewards of a continuous time Markov chain

For a continuous time Markov chain with absorbing states (states with
exit rate 0), the expected time until absorption
([`meanAbsorptionTime()`](meanAbsorptionTime.md)), the probability of
being absorbed in each absorbing state
([`absorptionProbabilities()`](absorptionProbabilities.md)), and the
expected reward accumulated until absorption when a reward is earned at
a given rate in each state (`expectedAbsorptionReward()`), from each
transient state.

## Usage

``` r
# S4 method for class 'ctmc'
meanAbsorptionTime(object)

# S4 method for class 'ctmc'
absorptionProbabilities(object)

expectedAbsorptionReward(C, rewards)
```

## Arguments

- rewards:

  Reward rates: a numeric vector with one element per state (named by
  the states, or in the order of `states(C)`); the rates of the
  absorbing states are not used.

- object, C:

  A [`ctmc`](ctmc-class.md) object with at least one absorbing state,
  which can be reached from every other state.

## Value

[`meanAbsorptionTime()`](meanAbsorptionTime.md) and
`expectedAbsorptionReward()`: a vector named by the transient states.
[`absorptionProbabilities()`](absorptionProbabilities.md): a matrix with
one row per transient state and one column per absorbing state.

## Details

Let \\Q_T\\ be the generator restricted to the transient states \\T\\
(the states that are not absorbing) and \\R\\ its block of rates from
\\T\\ to the absorbing states. The matrix \\N = -Q_T^{-1}\\ gives in
entry \\(i, j)\\ the expected total time spent in \\j\\ before
absorption when starting from \\i\\, so the mean absorption times are
\\N 1\\, the absorption probabilities \\N R\\, and the expected rewards
\\N r_T\\. The linear systems are solved directly, without inverting
\\Q_T\\. It is first checked that every transient state can reach an
absorbing state; otherwise \\Q_T\\ is singular and an error is given.

Every state with exit rate 0 counts as absorbing. In a generator
estimated from data this can include a state that the model lets the
chain leave, if all its rates were estimated at zero. The time to
absorption is then finite although the time to a given state, such as
death, is infinite with positive probability;
[`absorptionProbabilities()`](absorptionProbabilities.md) shows it, and
[`ctmcFitPanel()`](ctmcFitPanel.md) and
[`ctmcPanelProperties()`](ctmcPanelProperties.md) warn.

## References

Kulkarni, V. G. (2011). Introduction to Modeling and Analysis of
Stochastic Systems, 2nd ed. Springer. Section 6.6.

Norris, J. R. (1997). Markov Chains. Cambridge University Press. Section
3.3.

## See also

[`ExpectedTime()`](ExpectedTime.md); the methods for discrete time
chains, [`meanAbsorptionTime()`](meanAbsorptionTime.md) and
[`absorptionProbabilities()`](absorptionProbabilities.md).

## Author

Mauricio Ricardo Delgado Quintero

## Examples

``` r
# A machine that works (W), is degraded (D), or failed by wear (F1) or
# by a shock (F2); rates per year
states <- c("W", "D", "F1", "F2")
gen <- matrix(c(-0.6, 0.5, 0, 0.1,
                0.2, -1.5, 1, 0.3,
                0, 0, 0, 0,
                0, 0, 0, 0), nrow = 4, byrow = TRUE,
              dimnames = list(states, states))
machine <- new("ctmc", states = states, byrow = TRUE, generator = gen)
meanAbsorptionTime(machine)
#>   W   D 
#> 2.5 1.0 
absorptionProbabilities(machine)
#>      F1    F2
#> W 0.625 0.375
#> D 0.750 0.250
# profit of 10 a year when working and 4 when degraded
expectedAbsorptionReward(machine, c(W = 10, D = 4, F1 = 0, F2 = 0))
#>     W     D 
#> 21.25  5.50 
```
