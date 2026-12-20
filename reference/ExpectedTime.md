# Expected hitting time of a state in a continuous time Markov chain

Expected time for a continuous time Markov chain started in state `i` to
reach state `j` for the first time, or, if `j` is a set of states, to
reach any of them.

## Usage

``` r
ExpectedTime(C, i, j, useRCpp = TRUE)
```

## Arguments

- C:

  A [`ctmc`](ctmc-class.md) object.

- i:

  Starting state, given by its index (position in `states(C)`) or its
  name. If missing, the expected hitting times from every state are
  returned.

- j:

  Target state, or a vector of target states, given by their indices or
  names.

- useRCpp:

  Logical: solve the linear system in C++ (default) or with
  [`base::solve()`](https://rdrr.io/r/base/solve.html)?

## Value

With `i`, a number, the expected hitting time of `j` from `i` (0 if `i`
is in `j`). Without `i`, a named vector with the expected hitting time
from each state.

## Details

The expected hitting times \\m_k\\ of the set \\J\\ from the states \\k
\notin J\\ solve \\\sum\_{l \notin J} Q\_{kl} m_l = -1\\ (Norris 1997,
Section 3.3), and \\m_k = 0\\ for \\k \in J\\. Every state outside `j`
must have a positive exit rate, otherwise an error is given; the times
are finite only if `j` is reachable from every state, otherwise the
system is singular. With `j` the absorbing states of an absorbing chain
these are the mean absorption times
([`meanAbsorptionTime()`](meanAbsorptionTime.md)).

## References

Norris, J. R. (1997). Markov Chains. Cambridge University Press.

## See also

Other continuous time Markov chains: [`ctmcAnalysis`](ctmcAnalysis.md),
[`ctmcFit()`](ctmcFit.md), [`ctmcFitPanel()`](ctmcFitPanel.md),
[`ctmcPanelProperties()`](ctmcPanelProperties.md),
[`freq2Generator()`](freq2Generator.md),
[`generatorToTransitionMatrix()`](generatorToTransitionMatrix.md),
[`impreciseProbabilityatT()`](impreciseProbabilityatT.md),
[`is.CTMCergodic()`](is.CTMCergodic.md),
[`is.CTMCirreducible()`](is.CTMCirreducible.md),
[`is.TimeReversible()`](is.TimeReversible.md),
[`occupationTime()`](occupationTime.md),
[`probabilityatT()`](probabilityatT.md), [`rctmc()`](rctmc.md),
[`transition2Generator()`](transition2Generator.md)

## Author

Vandit Jain; sets of target states and names by Mauricio Ricardo Delgado
Quintero

## Examples

``` r
states <- c("a", "b", "c", "d")
gen <- matrix(c(-1, 1/2, 1/2, 0,
                1/4, -1/2, 0, 1/4,
                1/6, 0, -1/3, 1/6,
                0, 0, 0, 0), nrow = 4, byrow = TRUE,
              dimnames = list(states, states))
ctmc <- new("ctmc", states = states, byrow = TRUE, generator = gen,
            name = "testctmc")
ExpectedTime(ctmc, 1, 4) # from "a" to the absorbing state "d"
#> [1] 7
ExpectedTime(ctmc, "a", c("c", "d")) # from "a" to "c" or "d"
#> [1] 2.666667
ExpectedTime(ctmc, j = "d") # from every state
#>   a   b   c   d 
#> 7.0 5.5 6.5 0.0 
```
