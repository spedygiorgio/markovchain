# Check whether a continuous time Markov chain is ergodic

A finite continuous time Markov chain is ergodic, that is, it has a
unique stationary distribution \\\pi\\ and \\P(t) \to \mathbf{1}\pi\\ as
\\t \to \infty\\ from every initial state, if and only if it is
irreducible.

## Usage

``` r
is.CTMCergodic(ctmc)
```

## Arguments

- ctmc:

  A [`ctmc`](ctmc-class.md) object.

## Value

`TRUE` if the chain is ergodic, `FALSE` otherwise.

## Details

Unlike discrete time chains, no aperiodicity condition is needed: the
holding times are exponential, so \\P(t)\\ has positive diagonal for
every \\t \> 0\\ and a continuous time chain cannot be periodic, even
when its embedded jump chain is (a birth-death chain, for example).

## References

Norris, J. R. (1997). Markov Chains. Cambridge University Press.

## See also

[`is.CTMCirreducible()`](is.CTMCirreducible.md),
[`steadyStates()`](steadyStates.md)

Other continuous time Markov chains:
[`ExpectedTime()`](ExpectedTime.md), [`ctmcAnalysis`](ctmcAnalysis.md),
[`ctmcFit()`](ctmcFit.md), [`ctmcFitPanel()`](ctmcFitPanel.md),
[`ctmcPanelProperties()`](ctmcPanelProperties.md),
[`freq2Generator()`](freq2Generator.md),
[`generatorToTransitionMatrix()`](generatorToTransitionMatrix.md),
[`impreciseProbabilityatT()`](impreciseProbabilityatT.md),
[`is.CTMCirreducible()`](is.CTMCirreducible.md),
[`is.TimeReversible()`](is.TimeReversible.md),
[`occupationTime()`](occupationTime.md),
[`probabilityatT()`](probabilityatT.md), [`rctmc()`](rctmc.md),
[`transition2Generator()`](transition2Generator.md)

## Author

Mauricio Ricardo Delgado Quintero

## Examples

``` r
energyStates <- c("sigma", "sigma_star")
gen <- matrix(c(-3, 3, 1, -1), nrow = 2, byrow = TRUE,
              dimnames = list(energyStates, energyStates))
molecularCTMC <- new("ctmc", states = energyStates, byrow = TRUE,
                     generator = gen, name = "Molecular Transition Model")
is.CTMCergodic(molecularCTMC)
#> [1] TRUE

# an absorbing state makes the chain non ergodic
absorbing <- matrix(c(-1, 1, 0, 0), nrow = 2, byrow = TRUE,
                    dimnames = list(energyStates, energyStates))
is.CTMCergodic(new("ctmc", states = energyStates, byrow = TRUE,
                   generator = absorbing))
#> [1] FALSE
```
