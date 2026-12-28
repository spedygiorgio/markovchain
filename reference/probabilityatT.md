# Transition probabilities of a continuous time Markov chain at time t

Computes the transition matrix \\P(t) = \exp(t Q)\\ of a continuous time
Markov chain with generator \\Q\\, or one of its rows.

## Usage

``` r
probabilityatT(
  C,
  t,
  x0,
  useRCpp = TRUE,
  method = c("expm", "uniformization"),
  epsilon = 1e-10
)
```

## Arguments

- C:

  A [`ctmc`](ctmc-class.md) object.

- t:

  Time, a non-negative number.

- x0:

  Optional initial state, given by its index (position in `states(C)`)
  or its name.

- useRCpp:

  Logical: compute the matrix exponential in C++ (default) or with
  [`expm::expm()`](https://rdrr.io/pkg/expm/man/expm.html)? Only used
  with `method = "expm"`.

- method:

  `"expm"` (default) for the matrix exponential, or `"uniformization"`.

- epsilon:

  Truncation error of the Poisson series when
  `method = "uniformization"`.

## Value

Without `x0`, the matrix \\P(t)\\, with the states as dimnames, whose
entry \\(i, j)\\ is the probability of being in state `j` at time `t`
when starting from `i`. With `x0`, row `x0` of that matrix: the
distribution of the state at time `t` when starting from `x0`.

## Details

With `method = "uniformization"`, \\P(t)\\ is computed as \$\$P(t) =
\sum\_{k \ge 0} e^{-qt} \frac{(qt)^k}{k!} \hat{P}^k, \qquad \hat{P} =
I + Q / q,\$\$ where \\q = \max_i \|Q\_{ii}\|\\, and the series is
truncated when the remaining Poisson mass is below `epsilon`, so every
entry is within `epsilon` of the exact value. All the terms are
non-negative, so the result is a proper stochastic matrix even for stiff
generators; the number of terms grows with \\qt\\.

## References

Dobrow, R. P. (2016). Introduction to Stochastic Processes with R.
Wiley.

Stewart, W. J. (2009). Probability, Markov Chains, Queues, and
Simulation. Princeton University Press.

## See also

Other continuous time Markov chains:
[`ExpectedTime()`](ExpectedTime.md), [`ctmcAnalysis`](ctmcAnalysis.md),
[`ctmcFit()`](ctmcFit.md), [`ctmcFitPanel()`](ctmcFitPanel.md),
[`ctmcPanelProperties()`](ctmcPanelProperties.md),
[`freq2Generator()`](freq2Generator.md),
[`generatorToTransitionMatrix()`](generatorToTransitionMatrix.md),
[`impreciseProbabilityatT()`](impreciseProbabilityatT.md),
[`is.CTMCergodic()`](is.CTMCergodic.md),
[`is.CTMCirreducible()`](is.CTMCirreducible.md),
[`is.TimeReversible()`](is.TimeReversible.md),
[`occupationTime()`](occupationTime.md), [`rctmc()`](rctmc.md),
[`transition2Generator()`](transition2Generator.md)

## Author

Vandit Jain; uniformization by Mauricio Ricardo Delgado Quintero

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
probabilityatT(ctmc, 1)
#>            a          b         c          d
#> a 0.41546882 0.24714119 0.2703605 0.06702946
#> b 0.12357060 0.63939068 0.0348290 0.20220972
#> c 0.09012017 0.02321933 0.7411205 0.14553997
#> d 0.00000000 0.00000000 0.0000000 1.00000000
probabilityatT(ctmc, 1, x0 = 1)
#> [1] 0.41546882 0.24714119 0.27036052 0.06702946
probabilityatT(ctmc, 1, method = "uniformization")
#>            a          b         c          d
#> a 0.41546882 0.24714119 0.2703605 0.06702946
#> b 0.12357060 0.63939068 0.0348290 0.20220972
#> c 0.09012017 0.02321933 0.7411205 0.14553997
#> d 0.00000000 0.00000000 0.0000000 1.00000000
```
