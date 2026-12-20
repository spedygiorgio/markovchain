# Structure, first passage times and spectrum of continuous time chains

Methods of the generics of discrete time chains for
[`ctmc`](ctmc-class.md) objects: the classification of states, hitting
probabilities, mean first passage and recurrence times, Kemeny's
constant and the spectral gap. They accept the generator in either
orientation (`byrow`).

## Usage

``` r
# S4 method for class 'ctmc'
communicatingClasses(object)

# S4 method for class 'ctmc'
recurrentClasses(object)

# S4 method for class 'ctmc'
transientClasses(object)

# S4 method for class 'ctmc'
transientStates(object)

# S4 method for class 'ctmc'
absorbingStates(object)

# S4 method for class 'ctmc'
is.irreducible(object)

# S4 method for class 'ctmc,character,character'
is.accessible(object, from, to)

# S4 method for class 'ctmc,missing,missing'
is.accessible(object, from, to)

# S4 method for class 'ctmc'
hittingProbabilities(
  object,
  targets = NULL,
  solver = c("direct", "bicgstab", "doubling"),
  tol = 1e-13,
  maxIter = 200
)

# S4 method for class 'ctmc,missing'
meanFirstPassageTime(object, destination)

# S4 method for class 'ctmc,character'
meanFirstPassageTime(object, destination)

# S4 method for class 'ctmc'
meanRecurrenceTime(object)

# S4 method for class 'ctmc'
kemenyConstant(object)

# S4 method for class 'ctmc'
spectralGap(object)

# S4 method for class 'ctmc'
relaxationTime(object)
```

## Arguments

- object:

  A [`ctmc`](ctmc-class.md) object.

- from, to:

  ([`is.accessible()`](is.accessible.md)) State names.

- targets, solver, tol, maxIter:

  Arguments of [`hittingProbabilities()`](hittingProbabilities.md)
  (`solver`, `tol` and `maxIter` are those of its `markovchain` method).

- destination:

  ([`meanFirstPassageTime()`](meanFirstPassageTime.md)) Optional
  character vector of states, the destination set. If missing, the
  matrix of the times between every pair of states is returned.

## Value

As for the `markovchain` methods of the same names, with times measured
in the time unit of the generator.

## Details

**Structure.** [`communicatingClasses()`](structuralAnalysis.md),
[`recurrentClasses()`](structuralAnalysis.md),
[`transientClasses()`](structuralAnalysis.md),
[`transientStates()`](structuralAnalysis.md),
[`absorbingStates()`](structuralAnalysis.md),
[`is.irreducible()`](is.irreducible.md),
[`is.accessible()`](is.accessible.md) and
[`hittingProbabilities()`](hittingProbabilities.md) depend only on which
jumps are possible, not on their rates, so they are those of the
embedded jump chain (see
[`generatorToTransitionMatrix()`](generatorToTransitionMatrix.md)), and
the methods call the ones of `markovchain` on it. A state is absorbing
when its exit rate is zero. The hitting probabilities of a set of states
are the same as those of the jump chain, since the chain visits the same
states in the same order.

**Times.** The methods below need an irreducible chain. With the
stationary distribution \\\pi\\ (\\\pi Q = 0\\) and \\H = (11'/n -
Q)^{-1}\\,

- [`meanFirstPassageTime()`](meanFirstPassageTime.md) returns the
  expected time to reach \\j\\ starting from \\i\\, \\m\_{ij} =
  (H\_{jj} - H\_{ij}) / \pi_j\\ for \\i \ne j\\ and 0 on the diagonal,
  in time units (not in steps, as for a `markovchain`). With a
  `destination` set it returns the expected time to reach any of its
  states from each of the other states, by solving \\-Q\_{TT} m = 1\\ on
  the remaining states \\T\\.

- [`meanRecurrenceTime()`](meanRecurrenceTime.md) returns, for each
  recurrent state, the expected time between leaving it and returning to
  it, \\1 / (\pi_i q_i)\\, with \\q_i\\ the exit rate and \\\pi\\ the
  stationary distribution of its class; `Inf` for an absorbing state,
  which is never left. The names are the recurrent states in the order
  of the chain.

- [`kemenyConstant()`](kemenyConstant.md) is \\\sum_j \pi_j m\_{ij}\\,
  which does not depend on \\i\\; it equals \\\mathrm{tr}(H) - 1\\, or
  the sum of \\-1/\lambda_k\\ over the non-zero eigenvalues of the
  generator.

- [`spectralGap()`](spectralGap.md) is \\-\mathrm{Re}\\\lambda_2\\, with
  \\\lambda_2\\ the eigenvalue of the generator with the largest real
  part after 0, and [`relaxationTime()`](relaxationTime.md) is its
  inverse (`Inf` if the gap is numerically zero). The distance to
  stationarity of an ergodic chain decays like \\e^{-\mathrm{gap}\\t}\\.

## See also

[`steadyStates()`](steadyStates.md),
[`meanAbsorptionTime()`](meanAbsorptionTime.md) and
[`expectedAbsorptionReward()`](ctmcAbsorption.md) for absorbing chains,
[`probabilityatT()`](probabilityatT.md).

Other continuous time Markov chains:
[`ExpectedTime()`](ExpectedTime.md), [`ctmcFit()`](ctmcFit.md),
[`ctmcFitPanel()`](ctmcFitPanel.md),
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

## Examples

``` r
# M/M/1/3 queue: arrival rate 1, service rate 2
Q <- matrix(c(-1, 1, 0, 0,
               2, -3, 1, 0,
               0, 2, -3, 1,
               0, 0, 2, -2), 4, byrow = TRUE,
            dimnames = list(0:3, 0:3))
queue <- new("ctmc", generator = Q, states = as.character(0:3), byrow = TRUE)
is.irreducible(queue)
#> [1] TRUE
meanFirstPassageTime(queue)         # e.g. time to fill an empty system
#>       0    1   2  3
#> 0 0.000 1.00 4.0 11
#> 1 0.875 0.00 3.0 10
#> 2 1.625 0.75 0.0  7
#> 3 2.125 1.25 0.5  0
meanFirstPassageTime(queue, "0")    # time to empty it
#>     1     2     3 
#> 0.875 1.625 2.125 
meanRecurrenceTime(queue)
#>     0     1     2     3 
#> 1.875 1.250 2.500 7.500 
kemenyConstant(queue)
#> [1] 1.533333
relaxationTime(queue)
#> [1] 1
```
