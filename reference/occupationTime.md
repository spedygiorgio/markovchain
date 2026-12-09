# Expected occupation times of a continuous time Markov chain

Computes the expected time that a continuous time Markov chain with
generator \\Q\\ spends in each state during \\\[0, t\]\\: the occupation
time matrix \$\$M(t) = \int_0^t P(s) \\ ds = \int_0^t \exp(s Q) \\
ds,\$\$ whose entry \\(i, j)\\ is the expected time spent in state `j`
up to time `t` when starting from state `i`, or one of its rows, or the
expected occupation times from an initial distribution.

## Usage

``` r
occupationTime(C, t, x0, initDist)
```

## Arguments

- C:

  A [`ctmc`](ctmc-class.md) object.

- t:

  Time, a non-negative number.

- x0:

  Optional initial state, given by its index (position in `states(C)`)
  or its name.

- initDist:

  Optional initial distribution: a probability vector with one element
  per state, in the order of `states(C)`. At most one of `x0` and
  `initDist` may be given.

## Value

Without `x0` and `initDist`, the matrix \\M(t)\\, with the states as
dimnames. With `x0`, row `x0` of that matrix, a named vector: the
expected time spent in each state up to time `t` when starting from
`x0`. With `initDist`, the named vector `initDist %*% M(t)`.

## Details

The integral is computed exactly, up to rounding error, as the upper
right block of the exponential of the block matrix
\$\$\left(\begin{array}{cc} Q & I \\ 0 & 0 \end{array}\right) t\$\$ (Van
Loan 1978), with
[`expm::expm()`](https://rdrr.io/pkg/expm/man/expm.html). No
diagonalization or inversion of \\Q\\ is needed, so absorbing states and
reducible chains are handled.

Each row of \\M(t)\\ sums to `t`, and for an irreducible chain \\M(t) /
t\\ tends, as `t` grows, to a matrix whose rows are the stationary
distribution ([`steadyStates()`](steadyStates.md)).

## References

Van Loan, C. F. (1978). Computing integrals involving the matrix
exponential. IEEE Transactions on Automatic Control 23(3), 395-404.

Kulkarni, V. G. (2011). Introduction to Modeling and Analysis of
Stochastic Systems, 2nd ed. Springer. Section 6.5.

## See also

[`probabilityatT()`](probabilityatT.md), whose value \\P(t)\\ is the
derivative of \\M(t)\\.

Other continuous time Markov chains:
[`ExpectedTime()`](ExpectedTime.md), [`ctmcFit()`](ctmcFit.md),
[`freq2Generator()`](freq2Generator.md),
[`generatorToTransitionMatrix()`](generatorToTransitionMatrix.md),
[`impreciseProbabilityatT()`](impreciseProbabilityatT.md),
[`is.CTMCirreducible()`](is.CTMCirreducible.md),
[`is.TimeReversible()`](is.TimeReversible.md),
[`probabilityatT()`](probabilityatT.md), [`rctmc()`](rctmc.md),
[`transition2Generator()`](transition2Generator.md)

## Author

Mauricio Ricardo Delgado Quintero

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
occupationTime(ctmc, 2)
#>           a          b          c         d
#> a 0.9566821 0.42272841 0.47111175 0.1494778
#> b 0.2113642 1.33102713 0.07257501 0.3850337
#> c 0.1570373 0.04838334 1.51225605 0.2823234
#> d 0.0000000 0.00000000 0.00000000 2.0000000
occupationTime(ctmc, 2, x0 = "a")
#>         a         b         c         d 
#> 0.9566821 0.4227284 0.4711118 0.1494778 
occupationTime(ctmc, 2, initDist = c(0.5, 0.5, 0, 0))
#>         a         b         c         d 
#> 0.5840231 0.8768778 0.2718434 0.2672557 
```
