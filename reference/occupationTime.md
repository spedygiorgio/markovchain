# Expected occupation times of a continuous time Markov chain

Computes the expected time that a continuous time Markov chain with
generator \\Q\\ spends in each state during \\\[0, t\]\\: the occupation
time matrix \$\$M(t) = \int_0^t P(s) \\ ds = \int_0^t \exp(s Q) \\
ds,\$\$ whose entry \\(i, j)\\ is the expected time spent in state `j`
up to time `t` when starting from state `i`, or one of its rows, or the
expected occupation times from an initial distribution. With a discount
rate \\\alpha \> 0\\ it computes the discounted occupation times
\$\$M\_\alpha(t) = \int_0^t e^{-\alpha s} \exp(s Q) \\ ds,\$\$ also over
an infinite horizon, \\t = \infty\\.

## Usage

``` r
occupationTime(C, t, x0, initDist, discount = 0)
```

## Arguments

- C:

  A [`ctmc`](ctmc-class.md) object.

- t:

  Time, a non-negative number; `Inf` is allowed when `discount > 0`.

- x0:

  Optional initial state, given by its index (position in `states(C)`)
  or its name.

- initDist:

  Optional initial distribution: a probability vector with one element
  per state, in the order of `states(C)`. At most one of `x0` and
  `initDist` may be given.

- discount:

  Discount rate \\\alpha\\, a non-negative number (default 0, no
  discounting): time spent at time \\s\\ is weighted by \\e^{-\alpha
  s}\\.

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

With a discount rate \\\alpha \> 0\\, \\Q\\ is replaced by \\Q - \alpha
I\\ in the block matrix, and each row of \\M\_\alpha(t)\\ sums to \\(1 -
e^{-\alpha t}) / \alpha\\. Over an infinite horizon, \\M\_\alpha(\infty)
= (\alpha I - Q)^{-1}\\, the resolvent of \\Q\\, computed by solving a
linear system; its rows sum to \\1 / \alpha\\. If a reward is earned at
rate \\r_j\\ while in state \\j\\,
`occupationTime(C, Inf, discount = alpha) %*% r` is the expected total
discounted reward from each initial state.

## References

Van Loan, C. F. (1978). Computing integrals involving the matrix
exponential. IEEE Transactions on Automatic Control 23(3), 395-404.

Kulkarni, V. G. (2011). Introduction to Modeling and Analysis of
Stochastic Systems, 2nd ed. Springer. Section 6.5.

## See also

[`probabilityatT()`](probabilityatT.md), whose value \\P(t)\\ is the
derivative of \\M(t)\\.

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
# discounted at rate 0.1, over [0, 2] and over an infinite horizon
occupationTime(ctmc, 2, x0 = "a", discount = 0.1)
#>         a         b         c         d 
#> 0.8886283 0.3762200 0.4182758 0.1295684 
occupationTime(ctmc, Inf, x0 = "a", discount = 0.1)
#>        a        b        c        d 
#> 1.429881 1.191567 1.649863 5.728689 
```
