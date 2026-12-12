# Analytical parameter sensitivity of Markov chains

Analytical parameter sensitivity of Markov chains

## Usage

``` r
markovSensitivity(
  object,
  statistic = "steadyStates",
  horizon = NULL,
  rewards = NULL,
  discount = NULL,
  structuralZeros = NULL,
  reference = NULL
)

markovElasticity(object, statistic = "steadyStates", ...)

markovConditionNumber(object, statistic = "steadyStates", ...)
```

## Arguments

- object:

  A markovchain or ctmc.

- statistic:

  One of the names in Details.

- horizon:

  Nonnegative number of steps (integer) or elapsed time.

- rewards:

  Finite state rewards or reward rates in state order or named by state.

- discount:

  DTMC discount factor in \[0,1) or positive CTMC discount rate.

- structuralZeros:

  Logical matrix in source-by-destination order. By default all zeros
  are fixed. FALSE at a zero permits a one-sided perturbation.

- reference:

  Optional DTMC balancing destination per row, as state names.

- ...:

  Arguments passed to markovSensitivity.

## Value

markovSensitivity returns a list containing value, jacobian (outputs in
column-major order by free parameter), parameters and diagnostics
including reducibility, boundary flags and reciprocal condition
estimates for linear systems (row-scaled for CTMC absorption).
markovElasticity returns the Jacobian scaled by parameter over output
(NA for zero outputs). markovConditionNumber returns the maximum
absolute row sum of that matrix, the worst relative componentwise
amplification (NA if any output is zero). All are local and depend on
the chosen coordinates. This is the componentwise relative condition
number in the infinity norm for these coordinates. It differs from the
norm-wise perturbation bounds compared by Cho and Meyer (2001).

## Details

For a DTMC, increase a free probability and decrease the reference in
its row equally. The default is the diagonal if positive, otherwise the
largest probability (ties in state order). Choose another positive
reference to expose its derivative. For a CTMC increase an off-diagonal
rate and decrease the diagonal. Absorption statistics fix absorbing
rows. This measures model parameter sensitivity, unrelated to
differential privacy.

steadyStates requires a unique stationary law. meanFirstPassageTime
(zero diagonal), kemenyConstant and entropyRate require irreducibility.
Entropy uses bits per step or CTMC path entropy per unit time relative
to counting measure on jump destinations and Lebesgue measure on ordered
jump times. Its value depends on time units. Opening a zero edge has no
finite entropy derivative.

meanAbsorptionTime, absorptionProbabilities, expectedAbsorptionReward
and occupationTime without a horizon are evaluated before absorption,
starting in transient states. transitionProbabilities uses the specified
horizon. occupationTime counts \[0,horizon). expectedRewards includes
both endpoints in discrete time, matching the package function.
discountedOccupationTime defaults to an infinite horizon. A finite
horizon uses the same interval as occupationTime.

## Derivation

Write L = I - P or -Q and let E be the row-balanced perturbation of P or
Q. For a unique stationary law, let H be the inverse of L plus the
matrix with every entry 1/n. Then H times the ones vector is the ones
vector. Left multiplication of H by the uniform law gives the stationary
law p. Differentiating the inverse gives dH = H E H and dp = p E H.
Subtracting column j of H from its j-th diagonal entry and dividing by p
at j solves the hitting equations with target j and zero boundary value.
Apply the quotient rule for the derivative. Weighting by p and summing
over targets gives trace(H) - 1, hence derivative trace(H E H).

For transient indices T and absorbing indices B, solve L_TT X = F. F is
the identity for occupation, ones for time, transient rewards for
reward, or the block of transitions from T to B for probabilities.
Implicit differentiation gives dX = inverse(L_TT) (E_TT X + dF), where
dF is E_TB for probabilities and zero otherwise. The same inverse rule
gives dN = N E N for N = inverse(discount I - Q), and discount N E N for
N = inverse(I - discount P).

For transition probabilities differentiate powers by repeated squaring
and the product rule. For continuous time the upper right block of the
exponential of a block triangular matrix with tQ on both diagonal blocks
and tE above them is the Frechet derivative. To integrate first, augment
Q with identity above a zero diagonal block. For discrete sums augment P
with identity above an identity block. Multiply by rewards for the
expected cumulative reward.

With natural logs and zero terms omitted, local entropy h is the row sum
of -P log P or the off-diagonal sum of Q (1 - log Q), using entrywise
products. The latter follows from the jump log likelihood (sum of log
rates minus integrated exit rate). Differentiate p h by the product rule
and divide by log(2). In discrete time the extra derivative term
vanishes because E has zero row sums.

## References

Cho, G. E. and Meyer, C. D. (2001). Comparison of perturbation bounds
for the stationary distribution of a Markov chain. Linear Algebra and
its Applications, 335, 137-150.

Kirkland, S. (2003). Conditioning properties of the stationary
distribution for a Markov chain. Electronic Journal of Linear Algebra,
10, 1-15.

Caswell, H. (2019). Sensitivity Analysis: Matrix Methods in Demography
and Ecology. Springer.

Schweitzer, P. J. (1968). Perturbation theory and finite Markov chains.
Journal of Applied Probability, 5, 401-413.
[doi:10.2307/3212261](https://doi.org/10.2307/3212261) .

Al-Mohy, A. H. and Higham, N. J. (2009). Computing the Frechet
derivative of the matrix exponential, with an application to condition
number estimation. SIAM Journal on Matrix Analysis and Applications.
[doi:10.1137/080716426](https://doi.org/10.1137/080716426) .

## Examples

``` r
x <- new("markovchain", states = c("A","B"), byrow = TRUE,
         transitionMatrix = matrix(c(.8,.2,.3,.7), 2, byrow = TRUE))
markovSensitivity(x)
#> $value
#>   A   B 
#> 0.6 0.4 
#> 
#> $jacobian
#>   B->A A->B
#> A  0.8 -1.2
#> B -0.8  1.2
#> 
#> $parameters
#>   from to reference value boundary
#> 1    B  A         B   0.3    FALSE
#> 2    A  B         A   0.2    FALSE
#> 
#> $diagnostics
#> $diagnostics$reducible
#> [1] FALSE
#> 
#> $diagnostics$rcond
#> [1] 0.4545455
#> 
#> $diagnostics$boundary
#> [1] FALSE FALSE
#> 
#> 
markovElasticity(x, "kemenyConstant")
#>                B->A A->B
#> kemenyConstant -0.6 -0.4
markovConditionNumber(x)
#> [1] 1.2
```
