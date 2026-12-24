# Generator matrix estimated from a matrix of transition frequencies

Estimates the generator of a continuous time Markov chain from the
empirical transition matrix observed over a period of length `t`, with
the regularization algorithms of Kreinin and Sidelnikova (2001), which
return a valid generator (non-negative off-diagonal rates, rows summing
to zero) even when the matrix logarithm of `P` is not one.

## Usage

``` r
freq2Generator(P, t = 1, method = "QO", logmethod = "Eigen")
```

## Arguments

- P:

  Matrix of relative transition frequencies over the period: a square
  matrix whose rows sum to one.

- t:

  Length of the observation period, a positive number (default 1).

- method:

  Regularization algorithm: `"QO"` (quasi-optimization, the default),
  `"WA"` (weighted adjustment) or `"DA"` (diagonal adjustment).

- logmethod:

  Method of the matrix logarithm, passed to
  [`expm::logm()`](https://rdrr.io/pkg/expm/man/logm.html) (default
  `"Eigen"`).

## Value

The estimated generator, a matrix with the dimensions and dimnames of
`P`.

## Details

Let \\L = \log(P) / t\\, computed by
[`expm::logm()`](https://rdrr.io/pkg/expm/man/logm.html). Each row of
\\L\\ is regularized separately:

- `"QO"`:

  the row is replaced by the closest valid generator row in Euclidean
  norm, that is the projection of the row onto the set of vectors with
  non-negative off-diagonal entries summing to zero (Kreinin and
  Sidelnikova 2001), computed exactly by sorting the off-diagonal
  entries.

- `"WA"`:

  the negative off-diagonal entries are set to zero and their total is
  taken from the positive off-diagonal entries in proportion to their
  size (the definition of the ctmcd package).

- `"DA"`:

  the negative off-diagonal entries are set to zero and the diagonal
  entry is set so that the row sums to zero.

When \\L\\ is already a valid generator (the embedding problem has a
solution, see [`transition2Generator()`](transition2Generator.md)), the
three methods return \\L\\ itself, the generator with \\e^{Lt} = P\\.
Otherwise the exponential of the estimate is close to `P`, not equal to
it.

The principal logarithm is not real when `P` has a negative eigenvalue,
which is common in small samples, and it is not reliable when `P` is
singular to working precision. The estimate is then returned with a
warning that gives the reason and the largest absolute difference
between \\e^{Qt}\\, with \\Q\\ the returned generator, and `P`: the
estimate can reproduce `P` well or be far from it. A logarithm that is
not finite is an error.

The computation used to be delegated to the ctmcd package. Up to version
1.4.4 its quasi-optimization always set the smallest off-diagonal rate
of each row to zero, even when it was positive, so that the estimate of
`"QO"` could differ from \\L\\ when \\L\\ was already a generator (for a
rating matrix, every default rate could be set to zero), and its
weighted adjustment left the last row unregularized. The implementation
is now internal: the estimates of `"QO"` follow the definition above and
can differ from those of earlier versions of markovchain, while those of
`"DA"`, and of `"WA"` when the last row of \\L\\ has no negative
off-diagonal entry (for instance when the last state is absorbing), do
not change, and ctmcd is no longer needed.

## References

Kreinin, A. and Sidelnikova, M. (2001). Regularization algorithms for
transition matrices. Algo Research Quarterly 4(1), 23-40.

Pfeuffer, M. (2017). ctmcd: an R package for estimating the parameters
of a continuous-time Markov chain from discrete-time data. The R Journal
9(2), 127-141.

## See also

Other continuous time Markov chains:
[`ExpectedTime()`](ExpectedTime.md), [`ctmcAnalysis`](ctmcAnalysis.md),
[`ctmcFit()`](ctmcFit.md), [`ctmcFitPanel()`](ctmcFitPanel.md),
[`ctmcPanelProperties()`](ctmcPanelProperties.md),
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
counts <- matrix(c(150, 2, 1, 1,
                   1, 200, 2, 1,
                   2, 1, 175, 1,
                   1, 1, 1, 150), nrow = 4, byrow = TRUE)
# relative frequencies, with the last state made absorbing
rel <- rbind((counts / rowSums(counts))[1:3, ], c(0, 0, 0, 1))
freq2Generator(rel, 1)
#>              [,1]         [,2]         [,3]        [,4]
#> [1,] -0.026388291  0.013271839  0.006588071 0.006528380
#> [2,]  0.004959293 -0.019863869  0.009997992 0.004906584
#> [3,]  0.011436250  0.005630713 -0.022665913 0.005598950
#> [4,]  0.000000000  0.000000000  0.000000000 0.000000000

# rating transitions (quasi-optimization estimate)
data(tm_abs)
tmRel <- rbind((tm_abs / rowSums(tm_abs))[1:7, ], c(rep(0, 7), 1))
freq2Generator(tmRel, 1)
#>               AAA           AA            A          BBB           BB
#> AAA -0.1096881978  0.104742772  0.004945426  0.000000000  0.000000000
#> AA   0.0063758845 -0.095416840  0.088027218  0.001013738  0.000000000
#> A    0.0000000000  0.037605369 -0.139127796  0.092863518  0.002082790
#> BBB  0.0006567636  0.003007806  0.043672996 -0.101057037  0.044377430
#> BB   0.0000000000  0.004024583  0.000000000  0.043976931 -0.142486437
#> B    0.0000000000  0.005844572  0.003289642  0.005803757  0.058923108
#> C    0.0000000000  0.000000000  0.000000000  0.000000000  0.006651241
#>      0.0000000000  0.000000000  0.000000000  0.000000000  0.000000000
#>                 B            C           D
#> AAA  0.000000e+00  0.000000000 0.000000000
#> AA   0.000000e+00  0.000000000 0.000000000
#> A    1.064427e-05  0.004562575 0.002002900
#> BBB  4.163850e-03  0.001777956 0.003400236
#> BB   8.610403e-02  0.008380896 0.000000000
#> B   -1.932222e-01  0.064440303 0.054920850
#> C    1.547477e-01 -0.362361432 0.200962499
#>      0.000000e+00  0.000000000 0.000000000
freq2Generator(tmRel, 1, method = "DA")
#>               AAA           AA            A          BBB            BB
#> AAA -1.099875e-01  0.104889849  0.005092503  0.000000000  4.584594e-06
#> AA   6.494929e-03 -0.095773975  0.088146263  0.001132783  0.000000e+00
#> A    0.000000e+00  0.037627413 -0.139260061  0.092885562  2.104834e-03
#> BBB  6.567636e-04  0.003007806  0.043672996 -0.101057037  4.437743e-02
#> BB   0.000000e+00  0.004095503  0.000000000  0.044047851 -1.427701e-01
#> B    0.000000e+00  0.005847566  0.003292635  0.005806750  5.892610e-02
#> C    2.428662e-06  0.000000000  0.000000000  0.000000000  7.001354e-03
#>      0.000000e+00  0.000000000  0.000000000  0.000000000  0.000000e+00
#>                 B            C           D
#> AAA  5.827862e-07  0.000000000 0.000000000
#> AA   0.000000e+00  0.000000000 0.000000000
#> A    3.268845e-05  0.004584619 0.002024944
#> BBB  4.163850e-03  0.001777956 0.003400236
#> BB   8.617495e-02  0.008451816 0.000000000
#> B   -1.932402e-01  0.064443297 0.054923843
#> C    1.550978e-01 -0.363414202 0.201312613
#>      0.000000e+00  0.000000000 0.000000000
```
