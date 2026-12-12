# State reward moments until absorption

Compute raw moments and joint variability of accumulated state rewards
for finite absorbing chains. Rewards may be signed.

## Usage

``` r
absorptionRewardMoments(object, rewards, k = 1:2, initial = NULL)

discountedRewardMoments(object, rewards, discount, k = 1:2, initial = NULL)

absorptionRewardCovariance(object, rewards, initial = NULL)

absorptionRewardVariance(object, rewards, initial = NULL)
```

## Arguments

- object:

  A `markovchain` or `ctmc`, with either matrix orientation.

- rewards:

  Numeric vector or matrix with one row per state and one column per
  process. Supply all states in chain order or name the states. Entries
  are payments per visit (discrete) or rates per time unit (continuous).
  A square matrix still denotes separate processes. Transition payments
  and terminal lump sums are unsupported.

- k:

  Nonnegative integer orders, returned in the requested order.

- initial:

  State names (default all transient states), a probability vector over
  all states, or a matrix of distributions by row. Name the
  probabilities or supply them in chain order.

- discount:

  For a DTMC, a factor in `[0, 1)` applied as `discount^n` at step n.
  Zero retains only the initial payment. For a CTMC, a finite
  nonnegative exponential rate per time unit (zero means no discount).
  Use `absorptionRewardMoments()` for undiscounted moments.

## Value

Moments are an array indexed by start, order and reward. Covariance is
an array indexed by reward, reward and start. Variance returns a list of
matrices `variance` and `sd` with starts in rows and processes in
columns. Dimensions are retained for singletons.

## Details

Let H be first entry into any absorbing state. All states must be able
to reach absorption, even under discounting. An absorbing start earns
zero. Order zero is one everywhere. For positive orders absorbing values
vanish.

In discrete time the initial visit earns its full payment, including on
a one-step path. With transient block P and discount factor \\d\\, the
sum is \\Y=\sum\_{n=0}^{H-1} d^n r(X_n)\\. Expanding the first payment
plus the discounted continuation gives \$\$(I-d^k
P)m_k=r^k+\sum\_{h=1}^{k-1}{k\choose h}d^h r^{k-h}(P m_h).\$\$ Products
of vectors and powers of rewards are componentwise.

In continuous time the initial sojourn earns at its state rate. There is
no instantaneous payment. For transient generator T, \\Y=\int_0^H
e^{-\delta t}r(X_t)dt\\. Conditioning on an infinitesimal interval gives
\$\$(k\delta I-T)m_k=k r m\_{k-1}.\$\$

For two processes with rewards a,b and undiscounted means u,v, expanding
their product gives the cross-moment c satisfying
\\(I-P)c=ab+a(Pv)+b(Pu)\\ or \\-Tc=av+bu\\. Subtracting the system for
uv yields the centered systems used here. For discrete chains the right
side is the covariance of u,v at the next state. For continuous chains
it is \\\sum\_{j\ne i}q\_{ij}(u_j-u_i)(v_j-v_i)\\. Both include
absorbing destinations with zero means. Mixtures add the covariance of
conditional means to mean conditional covariance. A QR factorization is
shared across processes and unchanged systems. High orders may overflow
or lose precision, especially for signed sums.

## References

van Daalen & Caswell (2017). Lifetime reproductive output: individual
stochasticity, variance, and sensitivity analysis. Theoretical Ecology
10, 355-374.

## See also

[`expectedAbsorptionReward()`](ctmcAbsorption.md),
[`occupationTime()`](occupationTime.md),
[`phaseTypeMoments()`](phaseType.md)

## Examples

``` r
s <- c("active", "done")
P <- matrix(c(.5, .5, 0, 1), 2, byrow = TRUE, dimnames = list(s, s))
chain <- new("markovchain", states = s, transitionMatrix = P)
# Geometric visit count with mean 2 and second moment 6
absorptionRewardMoments(chain, c(1, 0), initial = s)
#> , , reward
#> 
#>        1 2
#> active 2 6
#> done   0 0
#> 
discountedRewardMoments(chain, c(1, 0), discount = .5)
#> , , reward
#> 
#>               1        2
#> active 1.333333 1.904762
#> 

# Synthetic hospital episode. Rates are per day, costs in dollars.
s <- c("ICU", "ward", "discharged", "death")
Q <- matrix(0, 4, 4, dimnames = list(s, s))
Q[1, ] <- c(-.5, .4, 0, .1)
Q[2, ] <- c(0, -.25, .25, 0)
hospital <- new("ctmc", states = s, generator = Q)
r <- cbind(cost = c(3000, 800, 0, 0), days = c(1, 1, 0, 0))
mix <- c(.25, .75, 0, 0)
# ICU starts average 2 ICU days and 0.8 * 4 ward days.
# Mean cost is 8560 for ICU starts and 4540 across admissions.
absorptionRewardMoments(hospital, r, initial = mix)
#> , , cost
#> 
#>            1        2
#> mixture 4540 45136000
#> 
#> , , days
#> 
#>           1    2
#> mixture 4.3 35.6
#> 
absorptionRewardVariance(hospital, r, initial = mix)
#> $variance
#>             cost  days
#> mixture 24524400 17.11
#> 
#> $sd
#>             cost     days
#> mixture 4952.212 4.136424
#> 
absorptionRewardCovariance(hospital, r, initial = mix)
#> , , mixture
#> 
#>          cost     days
#> cost 24524400 16878.00
#> days    16878    17.11
#> 
dailyRate <- log1p(.03) / 365  # annual effective interest of 3%
discountedRewardMoments(hospital, r, discount = dailyRate, initial = mix)
#> , , cost
#> 
#>                1        2
#> mixture 4538.669 45100823
#> 
#> , , days
#> 
#>                1        2
#> mixture 4.298559 35.56485
#> 
```
