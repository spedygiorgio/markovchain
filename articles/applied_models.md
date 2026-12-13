# Inventories, queues, absorbing chains and decision processes: worked examples checked against the literature

``` r
library(markovchain)
```

This vignette shows how to build and analyse models with some of the
newer functions of the package. Each example comes from a textbook or a
published source, and the output of the package is compared with the
numbers the source reports. Every comparison is also checked with
[`stopifnot()`](https://rdrr.io/r/base/stopifnot.html), so the vignette
fails to build if a result changes. The last section lists the
comparisons and the few small differences found, all of them due to
rounding in the sources. The functions for continuous time chains are
introduced one at a time, on small examples, in the vignette “Continuous
time Markov chains with the markovchain package”.

## A discrete time inventory model: `dtmcFromEvents()`

Hillier and Lieberman ([2021, chap. 28](#ref-hillier2021ior)) study a
camera store that checks its stock $X_{t}$ at the end of each week. The
weekly demand $D$ is Poisson with mean 1. When the stock is 0 the store
orders 3 cameras, which arrive before the next week starts. Otherwise it
does not order. Demand that cannot be met is lost. The next stock is
therefore ${\max}(3 - D,0)$ if $X_{t} = 0$ and ${\max}(X_{t} - D,0)$
otherwise.

[`dtmcFromEvents()`](../reference/dtmcFromEvents.md) builds a chain from
a list of events, each with the change it makes to the state and its
probability in each state. Here an event is a demand of $d = 0,1,2$
cameras, or of 3 or more. The change depends on the state.

``` r
space <- data.frame(stock = 0:3)
demandEvent <- function(d) {
  list(change = function(s) {
         start <- if (s[["stock"]] == 0) 3 else s[["stock"]]
         max(start - d, 0) - s[["stock"]]
       },
       prob = if (d < 3) dpois(d, 1) else ppois(2, 1, lower.tail = FALSE))
}
events <- setNames(lapply(0:3, demandEvent), paste0("demand", 0:3))
inventory <- dtmcFromEvents(space, events, name = "Camera store")
round(inventory@transitionMatrix, 3)
```

          0     1     2     3
    0 0.080 0.184 0.368 0.368
    1 0.632 0.368 0.000 0.000
    2 0.264 0.368 0.368 0.000
    3 0.080 0.184 0.368 0.368

This is the transition matrix of Hillier and Lieberman ([2021, sec.
28.2](#ref-hillier2021ior)). The steady-state probabilities and the
long-run expected storage cost per week, with storage costs of 0, 2, 8
and 18 for 0 to 3 cameras, are ([Hillier and Lieberman 2021, sec.
28.5](#ref-hillier2021ior)):

``` r
piInv <- steadyStates(inventory)
round(piInv, 3)
```

             0     1     2     3
    [1,] 0.286 0.285 0.263 0.166

``` r
storageCost <- c(0, 2, 8, 18)
sum(piInv * storageCost)
```

    [1] 5.668594

``` r
stopifnot(all.equal(round(as.numeric(piInv), 3), c(0.286, 0.285, 0.263, 0.166)))
```

The text reports $(0.286,0.285,0.263,0.166)$ and a cost of 5.662. That
cost is computed from the rounded probabilities. The exact value is the
one printed above. The expected first passage times to state 0 come from
[`meanFirstPassageTime()`](../reference/meanFirstPassageTime.md):

``` r
mfpt <- meanFirstPassageTime(inventory, destination = "0")
round(mfpt, 3)
```

        1     2     3
    1.582 2.503 3.499 

``` r
stopifnot(all.equal(round(mfpt[c("1", "3")], 2), c("1" = 1.58, "3" = 3.50)))
```

The text gives $\mu_{10} = 1.58$, $\mu_{20} = 2.51$ and
$\mu_{30} = 3.50$ weeks ([Hillier and Lieberman 2021, sec.
28.6](#ref-hillier2021ior)). The value $\mu_{20} = 2.503$ above is
exact. The 2.51 in the text comes from rounding in the intermediate
steps.

## A continuous time machine shop: `ctmcFromEvents()`

Hillier and Lieberman ([2021, sec. 28.8](#ref-hillier2021ior)) describe
a shop with two identical machines. Each running machine breaks down at
rate 1 per day. A single repairman fixes one machine at a time, at rate
2 per day. The state is the number of broken machines. Breakdowns and
repairs are the two events of
[`ctmcFromEvents()`](../reference/ctmcFromEvents.md), and their rates
depend on the state.

``` r
shop <- ctmcFromEvents(
  space = data.frame(broken = 0:2),
  events = list(
    breakdown = list(change = 1, rate = function(s) 1 * (2 - s[["broken"]])),
    repair = list(change = -1, rate = function(s) if (s[["broken"]] > 0) 2 else 0)
  ),
  name = "Machine shop")
shop@generator
```

       0  1  2
    0 -2  2  0
    1  2 -3  1
    2  0  2 -2

``` r
is.CTMCergodic(shop)
```

    [1] TRUE

``` r
piShop <- steadyStates(shop)
piShop
```

           0   1   2
    [1,] 0.4 0.4 0.2

``` r
stopifnot(all.equal(as.numeric(piShop), c(2, 2, 1) / 5))
```

The generator has the rates $q_{01} = 2$, $q_{10} = 2$, $q_{12} = 1$ and
$q_{21} = 2$ of the text. The steady-state distribution is the
$(2/5,2/5,1/5)$ the text reports. Since there is no periodicity in
continuous time, the chain is ergodic because it is irreducible
([`is.CTMCergodic()`](../reference/is.CTMCergodic.md)).

### Transient behaviour: `probabilityatT()` and `occupationTime()`

[`probabilityatT()`](../reference/probabilityatT.md) computes
$P(t) = {\exp}(tQ)$. With `method = "uniformization"` it uses the series
$\sum_{k}e^{-qt}(qt)^{k}/k!\,(I + Q/q)^{k}$([Stewart
2009](#ref-stewart2009)). All the terms of this series are non-negative,
and it is truncated when the omitted Poisson mass is below `epsilon`.
Both methods agree:

``` r
P1 <- probabilityatT(shop, 1)
P1u <- probabilityatT(shop, 1, method = "uniformization")
round(P1, 4)
```

           0      1      2
    0 0.4469 0.3973 0.1558
    1 0.3973 0.4040 0.1987
    2 0.3116 0.3973 0.2911

``` r
max(abs(P1 - P1u))
```

    [1] 3.326917e-11

``` r
stopifnot(max(abs(P1 - P1u)) < 1e-9)
```

[`occupationTime()`](../reference/occupationTime.md) gives
$M(t) = \int_{0}^{t}P(s)\, ds$: entry $(i,j)$ is the expected time spent
in $j$ during $\lbrack 0,t\rbrack$ when starting from $i$. It is
computed exactly from a block matrix exponential ([Van Loan
1978](#ref-vanloan1978)). As $t$ grows, $M(t)/t$ tends to the
steady-state distribution. With `discount = alpha` and `t = Inf` it is
the resolvent $(\alpha I - Q)^{-1}$. Multiplied by a cost rate, the
resolvent gives the expected total discounted cost. Here the cost is the
lost production, at 1 per broken machine per day.

``` r
occupationTime(shop, 30, x0 = "0") / 30
```

            0         1         2
    0.4073333 0.3973333 0.1953333 

``` r
lostProduction <- c(0, 1, 2)
occupationTime(shop, Inf, discount = 0.05) %*% lostProduction
```

          [,1]
    0 15.64839
    1 16.03960
    2 16.62400

``` r
Q <- shop@generator
stopifnot(all.equal(unname(occupationTime(shop, Inf, discount = 0.05)),
                    unname(solve(0.05 * diag(3) - Q))))
```

## Birth-death processes and the M/M/c queue: `birthDeathCTMC()`

An M/M/c queue with arrival rate $\lambda$ and service rate $\mu$ per
server is a birth-death process. Its birth rates are $\lambda$ and its
death rates are ${\min}(n,c)\mu$. Truncated at a large capacity, its
steady state matches the Erlang C formula for the probability of waiting
and the mean queue length $L_{q} = C\rho/(1 - \rho)$, where
$\rho = \lambda/(c\mu)$([Gross et al. 2008, sec.
2.3](#ref-gross2008queueing)):

``` r
lambda <- 10; mu <- 4; c <- 3; K <- 200
mmc <- birthDeathCTMC(lambda = rep(lambda, K), mu = pmin(1:K, c) * mu)
p <- as.numeric(steadyStates(mmc))
a <- lambda / mu; rho <- a / c
erlangC <- (a^c / factorial(c) / (1 - rho)) /
  (sum(a^(0:(c - 1)) / factorial(0:(c - 1))) + a^c / factorial(c) / (1 - rho))
c(chain = sum(p[(c + 1):(K + 1)]), ErlangC = erlangC)
```

        chain   ErlangC
    0.7022472 0.7022472 

``` r
c(chain = sum(p * pmax(0:K - c, 0)), formula = erlangC * rho / (1 - rho))
```

       chain  formula
    3.511236 3.511236 

``` r
stopifnot(all.equal(sum(p[(c + 1):(K + 1)]), erlangC, tolerance = 1e-10))
```

## Embedded chains of M/G/1 and GI/M/1 queues: `embeddedQueueChain()`

In an M/G/1 queue, the number of customers left behind by departures is
a Markov chain. With a large capacity, its stationary mean is the
Pollaczek-Khinchine mean number in the system,
$L = \rho + \rho^{2}(1 + C_{s}^{2})/(2(1 - \rho))$, where $C_{s}$ is the
coefficient of variation of the service time ([Gross et al. 2008, sec.
5.1](#ref-gross2008queueing)). Here it is checked for deterministic
service (M/D/1, $C_{s} = 0$) and for Erlang-2 service
($C_{s}^{2} = 1/2$):

``` r
K <- 200
pk <- function(rho, cs2) rho + rho^2 * (1 + cs2) / (2 * (1 - rho))
md1 <- embeddedQueueChain("M/G/1", rate = 0.8, distribution = 1, capacity = K)
me21 <- embeddedQueueChain("M/G/1", rate = 1.5,
                           distribution = function(t) dgamma(t, shape = 2, rate = 4),
                           capacity = K)
L <- function(chain) sum(as.numeric(steadyStates(chain)) * (0:(K - 1)))
rbind(MD1 = c(chain = L(md1), PK = pk(0.8, 0)),
      ME21 = c(chain = L(me21), PK = pk(0.75, 0.5)))
```

          chain     PK
    MD1  2.4000 2.4000
    ME21 2.4375 2.4375

``` r
stopifnot(all.equal(L(md1), pk(0.8, 0), tolerance = 1e-6),
          all.equal(L(me21), pk(0.75, 0.5), tolerance = 1e-6))
```

In a GI/M/1 queue, the number of customers found by arrivals is
geometric, $(1 - \sigma)\sigma^{n}$, where $\sigma$ is the root in
$(0,1)$ of $\sigma = A^{*}(\mu(1 - \sigma))$ and $A^{*}$ is the
Laplace-Stieltjes transform of the interarrival time ([Gross et al.
2008, sec. 6.3](#ref-gross2008queueing)). For D/M/1 with interarrival
time 1 and $\mu = 1.25$:

``` r
mu <- 1.25
sigma <- uniroot(function(s) s - exp(-mu * (1 - s)), c(0, 0.999), tol = 1e-14)$root
dm1 <- embeddedQueueChain("GI/M/1", rate = mu, distribution = 1, capacity = K)
q <- as.numeric(steadyStates(dm1))
rbind(chain = q[1:4], geometric = (1 - sigma) * sigma^(0:3))
```

                   [,1]      [,2]      [,3]       [,4]
    chain     0.3713702 0.2334544 0.1467564 0.09225543
    geometric 0.3713702 0.2334544 0.1467564 0.09225543

``` r
stopifnot(all.equal(q[1:10], (1 - sigma) * sigma^(0:9), tolerance = 1e-8))
```

## A population with survival and arrivals: `thinningChain()`

In the INAR(1) model of Al-Osh and Alzaid ([1987](#ref-alosh1987inar)),
each of the $X_{t}$ members of a population survives to the next period
with probability $\alpha$, and a Poisson($\lambda$) number of new
members arrive. The stationary law is Poisson with mean
$\lambda/(1 - \alpha)$. With a large capacity,
[`thinningChain()`](../reference/thinningChain.md) reproduces it to
machine precision:

``` r
inar <- thinningChain(survival = 0.6, arrivals = function(x) ppois(x, 2), upper = 60)
max(abs(as.numeric(steadyStates(inar)) - dpois(0:60, 2 / (1 - 0.6))))
```

    [1] 1.249001e-16

``` r
stopifnot(max(abs(as.numeric(steadyStates(inar)) - dpois(0:60, 5))) < 1e-12)
```

## Bounded random walks: `boundedRandomWalk()`

[`boundedRandomWalk()`](../reference/boundedRandomWalk.md) builds a
random walk on `lower, ..., upper` with independent increments, held at
the boundaries. For symmetric increments the transition matrix is doubly
stochastic. Its stationary distribution is therefore uniform ([Norris
1998](#ref-NorrisBook)):

``` r
rw <- boundedRandomWalk(c("-1" = 0.4, "0" = 0.2, "1" = 0.4), lower = 0, upper = 4)
steadyStates(rw)
```

           0   1   2   3   4
    [1,] 0.2 0.2 0.2 0.2 0.2

``` r
stopifnot(all.equal(as.numeric(steadyStates(rw)), rep(1 / 5, 5)))
```

### Finding a ruin probability in the reference

Start in *Build models for common processes* with
[`gamblersRuin()`](../reference/gamblersRuin.md). Then look under
*Compute passage times and absorption probabilities* for
[`absorptionProbabilities()`](../reference/absorptionProbabilities.md).
For a fair game starting with $i$ units, the chance of reaching four
before zero is $i/4$([Norris 1998, sec. 1.3](#ref-NorrisBook)). With one
unit, the player therefore loses the entire stake three times as often
as they reach the target.

``` r
game <- gamblersRuin(upperBound = 4, prob = 0.5)
win <- absorptionProbabilities(game)[, "4"]
win
```

       1    2    3
    0.25 0.50 0.75 

``` r
stopifnot(max(abs(win - (1:3) / 4)) < 1e-12)
```

## Markov decision processes

### Machine maintenance: `infiniteHorizonMDP()` and `inducedChain()`

Hillier and Lieberman ([2005, chap. 21](#ref-hillier2005ior)) inspect a
machine at the start of each week and classify it as good as new (0),
operable with minor (1) or major (2) deterioration, or inoperable (3).
The decision can be to do nothing, to overhaul the machine (state 2
only; it returns to state 1), or to replace it (states 1, 2 and 3; it
returns to state 0). The weekly costs are those of their Table 21.1.
Actions that are not allowed are `NA`.

``` r
st <- as.character(0:3)
doNothing <- matrix(c(0, 7/8, 1/16, 1/16,
                      0, 3/4, 1/8, 1/8,
                      0, 0, 1/2, 1/2,
                      0, 0, 0, 1), 4, byrow = TRUE, dimnames = list(st, st))
overhaul <- matrix(0, 4, 4, dimnames = list(st, st)); overhaul[, "1"] <- 1
replace <- matrix(0, 4, 4, dimnames = list(st, st)); replace[, "0"] <- 1
transitions <- list(nothing = doNothing, overhaul = overhaul, replace = replace)
costs <- cbind(nothing = c(0, 1000, 3000, NA),
               overhaul = c(NA, NA, 4000, NA),
               replace = c(NA, 6000, 6000, 6000))
rownames(costs) <- st
```

Under the long-run average cost criterion, the text finds by linear
programming and by policy improvement that the optimal policy is to do
nothing in states 0 and 1, overhaul in state 2 and replace in state 3.
The expected cost of this policy is \$1,667 per week (exactly 5000/3).
[`infiniteHorizonMDP()`](../reference/infiniteHorizonMDP.md) is
experimental. Both of its methods find the same policy and cost:

``` r
avgPI <- infiniteHorizonMDP(transitions, costs, type = "average", criterion = "min")
avgVI <- infiniteHorizonMDP(transitions, costs, type = "average", method = "value",
                            criterion = "min")
avgPI$policy
```

             0          1          2          3
     "nothing"  "nothing" "overhaul"  "replace" 

``` r
c(policyIteration = avgPI$gain, relativeValueIteration = avgVI$gain)
```

           policyIteration relativeValueIteration
                  1666.667               1666.667 

``` r
stopifnot(all.equal(avgPI$gain, 5000 / 3), all.equal(avgVI$gain, 5000 / 3, tolerance = 1e-6),
          identical(unname(avgPI$policy), c("nothing", "nothing", "overhaul", "replace")))
```

[`inducedChain()`](../reference/inducedChain.md) returns the Markov
chain the machine follows under that policy. Its steady state, weighted
by the costs of the chosen actions, gives the same average cost:

``` r
machine <- inducedChain(transitions, avgPI$policy)
steadyStates(machine)
```

                 0         1         2         3
    [1,] 0.0952381 0.7142857 0.0952381 0.0952381

``` r
sum(steadyStates(machine) * costs[cbind(st, avgPI$policy)])
```

    [1] 1666.667

With a discount factor of 0.9, the text solves the problem by policy
improvement. It finds the same policy, with expected total discounted
costs $V_{0} = 14,949$, $V_{1} = 16,262$, $V_{2} = 18,636$ and
$V_{3} = 19,454$:

``` r
disc <- infiniteHorizonMDP(transitions, costs, discount = 0.9, criterion = "min")
disc$policy
```

             0          1          2          3
     "nothing"  "nothing" "overhaul"  "replace" 

``` r
round(disc$value, 2)
```

           0        1        2        3
    14948.55 16261.64 18635.47 19453.70 

``` r
stopifnot(all.equal(round(disc$value[-3]), c("0" = 14949, "1" = 16262, "3" = 19454)))
```

The exact value of $V_{2}$ is 18,635.47, which the text rounds to
18,636.

### Successive approximations: `finiteHorizonMDP()`

The text also applies the method of successive approximations, which is
backward induction over $n$ periods with no terminal value. It reports
$V^{2} = (1294,2688,4900,6000)$ and $V^{3} = (2730,4041,6419,7165)$, and
the policy of the infinite horizon problem from $n = 2$ on.
[`finiteHorizonMDP()`](../reference/finiteHorizonMDP.md) with
`horizon = n` gives these values at its first epoch, up to rounding:

``` r
Vn <- sapply(1:3, function(n) {
  finiteHorizonMDP(transitions, costs, horizon = n, discount = 0.9,
                   criterion = "min")$value[, 1]
})
colnames(Vn) <- paste0("n=", 1:3)
round(Vn)
```

       n=1  n=2  n=3
    0    0 1294 2730
    1 1000 2688 4040
    2 3000 4900 6419
    3 6000 6000 7164

``` r
stopifnot(max(abs(Vn[, 2:3] - cbind(c(1294, 2688, 4900, 6000),
                                   c(2730, 4041, 6419, 7165)))) < 1)
```

The exact values are $V^{2} = (1293.75,2687.5,4900,6000)$ and
$V_{1}^{3} = 4040.31$, $V_{3}^{3} = 7164.38$. The text computes $V^{3}$
from the rounded $V^{2}$, so it reports 4,041 and 7,165.

### A two-state example: discounted value

Puterman ([1994, sec. 3.1](#ref-puterman1994mdp)) uses a two-state
example. In state $s_{1}$, action $a_{1,1}$ earns 5 and moves to $s_{2}$
with probability 1/2, and action $a_{1,2}$ earns 10 and moves to
$s_{2}$. State $s_{2}$ has a single action, which earns $-1$ and stays
there. With discount factor 0.95, the optimal values are
$v(s_{1}) = -8.571$ and $v(s_{2}) = -20$, attained by
$a_{1,1}$([Puterman 1994](#ref-puterman1994mdp); [QuantEcon,
n.d.](#ref-quantecon_ddp)).

``` r
s2 <- c("s1", "s2")
pt <- list(a1 = matrix(c(0.5, 0.5, 0, 1), 2, byrow = TRUE, dimnames = list(s2, s2)),
           a2 = matrix(c(0, 1, 0, 1), 2, byrow = TRUE, dimnames = list(s2, s2)))
r <- cbind(a1 = c(5, -1), a2 = c(10, NA)); rownames(r) <- s2
ex <- infiniteHorizonMDP(pt, r, discount = 0.95)
ex$value
```

            s1         s2
     -8.571429 -20.000000 

``` r
ex$policy
```

      s1   s2
    "a1" "a1" 

``` r
stopifnot(all.equal(unname(ex$value), c(-4.5 / 0.525, -20)))
```

### How much does tomorrow’s forecast change the long-run climate?

In the Land of Oz ([Grinstead and Snell 2006](#ref-GrinsteadSnell),
Example 11.1), raise the probability of a nice day after rain by $h$ and
lower the probability of another rainy day by the same amount. The
stationary nice-day mass satisfies $p_{N} = (1 - p_{N})/4 + hp_{R}$. At
$h = 0$, $p_{R} = 0.4$ by symmetry. Differentiating gives
$p_{N}^{\prime} = 0.4/1.25 = 0.32$. A one percentage point shift
therefore adds about 0.32 percentage points to the long-run share of
nice days.

``` r
weather <- c("rain", "nice", "snow")
ozP <- matrix(c(.5, .25, .25, .5, 0, .5, .25, .25, .5), 3,
              byrow = TRUE, dimnames = list(weather, weather))
ozChain <- new("markovchain", states = weather, transitionMatrix = ozP)
effect <- markovSensitivity(ozChain)$jacobian["nice", "rain->nice"]
effect
```

    [1] 0.32

``` r
stopifnot(abs(effect - 0.32) < 1e-10)
```

## Absorbing chains: phase-type laws and quasi-stationarity

### Waiting for two heads in a row: discrete `phaseType()`

A fair coin is tossed until two heads in a row appear. The number of
tosses $T$ is the time to absorption of a chain on the states “no head
yet or last toss tails”, “last toss heads” and “two heads”. Its law is
discrete phase-type. Feller ([1968, XIII](#ref-feller1968)) shows that
$P(T = n) = F_{n - 1}/2^{n}$, where $F_{k}$ are the Fibonacci numbers,
with $E(T) = 6$ and ${Var}(T) = 22$:

``` r
s <- c("start", "H", "HH")
coin <- new("markovchain", states = s,
            transitionMatrix = matrix(c(0.5, 0.5, 0,
                                        0.5, 0, 0.5,
                                        0, 0, 1), 3, byrow = TRUE,
                                      dimnames = list(s, s)))
waitHH <- phaseType(coin, "start")
fibonacci <- function(n) round(((1 + sqrt(5)) / 2)^n / sqrt(5))
n <- 2:8
rbind(phaseType = dphasetype(n, waitHH), Feller = fibonacci(n - 1) / 2^n)
```

              [,1]  [,2]  [,3]    [,4]     [,5]   [,6]       [,7]
    phaseType 0.25 0.125 0.125 0.09375 0.078125 0.0625 0.05078125
    Feller    0.25 0.125 0.125 0.09375 0.078125 0.0625 0.05078125

``` r
m <- phaseTypeMoments(waitHH)
c(mean = m[[1]], variance = m[[2]] - m[[1]]^2)
```

        mean variance
           6       22 

``` r
stopifnot(all.equal(dphasetype(n, waitHH), fibonacci(n - 1) / 2^n),
          all.equal(unname(c(m[[1]], m[[2]] - m[[1]]^2)), c(6, 22)))
```

### How variable is the duration of a fair game?

Consider the five-position absorbing walk in Grinstead and Snell ([2006,
sec. 11.2](#ref-GrinsteadSnell)). Paying one unit per step until
absorption turns total reward into duration. The mean durations from
positions 1, 2 and 3 are 3, 4 and 3 steps. For a second check, start at
2. Every two steps either end the game or return to 2, each with
probability one half. Thus the duration is twice a geometric variable on
$1,2,\ldots$, with variance 8 and second moment $8 + 4^{2} = 24$. This
last comparison follows from the model.

``` r
walk <- gamblersRuin(upperBound = 4, prob = 0.5)
duration <- absorptionRewardMoments(walk, c(0, 1, 1, 1, 0))
duration
```

    , , reward

      1  2
    1 3 17
    2 4 24
    3 3 17

``` r
stopifnot(max(abs(duration[, 1, 1] - c(3, 4, 3))) < 1e-12,
          abs(duration["2", 2, 1] - 24) < 1e-12)
```

### A parallel system with repair: continuous `phaseType()`

Two identical units work in parallel. Each fails at rate $\lambda$ and
one repairman fixes a failed unit at rate $\mu$. The system fails when
both units are down. Its lifetime is continuous phase-type, and its mean
time to failure from two working units is
$(3\lambda + \mu)/(2\lambda^{2})$([Trivedi 2002](#ref-trivedi2002)).
With $\lambda = 0.001$ and $\mu = 0.1$ per hour:

``` r
lambda <- 0.001; mu <- 0.1
st <- c("2", "1", "0")
parallel <- new("ctmc", states = st, byrow = TRUE,
                generator = matrix(c(-2 * lambda, 2 * lambda, 0,
                                     mu, -(lambda + mu), lambda,
                                     0, 0, 0), 3, byrow = TRUE,
                                   dimnames = list(st, st)))
lifetime <- phaseType(parallel, "2")
c(phaseType = mean(lifetime), formula = (3 * lambda + mu) / (2 * lambda^2))
```

    phaseType   formula
        51500     51500 

``` r
pphasetype(c(1000, 10000, 50000), lifetime, lower.tail = FALSE)  # reliability R(t)
```

    [1] 0.9809512 0.8236392 0.3787540

``` r
stopifnot(all.equal(mean(lifetime), (3 * lambda + mu) / (2 * lambda^2)))
```

### Mean time to failure of a discrete system

Gavrilopoulos et al. ([2026, sec. 6.2](#ref-gavrilopoulos2026)) use a
chain with up states 1 and 2, down state 3, initial law $(0.5,0.5,0)$
and transition matrix

$$P = \begin{pmatrix}
0.3 & 0.7 & 0 \\
0.6 & 0.1 & 0.3 \\
0.5 & 0 & 0.5
\end{pmatrix}.$$

They report a mean time to failure of 6.9048 and a limiting availability
“close to 0.7921”. The time to failure is the time to absorption once
the down state is made absorbing:

``` r
s3 <- c("1", "2", "3")
P3 <- matrix(c(0.3, 0.7, 0, 0.6, 0.1, 0.3, 0.5, 0, 0.5), 3, byrow = TRUE,
             dimnames = list(s3, s3))
system3 <- new("markovchain", states = s3, transitionMatrix = P3)
P3abs <- P3; P3abs["3", ] <- c(0, 0, 1)
failure <- phaseType(new("markovchain", states = s3, transitionMatrix = P3abs),
                     c("1" = 0.5, "2" = 0.5))
mean(failure)
```

    [1] 6.904762

``` r
availability <- sum(steadyStates(system3)[, c("1", "2")])
availability
```

    [1] 0.7920792

``` r
stopifnot(round(mean(failure), 4) == 6.9048, round(availability, 4) == 0.7921)
```

### Fitting phase-type laws: `fitPhaseType()`

[`fitPhaseType()`](../reference/fitPhaseType.md) estimates a phase-type
law by maximum likelihood with the EM algorithm of Asmussen et al.
([1996](#ref-asmussen1996)). With one phase the law is exponential. For
right censored data, the maximum likelihood estimate of its rate is the
number of observed failures divided by the total time at risk. The EM
fit returns it:

``` r
set.seed(42)
x <- rexp(300, 0.5); censor <- runif(300, 0, 6)
y <- pmin(x, censor); observed <- x <= censor
fit1 <- fitPhaseType(y, 1, censored = !observed)
c(EM = 1 / mean(fit1$estimate), closedForm = sum(observed) / sum(y))
```

            EM closedForm
     0.4400615  0.4400615 

``` r
stopifnot(all.equal(1 / mean(fit1$estimate), sum(observed) / sum(y), tolerance = 1e-6))
```

For a sample from an Erlang law with 3 phases, Coxian fits with 1 to 4
phases are compared by AIC. AIC is lowest for 3 phases. The fitted
3-phase Coxian law is, to four significant digits, an Erlang law whose
rate is the gamma maximum likelihood estimate with shape 3, that is
$3/\bar{x}$:

``` r
set.seed(7)
z <- rgamma(500, shape = 3, rate = 2)
fits <- lapply(1:4, function(p) fitPhaseType(z, p, structure = "coxian", maxIter = 20000))
sapply(fits, AIC)
```

    [1] 1430.066 1209.632 1159.098 1160.541

``` r
fits[[3]]$estimate$S
```

              1         2         3
    1 -1.955211  1.955211  0.000000
    2  0.000000 -1.955198  1.955166
    3  0.000000  0.000000 -1.955477

``` r
c(EM = -fits[[3]]$estimate$S[1, 1], gammaMLE = 3 / mean(z))
```

          EM gammaMLE
    1.955211 1.955306 

``` r
stopifnot(which.min(sapply(fits, AIC)) == 3)
```

This is a check on simulated data with a known answer, not a comparison
with published estimates.

### Quasi-stationary distributions: `quasiStationary()`

In the gambler’s ruin on $\{ 0,\ldots,N\}$, the fortune goes up by one
with probability $p$ and down by one with probability $q = 1 - p$, and 0
and $N$ are absorbing. Conditioned on the game still going on, the
fortune approaches the quasi-stationary distribution ([Darroch and
Seneta 1965](#ref-darroch1965)). This is the normalised left Perron
eigenvector of the transition matrix between the transient states. That
matrix is tridiagonal Toeplitz, so the eigenvector is known in closed
form, $u_{k} \propto (p/q)^{k/2}{\sin}(k\pi/N)$, with eigenvalue
$2\sqrt{pq}{\cos}(\pi/N)$. This eigenvalue is the probability that the
game survives one more round under the quasi-stationary distribution.

``` r
N <- 10; p <- 0.4
ruin <- matrix(0, N + 1, N + 1, dimnames = list(0:N, 0:N))
ruin[1, 1] <- ruin[N + 1, N + 1] <- 1
for (k in 2:N) { ruin[k, k + 1] <- p; ruin[k, k - 1] <- 1 - p }
qs <- quasiStationary(new("markovchain", states = as.character(0:N),
                          transitionMatrix = ruin))
k <- 1:(N - 1)
closedForm <- (p / (1 - p))^(k / 2) * sin(k * pi / N); closedForm <- closedForm / sum(closedForm)
round(rbind(quasiStationary = qs$distribution, closedForm = closedForm), 4)
```

                         1      2      3      4      5      6      7      8      9
    quasiStationary 0.1004 0.1559 0.1752 0.1682 0.1444 0.1121 0.0779 0.0462 0.0198
    closedForm      0.1004 0.1559 0.1752 0.1682 0.1444 0.1121 0.0779 0.0462 0.0198

``` r
c(survival = qs$survival, closedForm = 2 * sqrt(p * (1 - p)) * cos(pi / N))
```

      survival closedForm
     0.9318413  0.9318413 

``` r
qs$meanAbsorptionTime
```

    [1] 14.67164

``` r
qs$absorption
```

            0        10
    0.8836364 0.1163636 

``` r
stopifnot(max(abs(qs$distribution - closedForm)) < 1e-10,
          all.equal(qs$survival, 2 * sqrt(p * (1 - p)) * cos(pi / N)))
```

Started from the quasi-stationary distribution, the game lasts a
geometric number of rounds with mean $1/(1 - 0.932) = 14.7$. It ends
with ruin with the probability printed above.

## Uncertainty of estimated quantities

### An impossible transition in the Land of Oz

The Land of Oz ([Grinstead and Snell 2006](#ref-GrinsteadSnell), Example
11.1) never has two nice days in a row. We use synthetic counts from 100
independent departures per weather state, in the proportions of the
textbook transition matrix. The zero is a model constraint. We can
specify it before fitting. Since either rain or snow leads to a nice day
with probability 1/4, stationarity requires $p = (1 - p)/4$. Symmetry
splits the remaining 4/5 equally.

``` r
s <- c("rain", "nice", "snow")
N <- matrix(c(50, 25, 25, 50, 0, 50, 25, 25, 50), 3,
            byrow = TRUE, dimnames = list(s, s))
oz <- deltaMethodProperties(N, structuralZeros = N == 0)
oz$estimate
```

    steadyStates.rain steadyStates.nice steadyStates.snow
                  0.4               0.2               0.4 

``` r
stopifnot(!any(oz$samplingZeros),
          max(abs(oz$estimate - c(0.4, 0.2, 0.4))) < 1e-10)
```

### Delta method: `deltaMethodProperties()`

Gavrilopoulos et al. ([2026, sec. 6.2](#ref-gavrilopoulos2026), Table 1)
give first-order 95% intervals $A \pm 1.96\,\sigma_{A}/\sqrt{n}$ for the
availability $A$ estimated from one trajectory of length $n$. The
asymptotic variance $\sigma_{A}^{2}$ comes from the multinomial
covariance of the estimated rows ([Anderson and Goodman
1957](#ref-anderson1957statistical)). For the limiting availability
(their $k = 20$) they report $\lbrack 0.7429,0.8412\rbrack$,
$\lbrack 0.7675,0.8166\rbrack$ and $\lbrack 0.7811,0.8031\rbrack$ for
$n = 500$, 2,000 and 10,000. Those intervals are centred on the true
value.
[`deltaMethodProperties()`](../reference/deltaMethodProperties.md)
computes the same delta method standard error, for any smooth function
of the chain, from observed transition counts. Given the expected counts
of a very long trajectory, its standard error times $\sqrt{n}$ is
$\sigma_{A}$:

``` r
nLong <- 1e8
expectedCounts <- round(nLong * as.numeric(steadyStates(system3)) * P3)
dm <- deltaMethodProperties(expectedCounts,
  statistics = list(availability = function(chain) sum(steadyStates(chain)[, c("1", "2")])))
```

    2 sampling zero(s) on the boundary. Wald inference may be unreliable.

``` r
sigmaA <- dm$se[["availability"]] * sqrt(nLong)
sigmaA
```

    [1] 0.5606215

``` r
intervals <- t(sapply(c(500, 2000, 10000), function(n)
  availability + c(-1, 1) * qnorm(0.975) * sigmaA / sqrt(n)))
dimnames(intervals) <- list(c(500, 2000, 10000), c("lower", "upper"))
round(intervals, 4)
```

           lower  upper
    500   0.7429 0.8412
    2000  0.7675 0.8166
    10000 0.7811 0.8031

``` r
stopifnot(all.equal(round(intervals, 4),
                    matrix(c(0.7429, 0.7675, 0.7811, 0.8412, 0.8166, 0.8031), 3,
                           dimnames = dimnames(intervals))))
```

### Data that stop at absorption: `bootstrapProperties(absorbing = )`

Sequences that end when the chain is absorbed carry no information on
the row of the absorbing state. The `absorbing` argument fixes that row,
in both [`bootstrapProperties()`](../reference/bootstrapProperties.md)
and [`deltaMethodProperties()`](../reference/deltaMethodProperties.md).
Here, 200 histories of the system above start in state 1 or 2 with equal
probability and stop at the first failure. The bootstrap and the delta
method give similar intervals for the mean time to failure, and both
contain the true value 6.9048:

``` r
set.seed(11)
histories <- lapply(1:200, function(i) {
  x <- sample(c("1", "2"), 1)
  path <- x
  while (x != "3") { x <- sample(s3, 1, prob = P3abs[x, ]); path <- c(path, x) }
  path
})
mttf <- list(MTTF = function(chain) mean(phaseType(chain, c("1" = 0.5, "2" = 0.5))))
boot <- bootstrapProperties(histories, statistics = mttf, absorbing = "3", nboot = 500)
delta <- deltaMethodProperties(histories, statistics = mttf, absorbing = "3")
```

    1 sampling zero(s) on the boundary. Wald inference may be unreliable.

``` r
rbind(bootstrap = c(boot$estimate, boot$ci), delta = c(delta$estimate, delta$ci))
```

                  MTTF
    bootstrap 7.276799 6.417995 8.268222
    delta     7.276799 6.341391 8.212207

``` r
stopifnot(boot$ci[1] < 6.9048, boot$ci[2] > 6.9048,
          delta$ci[1] < 6.9048, delta$ci[2] > 6.9048)
```

This last example uses simulated data, so it is a check of coverage
rather than a comparison with published numbers.

### A logit interval for nice weather

The Land of Oz ([Grinstead and Snell 2006](#ref-GrinsteadSnell), Example
11.1) never has two nice days in a row. We use synthetic counts from 100
independent departures per weather state, in the proportions of the
textbook transition matrix. In stationarity the nice-day probability
solves $p = (1 - p)/4$, so $p = 0.2$. For an independent check, each of
the two free probabilities of moving to nice weather has derivative
$0.4/1.25 = 0.32$ in the stationary mass, by differentiating the balance
equation. The row estimates each have variance $0.25(0.75)/100$. We
derive the interval here using the logit derivative
$1/\lbrack p(1 - p)\rbrack$ and transform both limits back to
probabilities.

``` r
s <- c("rain", "nice", "snow")
N <- matrix(c(50, 25, 25, 50, 0, 50, 25, 25, 50), 3,
            byrow = TRUE, dimnames = list(s, s))
ozLogit <- deltaMethodProperties(N, structuralZeros = N == 0,
                                 transform = "logit")
pNice <- 0.2
seNice <- sqrt(2 * 0.32^2 * 0.25 * 0.75 / 100)
limits <- plogis(qlogis(pNice) + qnorm(c(0.025, 0.975)) *
                 seNice / (pNice * (1 - pNice)))
ozLogit$ci["steadyStates.nice", ]
```

         2.5%     97.5%
    0.1643324 0.2411749 

``` r
stopifnot(max(abs(ozLogit$ci["steadyStates.nice", ] - limits)) < 1e-8)
```

### Kemeny’s constant of a two-state chain: `markovSensitivity()`

For $P = \begin{pmatrix}
{1 - a} & a \\
b & {1 - b}
\end{pmatrix}$ the second eigenvalue is $1 - a - b$, so Kemeny’s
constant is $1/(a + b)$([Kemeny and Snell 1960](#ref-kemeny1960finite))
and its derivative with respect to $a$ is $-1/(a + b)^{2}$. The
stationary probability of the second state is $a/(a + b)$; its
elasticity with respect to $a$, the relative change for a relative
change of $a$([Caswell 2019](#ref-caswell2019sensitivity)), is
$b/(a + b)$, the stationary probability of the first state.

``` r
a <- 0.2; b <- 0.3
two <- new("markovchain", states = c("A", "B"),
           transitionMatrix = matrix(c(1 - a, a, b, 1 - b), 2, byrow = TRUE))
K <- markovSensitivity(two, "kemenyConstant")
K$jacobian
```

                   B->A A->B
    kemenyConstant   -4   -4

``` r
markovElasticity(two)
```

      B->A A->B
    A  0.4 -0.4
    B -0.6  0.6

``` r
stopifnot(abs(K$value - 1 / (a + b)) < 1e-12,
          abs(K$jacobian[1, "A->B"] + 1 / (a + b)^2) < 1e-12,
          abs(markovElasticity(two)["B", "A->B"] - b / (a + b)) < 1e-12)
```

## Summary of the comparisons

| Example                                           | Source                                                          | Reported                                                                                       | `markovchain`                                                       |
|---------------------------------------------------|-----------------------------------------------------------------|------------------------------------------------------------------------------------------------|---------------------------------------------------------------------|
| Camera store, steady state                        | Hillier and Lieberman ([2021](#ref-hillier2021ior)), Sec. 28.5  | 0.286, 0.285, 0.263, 0.166                                                                     | same (3 decimals)                                                   |
| Camera store, storage cost                        | Hillier and Lieberman ([2021](#ref-hillier2021ior)), Sec. 28.5  | 5.662                                                                                          | 5.669 (the source uses rounded probabilities)                       |
| Camera store, $\mu_{10},\mu_{20},\mu_{30}$        | Hillier and Lieberman ([2021](#ref-hillier2021ior)), Sec. 28.6  | 1.58, 2.51, 3.50                                                                               | 1.582, 2.503, 3.499 (rounding in the source)                        |
| Machine shop, steady state                        | Hillier and Lieberman ([2021](#ref-hillier2021ior)), Sec. 28.8  | 2/5, 2/5, 1/5                                                                                  | same                                                                |
| M/M/3, Erlang C                                   | Gross et al. ([2008](#ref-gross2008queueing))                   | formula                                                                                        | same (to $10^{-10}$)                                                |
| M/D/1 and M/E$_{2}$/1, mean number in system      | Gross et al. ([2008](#ref-gross2008queueing))                   | Pollaczek-Khinchine                                                                            | same                                                                |
| D/M/1, arrival-point distribution                 | Gross et al. ([2008](#ref-gross2008queueing))                   | geometric, root $\sigma$                                                                       | same                                                                |
| INAR(1), stationary law                           | Al-Osh and Alzaid ([1987](#ref-alosh1987inar))                  | Poisson($\lambda/(1 - \alpha)$)                                                                | same (to $10^{-12}$)                                                |
| Machine maintenance, average cost                 | Hillier and Lieberman ([2005](#ref-hillier2005ior))             | \$1,667 per week                                                                               | 1,666.67                                                            |
| Two-state chain, Kemeny’s constant and derivative | Kemeny and Snell ([1960](#ref-kemeny1960finite))                | $1/(a + b)$, $-1/(a + b)^{2}$                                                                  | same (to $10^{-12}$)                                                |
| Machine maintenance, discounted                   | Hillier and Lieberman ([2005](#ref-hillier2005ior))             | 14,949; 16,262; 18,636; 19,454                                                                 | 14,948.56; 16,261.64; 18,635.47; 19,453.70                          |
| Successive approximations                         | Hillier and Lieberman ([2005](#ref-hillier2005ior))             | $V_{1}^{3} = 4041$, $V_{3}^{3} = 7165$, other values                                           | 4040.31, 7164.38 (the source uses the rounded $V^{2}$); others same |
| Two-state MDP, discounted                         | Puterman ([1994](#ref-puterman1994mdp))                         | $-8.571$, $-20$                                                                                | same                                                                |
| Waiting time for two heads                        | Feller ([1968](#ref-feller1968))                                | $F_{n - 1}/2^{n}$, mean 6, variance 22                                                         | same                                                                |
| Parallel system with repair, MTTF                 | Trivedi ([2002](#ref-trivedi2002))                              | $(3\lambda + \mu)/(2\lambda^{2})$                                                              | same                                                                |
| Discrete system, MTTF and availability            | Gavrilopoulos et al. ([2026](#ref-gavrilopoulos2026)), Sec. 6.2 | 6.9048, 0.7921                                                                                 | 6.9048, 0.7921                                                      |
| Exponential fit with censoring                    | closed form (failures / time at risk)                           |                                                                                                | same                                                                |
| Gambler’s ruin, quasi-stationary law              | Darroch and Seneta ([1965](#ref-darroch1965)); closed form      | $(p/q)^{k/2}{\sin}(k\pi/N)$, $2\sqrt{pq}{\cos}(\pi/N)$                                         | same (to $10^{-10}$)                                                |
| Availability, delta method intervals              | Gavrilopoulos et al. ([2026](#ref-gavrilopoulos2026)), Table 1  | $\lbrack 0.7429,0.8412\rbrack$, $\lbrack 0.7675,0.8166\rbrack$, $\lbrack 0.7811,0.8031\rbrack$ | same (4 decimals)                                                   |

## References

Al-Osh, M. A., and A. A. Alzaid. 1987. “First-Order Integer-Valued
Autoregressive (INAR(1)) Process.” *Journal of Time Series Analysis* 8
(3): 261–75. <https://doi.org/10.1111/j.1467-9892.1987.tb00438.x>.

Anderson, Theodore W, and Leo A Goodman. 1957. “Statistical Inference
about Markov Chains.” *The Annals of Mathematical Statistics*, 89–110.

Asmussen, Søren, Olle Nerman, and Marita Olsson. 1996. “Fitting
Phase-Type Distributions via the EM Algorithm.” *Scandinavian Journal of
Statistics* 23 (4): 419–41.

Caswell, Hal. 2019. *Sensitivity Analysis: Matrix Methods in Demography
and Ecology*. Springer.

Darroch, J. N., and E. Seneta. 1965. “On Quasi-Stationary Distributions
in Absorbing Discrete-Time Finite Markov Chains.” *Journal of Applied
Probability* 2 (1): 88–100. <https://doi.org/10.2307/3211876>.

Feller, William. 1968. *An Introduction to Probability Theory and Its
Applications*. 3rd ed. Vol. 1. John Wiley & Sons.

Gavrilopoulos, Georgios, Samis Trevezas, and Irene Votsi. 2026. *Matrix
Asymptotic Calculus for Plug-in Maximum Likelihood Estimators in Finite
Markov Chains*. arXiv:2607.17161. <https://arxiv.org/abs/2607.17161>.

Grinstead, Charles M., and Laurie J. Snell. 2006. *Grinstead and Snell’s
Introduction to Probability*. Version dated 4 July 2006. American
Mathematical Society.

Gross, Donald, John F. Shortle, James M. Thompson, and Carl M. Harris.
2008. *Fundamentals of Queueing Theory*. 4th ed. John Wiley & Sons.
<https://doi.org/10.1002/9781118625651>.

Hillier, Frederick S., and Gerald J. Lieberman. 2005. *Introduction to
Operations Research*. 8th ed. McGraw-Hill.

Hillier, Frederick S., and Gerald J. Lieberman. 2021. *Introduction to
Operations Research*. 11th ed. McGraw-Hill Education.

Kemeny, John G., and James Laurie Snell. 1960. *Finite Markov Chains*.
D. Van Nostrand.

Norris, J. R. 1998. *Markovchains*. Cambridge University Press.

Puterman, Martin L. 1994. *Markov Decision Processes: Discrete
Stochastic Dynamic Programming*. John Wiley & Sons.
<https://doi.org/10.1002/9780470316887>.

QuantEcon. n.d. *Discrete State Dynamic Programming: Getting Started
with a Simple Example*.
[Https://nbviewer.org/github/QuantEcon/QuantEcon.notebooks/blob/WF_fix/ddp_intro_py.ipynb](https://nbviewer.org/github/QuantEcon/QuantEcon.notebooks/blob/WF_fix/ddp_intro_py.ipynb).

Stewart, William J. 2009. *Probability, Markov Chains, Queues, and
Simulation*. Princeton University Press.

Trivedi, Kishor S. 2002. *Probability and Statistics with Reliability,
Queuing, and Computer Science Applications*. 2nd ed. John Wiley & Sons.

Van Loan, Charles F. 1978. “Computing Integrals Involving the Matrix
Exponential.” *IEEE Transactions on Automatic Control* 23 (3): 395–404.
<https://doi.org/10.1109/TAC.1978.1101743>.
