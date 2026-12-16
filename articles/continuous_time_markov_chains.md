# Continuous time Markov chains with the markovchain package

``` r
library(markovchain)
```

This vignette is a guided tour of the functions of the package for
continuous time Markov chains (CTMCs). It starts from the definition of
a chain and moves through simulation, transient and long-run behaviour,
absorption, rewards and phase-type laws, sensitivity, and finally
estimation from data and its uncertainty. Each section uses small
examples whose answer can be worked out by hand, and checks the output
of the package against that answer with
[`stopifnot()`](https://rdrr.io/r/base/stopifnot.html), so the vignette
fails to build if a result changes.

Three examples run through the text:

- a two-state molecule that jumps between an energy state and an excited
  state, the example of the introductory vignette of the package;
- an illness-death model with two causes of death, an absorbing chain of
  the kind used in actuarial science and biostatistics;
- a short observed trajectory of a machine that fails and is repaired.

Larger models, checked against published textbook results (a machine
shop, the M/M/c queue, a parallel system with repair, phase-type fits),
are in the vignette “Inventories, queues and decision processes: worked
examples”. This vignette does not repeat them and points to them where
they fit.

## From discrete to continuous time

A discrete time chain jumps at times $0,1,2,\ldots$. A continuous time
chain $X(t)$ on a finite state space $S$ can jump at any time. The
chains of the package are time homogeneous: the law of the future given
the present state does not depend on the past nor on the current time,
${\Pr}(X(s + t) = j \mid X(s) = i,X(u),u < s) = {\Pr}(X(t) = j \mid X(0) = i)$.
Such a chain is described by two ingredients ([Norris
1998](#ref-NorrisBook), Ch. 2):

- in state $i$ it stays for an exponential time with rate $q_{i}$ (the
  *holding rate*), the only continuous law with the memoryless property
  that the Markov property needs;
- when it leaves $i$, it goes to $j \neq i$ with probability $p_{ij}$,
  the transition matrix of the *jump chain* (or embedded chain).

Both are packed into the *generator* matrix $Q$, with off-diagonal
entries $q_{ij} = q_{i}p_{ij}$, the rates of the jumps from $i$ to $j$,
and diagonal entries $q_{ii} = -q_{i}$. Each row of $Q$ sums to zero.

A `ctmc` object is created from a generator. In the molecule example the
molecule leaves the energy state `sigma` at rate 3 and the excited state
`sigma_star` at rate 1:

``` r
energyStates <- c("sigma", "sigma_star")
Q <- matrix(c(-3, 3,
              1, -1), nrow = 2, byrow = TRUE,
            dimnames = list(energyStates, energyStates))
molecule <- new("ctmc", states = energyStates, byrow = TRUE,
                generator = Q, name = "Molecular transition model")
molecule
```

    An object of class "ctmc"
    Slot "states":
    [1] "sigma"      "sigma_star"

    Slot "byrow":
    [1] TRUE

    Slot "generator":
               sigma sigma_star
    sigma         -3          3
    sigma_star     1         -1

    Slot "name":
    [1] "Molecular transition model"

The holding rates are minus the diagonal;
[`generatorToTransitionMatrix()`](../reference/generatorToTransitionMatrix.md)
returns the jump chain. With two states the jump chain always moves to
the other state:

``` r
holdingRates <- -diag(Q)
holdingRates
```

         sigma sigma_star
             3          1 

``` r
jumpChain <- generatorToTransitionMatrix(Q)
jumpChain
```

               sigma sigma_star
    sigma          0          1
    sigma_star     1          0

``` r
stopifnot(all(abs(rowSums(Q)) < 1e-12),
          all.equal(unname(holdingRates), c(3, 1)),
          all.equal(unname(jumpChain), matrix(c(0, 1, 1, 0), 2)))
```

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
draws the generator as a graph whose edges carry the rates $q_{ij}$:

``` r
plot(molecule, edge.curved = 0.4, vertex.size = 45, vertex.color = "lightblue",
     vertex.label.color = "black", layout = matrix(c(-1, 1, 0, 0), 2))
```

![Graph of the two-state molecular chain, with rate 3 from sigma to
sigma_star and rate 1
back.](continuous_time_markov_chains_files/figure-html/molecule-plot-1.png)

## Building a generator from a model

Writing a generator entry by entry is error prone when the states are
combinations of several variables.
[`ctmcFromEvents()`](../reference/ctmcFromEvents.md) builds it from a
state space and a list of events, each with the change it makes to the
state and its rate as a function of the state.

Consider two machines that fail and are repaired independently: machine
1 fails at rate 1 and is repaired at rate 4, machine 2 fails at rate 2
and is repaired at rate 5. The state records which machines are down.
Since the two machines evolve independently, the generator of the pair
is the Kronecker sum
$Q_{1} \oplus Q_{2} = I \otimes Q_{1} + Q_{2} \otimes I$ of the
generators of the two machines, and its stationary distribution is the
product of theirs, $(4/5,1/5)$ and $(5/7,2/7)$([Norris
1998](#ref-NorrisBook), Ch. 3):

``` r
space <- expand.grid(down1 = 0:1, down2 = 0:1)
events <- list(
  fail1   = list(change = c(1, 0),  rate = function(s) if (s[["down1"]] == 0) 1 else 0),
  repair1 = list(change = c(-1, 0), rate = function(s) if (s[["down1"]] == 1) 4 else 0),
  fail2   = list(change = c(0, 1),  rate = function(s) if (s[["down2"]] == 0) 2 else 0),
  repair2 = list(change = c(0, -1), rate = function(s) if (s[["down2"]] == 1) 5 else 0))
machines <- ctmcFromEvents(space, events, name = "Two independent machines")
machines@generator
```

        0,0 1,0 0,1 1,1
    0,0  -3   1   2   0
    1,0   4  -6   0   2
    0,1   5   0  -6   1
    1,1   0   5   4  -9

``` r
Q1 <- matrix(c(-1, 1, 4, -4), 2, byrow = TRUE)
Q2 <- matrix(c(-2, 2, 5, -5), 2, byrow = TRUE)
kroneckerSum <- kronecker(diag(2), Q1) + kronecker(Q2, diag(2))
stopifnot(all.equal(unname(machines@generator), kroneckerSum),
          all.equal(as.numeric(steadyStates(machines)),
                    as.numeric(kronecker(c(5, 2) / 7, c(4, 1) / 5))))
```

Birth-death processes, whose generator is tridiagonal, have their own
constructor, [`birthDeathCTMC()`](../reference/birthDeathCTMC.md), from
the birth rates $\lambda_{n}$ and the death rates $\mu_{n}$. The M/M/1/3
queue, with arrivals at rate 1, service at rate 2 and room for 3
customers, has the truncated geometric stationary distribution
$\pi_{n} \propto (1/2)^{n}$, $n = 0,\ldots,3$([Gross et al.
2008](#ref-gross2008queueing)):

``` r
queue <- birthDeathCTMC(lambda = rep(1, 3), mu = rep(2, 3))
queue@generator
```

       0  1  2  3
    0 -1  1  0  0
    1  2 -3  1  0
    2  0  2 -3  1
    3  0  0  2 -2

``` r
piQueue <- as.numeric(steadyStates(queue))
stopifnot(all.equal(piQueue, 0.5^(0:3) / sum(0.5^(0:3))))
```

For larger systems built in the same way, see the machine shop
([`ctmcFromEvents()`](../reference/ctmcFromEvents.md)) and the M/M/c
queue ([`birthDeathCTMC()`](../reference/birthDeathCTMC.md)) in the
vignette of worked examples.

## Simulation

[`rctmc()`](../reference/rctmc.md) simulates a trajectory: the states
visited and the times at which they were entered. Either the number of
jumps `n` is given, or `n = Inf` and the simulation stops at time `T`.

``` r
rctmc(n = 4, ctmc = molecule, initDist = c(1, 0), out.type = "df")
```

          states              time
    1      sigma                 0
    2 sigma_star 0.192203423629204
    3      sigma 0.223780782737516
    4 sigma_star 0.329281188196753
    5      sigma  1.41934759681723

``` r
set.seed(2024)
path <- rctmc(n = Inf, ctmc = molecule, initDist = c(1, 0), T = 1000)
states <- path[[1]]; entryTimes <- path[[2]]
sojourns <- diff(c(entryTimes, 1000))
timeShare <- tapply(sojourns, states, sum) / 1000
timeShare
```

         sigma sigma_star
     0.2581303  0.7418697 

``` r
stopifnot(all(diff(entryTimes) > 0), all(states %in% energyStates),
          all(states[-1] != states[-length(states)]),
          abs(timeShare[["sigma"]] - 0.25) < 0.05)
```

Consecutive states always differ, because a CTMC records only actual
jumps. Over a long time the share of time spent in `sigma` approaches
$1/4$, its stationary probability (next sections).

## Transient behaviour

The transition probabilities $P_{ij}(t) = {\Pr}(X(t) = j \mid X(0) = i)$
solve Kolmogorov’s equations $P^{\prime}(t) = QP(t) = P(t)Q$, with
solution $P(t) = e^{tQ}$. For the two-state chain with rates $a$ (out of
the first state) and $b$ (out of the second) the solution is explicit
([Norris 1998, sec. 2.1](#ref-NorrisBook)):

$$P_{11}(t) = \frac{b}{a + b} + \frac{a}{a + b}e^{-(a + b)t},$$

that is $1/4 + (3/4)e^{-4t}$ for the molecule.
[`probabilityatT()`](../reference/probabilityatT.md) computes $e^{tQ}$
with a matrix exponential, or with `method = "uniformization"` as the
Poisson mixture $\sum_{k}e^{-qt}(qt)^{k}/k!\,(I + Q/q)^{k}$([Stewart
2009](#ref-stewart2009)), which has only non-negative terms:

``` r
P05 <- probabilityatT(molecule, 0.5)
P05
```

                   sigma sigma_star
    sigma      0.3515015  0.6484985
    sigma_star 0.2161662  0.7838338

``` r
P05u <- probabilityatT(molecule, 0.5, method = "uniformization")
p11 <- function(t) 1 / 4 + 3 / 4 * exp(-4 * t)
stopifnot(abs(P05["sigma", "sigma"] - p11(0.5)) < 1e-12,
          max(abs(P05 - P05u)) < 1e-9)
```

``` r
times <- seq(0, 2, by = 0.05)
plot(times, sapply(times, function(t) probabilityatT(molecule, t)["sigma", "sigma"]),
     type = "l", xlab = "t", ylab = "P(X(t) = sigma | X(0) = sigma)")
abline(h = 0.25, lty = 2)
```

![Probability of being in sigma at time t, starting from sigma,
decreasing from 1 to the stationary value
0.25.](continuous_time_markov_chains_files/figure-html/transient-plot-1.png)

[`occupationTime()`](../reference/occupationTime.md) gives the expected
time spent in each state during $\lbrack 0,t\rbrack$,
$M(t) = \int_{0}^{t}P(s)\, ds$, computed exactly from a block matrix
exponential ([Van Loan 1978](#ref-vanloan1978)). Integrating $P_{11}$
gives $M_{11}(t) = t/4 + (3/16)(1 - e^{-4t})$. With a discount rate
$\alpha$ and $t = \infty$ the integral of $e^{-\alpha s}P(s)$ is the
resolvent $(\alpha I - Q)^{-1}$:

``` r
M2 <- occupationTime(molecule, 2)
M2
```

                   sigma sigma_star
    sigma      0.6874371   1.312563
    sigma_star 0.4375210   1.562479

``` r
R <- occupationTime(molecule, Inf, discount = 0.1)
stopifnot(abs(M2["sigma", "sigma"] - (2 / 4 + 3 / 16 * (1 - exp(-8)))) < 1e-12,
          all.equal(unname(R), unname(solve(0.1 * diag(2) - Q))))
```

## Long-run behaviour

A finite CTMC is irreducible when its jump chain is, and then it is also
ergodic, because there is no periodicity in continuous time ([Norris
1998, sec. 3.6](#ref-NorrisBook)). The molecule is a clear example: its
jump chain alternates between the two states and has period 2, but the
CTMC converges, as the plot above shows.

``` r
c(irreducible = is.CTMCirreducible(molecule), ergodic = is.CTMCergodic(molecule))
```

    irreducible     ergodic
           TRUE        TRUE 

``` r
period(new("markovchain", transitionMatrix = jumpChain))
```

    [1] 2

The stationary distribution $\eta$ solves $\eta Q = 0$, with
$\sum_{k}\eta_{k} = 1$. It is related to the stationary distribution
$\pi$ of the jump chain by $\eta_{k} \propto \pi_{k}/q_{k}$: each visit
to $k$ lasts on average $1/q_{k}$. The jump chain of the molecule visits
both states equally often, but a visit to `sigma` lasts $1/3$ and a
visit to `sigma_star` lasts $1$, so $\eta = (1/4,3/4)$:

``` r
eta <- steadyStates(molecule)
eta
```

         sigma sigma_star
    [1,]  0.25       0.75

``` r
piJump <- steadyStates(new("markovchain", transitionMatrix = jumpChain))
weighted <- as.numeric(piJump) / unname(holdingRates)
stopifnot(all.equal(as.numeric(eta), c(1, 3) / 4),
          all.equal(as.numeric(eta), weighted / sum(weighted)))
```

A stationary chain is *time reversible* when the detailed balance
equations $\eta_{i}q_{ij} = \eta_{j}q_{ji}$ hold. Every irreducible
birth-death process is reversible, and so is any two-state chain;
[`is.TimeReversible()`](../reference/is.TimeReversible.md) checks the
equations:

``` r
c(molecule = is.TimeReversible(molecule), queue = is.TimeReversible(queue))
```

    molecule    queue
        TRUE     TRUE 

``` r
stopifnot(is.TimeReversible(molecule), is.TimeReversible(queue))
```

## First passage and absorption

[`ExpectedTime()`](../reference/ExpectedTime.md) gives the expected time
to reach a state. From `sigma` the only possible jump leads to
`sigma_star`, so the expected time is the mean holding time $1/3$:

``` r
ExpectedTime(molecule, 1, 2)
```

    [1] 0.3333333

``` r
stopifnot(abs(ExpectedTime(molecule, 1, 2) - 1 / 3) < 1e-12)
```

The illness-death model has two transient states, `healthy` and `ill`,
and two absorbing ones, death from other causes and death from the
disease. Rates are per year: a healthy person falls ill at rate 0.1 and
dies of other causes at rate 0.02; an ill person recovers at rate 0.3,
dies of other causes at rate 0.02 and of the disease at rate 0.18.

``` r
idStates <- c("healthy", "ill", "deadOther", "deadDisease")
Qid <- matrix(0, 4, 4, dimnames = list(idStates, idStates))
Qid["healthy", c("ill", "deadOther")] <- c(0.1, 0.02)
Qid["ill", c("healthy", "deadOther", "deadDisease")] <- c(0.3, 0.02, 0.18)
diag(Qid) <- -rowSums(Qid)
illnessDeath <- new("ctmc", states = idStates, generator = Qid,
                    name = "Illness-death model")
Qid
```

                healthy  ill deadOther deadDisease
    healthy       -0.12  0.1      0.02        0.00
    ill            0.30 -0.5      0.02        0.18
    deadOther      0.00  0.0      0.00        0.00
    deadDisease    0.00  0.0      0.00        0.00

Write $T$ for the block of the generator among the transient states and
$R$ for the block from the transient to the absorbing states. The matrix
$N = (-T)^{-1}$ holds the expected times spent in each transient state;
the mean times to absorption are $N\mathbf{1}$ and the absorption
probabilities $NR$([Norris 1998, sec. 3.3](#ref-NorrisBook)). Here

$$-T = \begin{pmatrix}
0.12 & {-0.1} \\
{-0.3} & 0.5
\end{pmatrix},\qquad N = \frac{1}{0.03}\begin{pmatrix}
0.5 & 0.1 \\
0.3 & 0.12
\end{pmatrix},$$

so a healthy person lives on average 20 more years, of which
$0.1/0.03 = 10/3$ ill, and an ill person 14; a healthy person dies of
the disease with probability $0.1 \cdot 0.18/0.03 = 0.6$.

``` r
meanAbsorptionTime(illnessDeath)
```

    healthy     ill
         20      14 

``` r
absorptionProbabilities(illnessDeath)
```

            deadOther deadDisease
    healthy      0.40        0.60
    ill          0.28        0.72

``` r
yearsIll <- expectedAbsorptionReward(illnessDeath, c(0, 1, 0, 0))
yearsIll
```

     healthy      ill
    3.333333 4.000000 

``` r
stopifnot(all.equal(unname(meanAbsorptionTime(illnessDeath)), c(20, 14)),
          all.equal(unname(absorptionProbabilities(illnessDeath)),
                    matrix(c(0.4, 0.28, 0.6, 0.72), 2)),
          abs(yearsIll[["healthy"]] - 10 / 3) < 1e-12)
```

[`expectedAbsorptionReward()`](../reference/ctmcAbsorption.md) adds up a
reward per unit of time spent in each state until absorption; with
reward 1 in `ill` it gives the expected years of illness.

## Rewards and present values

Expected values are only part of the story.
[`absorptionRewardMoments()`](../reference/absorptionRewardMoments.md)
gives the raw moments of the reward accumulated until absorption,
[`absorptionRewardVariance()`](../reference/absorptionRewardMoments.md)
and
[`absorptionRewardCovariance()`](../reference/absorptionRewardMoments.md)
its variance and covariances, computed by the recursions of Daalen and
Caswell ([2017](#ref-vandaalen2017lifetime)).

A component passes through two stages, each exponential with rate
$\lambda$, and then fails. Its lifetime is Erlang with raw moments
$2/\lambda$, $6/\lambda^{2}$ and $24/\lambda^{3}$([Feller
1968](#ref-feller1968), Ch. XVII). The two sojourns are independent, so
the covariance matrix of the times spent in the two stages is diagonal
with entries $1/\lambda^{2}$.

``` r
l <- 3; st <- c("stage1", "stage2", "failed")
Qerl <- matrix(c(-l, l, 0, 0, -l, l, 0, 0, 0), 3, byrow = TRUE,
               dimnames = list(st, st))
erlang <- new("ctmc", generator = Qerl, states = st)
m <- absorptionRewardMoments(erlang, c(1, 1, 0), k = 1:3, initial = "stage1")
m[1, , 1]
```

            1         2         3
    0.6666667 0.6666667 0.8888889 

``` r
time <- cbind(stage1 = c(1, 0, 0), stage2 = c(0, 1, 0))
V <- absorptionRewardCovariance(erlang, time, initial = "stage1")[, , 1]
V
```

              stage1    stage2
    stage1 0.1111111 0.0000000
    stage2 0.0000000 0.1111111

``` r
stopifnot(max(abs(m[1, , 1] - c(2 / l, 6 / l^2, 24 / l^3))) < 1e-12,
          max(abs(V - diag(1 / l^2, 2))) < 1e-12)
```

[`discountedRewardMoments()`](../reference/absorptionRewardMoments.md)
discounts the rewards at a continuous rate $\delta$, the force of
interest of actuarial science. A life annuity pays continuously at rate
1 per year while the insured is alive. With a constant force of
mortality $\mu$ the lifetime is exponential and the present value of the
payments is $(1 - e^{-\delta T_{\mu}})/\delta$. Its expected value is
$\bar{a} = 1/(\delta + \mu)$ and its variance
$({}^{2}\bar{A} - {\bar{A}}^{2})/\delta^{2}$, where
$\bar{A} = \mu/(\mu + \delta)$ and ${}^{2}\bar{A} = \mu/(\mu + 2\delta)$
are the expected present values of a unit paid at death at rates
$\delta$ and $2\delta$([Bowers et al. 1997](#ref-bowers1997actuarial),
Ch. 5):

``` r
mu <- 0.05; delta <- 0.03
lifeStates <- c("alive", "dead")
life <- new("ctmc", states = lifeStates,
            generator = matrix(c(-mu, mu, 0, 0), 2, byrow = TRUE,
                               dimnames = list(lifeStates, lifeStates)))
annuity <- discountedRewardMoments(life, c(1, 0), discount = delta, k = 1:2,
                                   initial = "alive")[1, , 1]
c(mean = annuity[[1]], variance = annuity[[2]] - annuity[[1]]^2)
```

        mean variance
    12.50000 71.02273 

``` r
Abar <- mu / (mu + delta); A2bar <- mu / (mu + 2 * delta)
stopifnot(abs(annuity[[1]] - 1 / (delta + mu)) < 1e-12,
          abs(annuity[[2]] - annuity[[1]]^2 - (A2bar - Abar^2) / delta^2) < 1e-10)
```

## Phase-type laws and quasi-stationarity

The time until absorption of a CTMC has a *phase-type* distribution,
defined by the initial distribution $\alpha$ on the transient states and
the block $T$: its survival function is $\alpha e^{tT}\mathbf{1}$ and
its raw moments are $k!\,\alpha N^{k}\mathbf{1}$.
[`phaseType()`](../reference/phaseType.md) builds the law from a chain
and a starting state or distribution, and
[`dphasetype()`](../reference/phaseType.md),
[`pphasetype()`](../reference/phaseType.md),
[`qphasetype()`](../reference/phaseType.md),
[`rphasetype()`](../reference/phaseType.md) and
[`phaseTypeMoments()`](../reference/phaseType.md) work as the usual
distribution functions of R.

For a healthy person in the illness-death model the mean is 20, as
above, and the second moment is $2\alpha N^{2}\mathbf{1} = 760$, so the
standard deviation is $\sqrt{760 - 400} = 18.97$ years. The distribution
function at 10 years is also the probability of being in either
absorbing state at time 10, read from $P(10)$:

``` r
lifetime <- phaseType(illnessDeath, "healthy")
lifetime
```

    Continuous phase-type distribution with 2 phases
    Initial probabilities:
    healthy     ill
          1       0
    Sub-generator:
            healthy  ill
    healthy   -0.12  0.1
    ill        0.30 -0.5
    Mean 20, standard deviation 18.97

``` r
phaseTypeMoments(lifetime)
```

      1   2
     20 760 

``` r
P10 <- probabilityatT(illnessDeath, 10)
c(pphasetype = pphasetype(10, lifetime),
  transient = sum(P10["healthy", c("deadOther", "deadDisease")]))
```

    pphasetype  transient
     0.3733322  0.3733322 

``` r
qphasetype(0.5, lifetime)
```

    [1] 14.27444

``` r
stopifnot(all.equal(unname(phaseTypeMoments(lifetime)), c(20, 760)),
          abs(pphasetype(10, lifetime) -
              sum(P10["healthy", c("deadOther", "deadDisease")])) < 1e-10,
          abs(pphasetype(qphasetype(0.5, lifetime), lifetime) - 0.5) < 1e-8)
```

The median lifetime, 14.3 years, is well below the mean, since the law
is skewed to the right. [`fitPhaseType()`](../reference/fitPhaseType.md)
fits a phase-type law to observed durations; examples are in the
vignette of worked examples.

Conditioned on not being absorbed yet, the distribution over the
transient states converges to the *quasi-stationary distribution*
([Darroch and Seneta 1965](#ref-darroch1965)): the normalised left
eigenvector of $T$ for its eigenvalue closest to zero, $-\gamma$. The
decay rate $\gamma$ is the eventual rate of absorption. For the
illness-death model the eigenvalues of $T$ solve
$x^{2} + 0.62x + 0.03 = 0$, so
$\gamma = (0.62 - \sqrt{0.62^{2} - 0.12})/2$:

``` r
qsd <- quasiStationary(illnessDeath)
qsd$distribution
```

      healthy       ill
    0.8172178 0.1827822 

``` r
qsd$decayRate
```

    [1] 0.0529008

``` r
Tblock <- Qid[1:2, 1:2]
e <- eigen(t(Tblock))
v <- e$vectors[, which.max(e$values)]
stopifnot(all.equal(unname(qsd$distribution), v / sum(v)),
          abs(qsd$decayRate - (0.62 - sqrt(0.62^2 - 0.12)) / 2) < 1e-12)
```

Among long-term survivors about 82% are healthy, and they die at the
eventual rate of 0.053 per year.

## Sensitivity

How much does a result change when a rate changes?
[`markovSensitivity()`](../reference/markovSensitivity.md) gives the
derivatives of a property of the chain with respect to its rates,
[`markovElasticity()`](../reference/markovSensitivity.md) the relative
changes for relative changes of the rates ([Caswell
2019](#ref-caswell2019sensitivity)), and
[`markovConditionNumber()`](../reference/markovSensitivity.md) the
largest row sum of the absolute elasticities, a measure of how
ill-conditioned the property is.

For the two-state chain the stationary probability of the first state is
$\eta_{1} = b/(a + b)$. Its derivative with respect to $a$ is
$-b/(a + b)^{2} = -1/16$, and its elasticity $-a/(a + b) = -3/4$:

``` r
S <- markovSensitivity(molecule)
S$jacobian
```

               sigma_star->sigma sigma->sigma_star
    sigma                 0.1875           -0.0625
    sigma_star           -0.1875            0.0625

``` r
E <- markovElasticity(molecule)
E
```

               sigma_star->sigma sigma->sigma_star
    sigma                   0.75             -0.75
    sigma_star             -0.25              0.25

``` r
markovConditionNumber(molecule)
```

    [1] 1.5

``` r
stopifnot(abs(S$jacobian["sigma", "sigma->sigma_star"] + 1 / 16) < 1e-10,
          abs(E["sigma", "sigma->sigma_star"] + 3 / 4) < 1e-10,
          abs(markovConditionNumber(molecule) - 1.5) < 1e-10)
```

The elasticities in each row sum to zero, since multiplying every rate
by the same factor only changes the time scale and leaves $\eta$
unchanged.

## Estimation from a trajectory

If a trajectory is observed exactly, the maximum likelihood estimate of
a rate is the number of jumps from $i$ to $j$ divided by the total time
spent in $i$, ${\widehat{q}}_{ij} = n_{ij}/T_{i}$([Lando and Skødeberg
2002](#ref-lando2002analyzing)). The time at risk must include the last
sojourn even if it is still running when observation stops (it is
*censored*). [`ctmcFit()`](../reference/ctmcFit.md) takes the states and
the entry times, and the end of observation as `endTime`.

A machine is observed from time 0 to time 10. It is working (`"a"`) at
0, fails at 2, is repaired at 3, fails again at 7 and is still under
repair when observation stops: two failures in $2 + 4 = 6$ time units of
work, one repair in $1 + 3 = 4$ time units of repair.

``` r
machinePath <- list(c("a", "b", "a", "b"), c(0, 2, 3, 7))
censored <- ctmcFit(machinePath, endTime = 10)
censored$estimate@generator
```

               a          b
    a -0.3333333  0.3333333
    b  0.2500000 -0.2500000

``` r
stopifnot(abs(censored$estimate@generator["a", "b"] - 2 / 6) < 1e-12,
          abs(censored$estimate@generator["b", "a"] - 1 / 4) < 1e-12)
```

Without `endTime` the repair in progress at time 10 is ignored and the
repair rate is estimated as $1/1$, four times too high on these data:

``` r
ctmcFit(machinePath)$estimate@generator
```

               a          b
    a -0.3333333  0.3333333
    b  1.0000000 -1.0000000

``` r
stopifnot(abs(ctmcFit(machinePath)$estimate@generator["b", "a"] - 1) < 1e-12)
```

## Uncertainty of the estimates

`deltaMethodProperties(model = "ctmc")` gives delta method standard
errors and Wald intervals for any smooth function of the estimated
generator. The estimated rates are asymptotically independent, with
variance $q_{ij}/T_{i}$ estimated by ${\widehat{q}}_{ij}^{2}/n_{ij}$, so
the standard error of a rate is ${\widehat{q}}_{ij}/\sqrt{n_{ij}}$. On
so few data a symmetric interval would cross zero; with
`transform = "log"` the interval is built on the log scale,
${\exp}({\log}\widehat{q} \pm z/\sqrt{n})$, and with `"logit"` an
interval for a probability stays in $(0,1)$. The trajectory is passed
with its end of observation as a third element named `endTime`:

``` r
machineData <- list(c("a", "b", "a", "b"), c(0, 2, 3, 7), endTime = 10)
dm <- deltaMethodProperties(machineData, model = "ctmc",
  statistics = list(failure = function(chain) chain@generator["a", "b"],
                    repair = function(chain) chain@generator["b", "a"],
                    availability = function(chain) steadyStates(chain)[1, "a"]),
  transform = c("log", "log", "logit"))
dm
```

    Delta method for a continuous time Markov chain on 2 states

                 estimate     se    2.5%  97.5%
    failure        0.3333 0.2357 0.08337 1.3330
    repair         0.2500 0.2500 0.03522 1.7750
    availability   0.4286 0.2999 0.06368 0.8921

    Wald 95% intervals.

``` r
z <- qnorm(0.975)
stopifnot(all.equal(unname(dm$se[1:2]), c((1 / 3) / sqrt(2), 1 / 4)),
          all.equal(unname(dm$ci["failure", ]), (1 / 3) * exp(c(-1, 1) * z / sqrt(2))),
          abs(dm$estimate[["availability"]] - 0.25 / (1 / 3 + 0.25)) < 1e-12,
          dm$ci["availability", 1] > 0, dm$ci["availability", 2] < 1)
```

[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`confint()`](https://rdrr.io/r/stats/confint.html) (with another
`level` or `transform`) and
[`logLik()`](https://rdrr.io/r/stats/logLik.html) work on the result.
The log-likelihood of exactly observed data is
$\sum_{ij}(n_{ij}{\log}{\widehat{q}}_{ij} - {\widehat{q}}_{ij}T_{i})$:

``` r
confint(dm, level = 0.9)
```

                         5%       95%
    failure      0.10417330 1.0665988
    repair       0.04826020 1.2950629
    availability 0.09094025 0.8490083

``` r
ll <- 2 * log(1 / 3) - (1 / 3) * 6 + log(1 / 4) - (1 / 4) * 4
stopifnot(abs(as.numeric(logLik(dm)) - ll) < 1e-12)
```

With so few jumps the asymptotic intervals are only indicative.
`bootstrapProperties(model = "ctmc")` gives parametric bootstrap
intervals instead: it simulates trajectories from the fitted chain over
the same observation window, refits them and summarises the statistics.
Here it is applied to the long trajectory simulated from the molecule
above; the point estimate is the stationary distribution of the fitted
chain:

``` r
moleculeData <- list(states, entryTimes, endTime = 1000)
boot <- bootstrapProperties(moleculeData, model = "ctmc", nboot = 200, seed = 1)
boot
```

    Bootstrap of a Markov chain on 2 states (parametric, 200 replicates)

                            estimate      se   2.5%  97.5%
    steadyStates.sigma        0.2579 0.00981 0.2404 0.2780
    steadyStates.sigma_star   0.7421 0.00981 0.7220 0.7596

    Percentile 95% intervals.

``` r
fitted <- ctmcFit(list(states, entryTimes), endTime = 1000)$estimate
stopifnot(all.equal(unname(boot$estimate), as.numeric(steadyStates(fitted))),
          boot$ci[1, 1] < boot$estimate[1], boot$estimate[1] < boot$ci[1, 2])
```

## From a transition matrix to a generator

Data are often transition frequencies over a fixed period, such as a
yearly rating migration matrix $P$, rather than exact trajectories. A
generator with $e^{Q} = P$ is then a matrix logarithm of $P$, which may
not exist or may not be a valid generator: this is the *embedding
problem* ([Israel et al. 2001](#ref-israel2001finding)).
[`transition2Generator()`](../reference/transition2Generator.md)
computes ${\log}P$.

For a matrix with ratings A, B and the absorbing default D, the
logarithm is a valid generator (non-negative off-diagonal entries, rows
summing to zero), and the six-month transition matrix follows:

``` r
ratings <- c("A", "B", "D")
Pyear <- matrix(c(0.90, 0.08, 0.02,
                  0.10, 0.85, 0.05,
                  0,    0,    1), 3, byrow = TRUE,
                dimnames = list(ratings, ratings))
G <- transition2Generator(Pyear)
dimnames(G) <- list(ratings, ratings)
round(G, 4)
```

            A       B      D
    A -0.1105  0.0918 0.0187
    B  0.1147 -0.1679 0.0532
    D  0.0000  0.0000 0.0000

``` r
migration <- new("ctmc", states = ratings, generator = G)
round(probabilityatT(migration, 0.5), 4)
```

           A      B      D
    A 0.9475 0.0428 0.0097
    B 0.0535 0.9207 0.0258
    D 0.0000 0.0000 1.0000

``` r
stopifnot(all(G[row(G) != col(G)] >= 0), all(abs(rowSums(G)) < 1e-12),
          max(abs(expm::expm(G) - Pyear)) < 1e-10)
```

A transition matrix with a zero eigenvalue has no logarithm at all,
because ${\det}e^{Q} = e^{{tr}\, Q} > 0$. The weather chain of the
introductory vignette is such a case: its rows are linearly dependent,
so no generator reproduces it exactly over one day.

``` r
weather <- matrix(c(0.7, 0.2, 0.1,
                    0.3, 0.4, 0.3,
                    0.2, 0.45, 0.35), 3, byrow = TRUE)
det(weather)
```

    [1] -1.526557e-17

``` r
stopifnot(abs(det(weather)) < 1e-12)
```

When the logarithm exists but has negative off-diagonal entries,
[`freq2Generator()`](../reference/freq2Generator.md) gives regularised
estimates ([Kreinin and Sidelnikova 2001](#ref-freqArticle)). The
default, quasi-optimisation, replaces each row of ${\log}P$ by the
closest row of a generator in Euclidean norm: negative rates become zero
and the other entries are shifted by a common amount so that the row
sums to zero. When ${\log}P$ is already a generator, as for the rating
matrix above, it is returned unchanged. The **ctmcd** package also
offers likelihood-based estimators.

``` r
P <- matrix(c(0.70, 0.29, 0.01,
              0.10, 0.80, 0.10,
              0.01, 0.30, 0.69), 3, byrow = TRUE,
            dimnames = list(c("x", "y", "z"), c("x", "y", "z")))
round(transition2Generator(P), 4)
```

            [,1]    [,2]    [,3]
    [1,] -0.3848  0.3987 -0.0139
    [2,]  0.1375 -0.2760  0.1385
    [3,] -0.0149  0.4157 -0.4008

``` r
Qreg <- freq2Generator(P)
round(Qreg, 4)
```

            x       y       z
    x -0.3918  0.3918  0.0000
    y  0.1375 -0.2760  0.1385
    z  0.0000  0.4082 -0.4082

``` r
stopifnot(all(Qreg[row(Qreg) != col(Qreg)] >= 0),
          all(abs(rowSums(Qreg)) < 1e-12),
          max(abs(freq2Generator(Pyear) - G)) < 1e-10)
```

## Summary

| Section                           | Functions                                                                                                                                                                                                                                              | Checked against                                              |
|:----------------------------------|:-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|:-------------------------------------------------------------|
| From discrete to continuous time  | `new("ctmc")`, [`generatorToTransitionMatrix()`](../reference/generatorToTransitionMatrix.md), [`plot()`](https://rdrr.io/r/graphics/plot.default.html)                                                                                                | rows of $Q$ sum to zero; jump chain                          |
| Building a generator              | [`ctmcFromEvents()`](../reference/ctmcFromEvents.md), [`birthDeathCTMC()`](../reference/birthDeathCTMC.md)                                                                                                                                             | Kronecker sum and product form; truncated geometric law      |
| Simulation                        | [`rctmc()`](../reference/rctmc.md)                                                                                                                                                                                                                     | share of time close to $1/4$ (simulated)                     |
| Transient behaviour               | [`probabilityatT()`](../reference/probabilityatT.md), [`occupationTime()`](../reference/occupationTime.md)                                                                                                                                             | $1/4 + (3/4)e^{-4t}$ and its integral; resolvent             |
| Long-run behaviour                | [`is.CTMCirreducible()`](../reference/is.CTMCirreducible.md), [`is.CTMCergodic()`](../reference/is.CTMCergodic.md), [`steadyStates()`](../reference/steadyStates.md), [`is.TimeReversible()`](../reference/is.TimeReversible.md)                       | $\eta_{k} \propto \pi_{k}/q_{k}$                             |
| First passage and absorption      | [`ExpectedTime()`](../reference/ExpectedTime.md), [`meanAbsorptionTime()`](../reference/meanAbsorptionTime.md), [`absorptionProbabilities()`](../reference/absorptionProbabilities.md), [`expectedAbsorptionReward()`](../reference/ctmcAbsorption.md) | $N = (-T)^{-1}$ by hand                                      |
| Rewards and present values        | [`absorptionRewardMoments()`](../reference/absorptionRewardMoments.md), [`absorptionRewardCovariance()`](../reference/absorptionRewardMoments.md), [`discountedRewardMoments()`](../reference/absorptionRewardMoments.md)                              | Erlang moments; life annuity mean and variance               |
| Phase-type and quasi-stationarity | [`phaseType()`](../reference/phaseType.md), [`pphasetype()`](../reference/phaseType.md), [`qphasetype()`](../reference/phaseType.md), [`phaseTypeMoments()`](../reference/phaseType.md), [`quasiStationary()`](../reference/quasiStationary.md)        | $k!\,\alpha N^{k}\mathbf{1}$; $P(t)$; closed-form eigenvalue |
| Sensitivity                       | [`markovSensitivity()`](../reference/markovSensitivity.md), [`markovElasticity()`](../reference/markovSensitivity.md), [`markovConditionNumber()`](../reference/markovSensitivity.md)                                                                  | derivative of $b/(a + b)$                                    |
| Estimation                        | [`ctmcFit()`](../reference/ctmcFit.md)                                                                                                                                                                                                                 | jumps divided by time at risk                                |
| Uncertainty                       | [`deltaMethodProperties()`](../reference/deltaMethodProperties.md), [`confint()`](https://rdrr.io/r/stats/confint.html), [`logLik()`](https://rdrr.io/r/stats/logLik.html), [`bootstrapProperties()`](../reference/bootstrapProperties.md)             | $\widehat{q}/\sqrt{n}$; log-scale interval; log-likelihood   |
| From a transition matrix          | [`transition2Generator()`](../reference/transition2Generator.md)                                                                                                                                                                                       | $e^{G} = P$; zero determinant                                |

## References

Bowers, Newton L., Hans U. Gerber, James C. Hickman, Donald A. Jones,
and Cecil J. Nesbitt. 1997. *Actuarial Mathematics*. 2nd ed. Society of
Actuaries.

Caswell, Hal. 2019. *Sensitivity Analysis: Matrix Methods in Demography
and Ecology*. Springer.

Daalen, Silke F. van, and Hal Caswell. 2017. “Lifetime Reproductive
Output: Individual Stochasticity, Variance, and Sensitivity Analysis.”
*Theoretical Ecology* 10: 355–74.

Darroch, J. N., and E. Seneta. 1965. “On Quasi-Stationary Distributions
in Absorbing Discrete-Time Finite Markov Chains.” *Journal of Applied
Probability* 2 (1): 88–100. <https://doi.org/10.2307/3211876>.

Feller, William. 1968. *An Introduction to Probability Theory and Its
Applications*. 3rd ed. Vol. 1. John Wiley & Sons.

Gross, Donald, John F. Shortle, James M. Thompson, and Carl M. Harris.
2008. *Fundamentals of Queueing Theory*. 4th ed. John Wiley & Sons.
<https://doi.org/10.1002/9781118625651>.

Israel, Robert B, Jeffrey S Rosenthal, and Jason Z Wei. 2001. “Finding
Generators for Markov Chains via Empirical Transition Matrices, with
Applications to Credit Ratings.” *Mathematical Finance* 11 (2): 245–65.

Kreinin, Alexander, and Marina Sidelnikova. 2001. “Regularization
Algorithms for Transition Matrices.” *Algo Research Quarterly* 4 (1/2):
23–40.

Lando, David, and Torben M. Skødeberg. 2002. “Analyzing Rating
Transitions and Rating Drift with Continuous Observations.” *Journal of
Banking & Finance* 26 (2–3): 423–44.

Norris, J. R. 1998. *Markovchains*. Cambridge University Press.

Stewart, William J. 2009. *Probability, Markov Chains, Queues, and
Simulation*. Princeton University Press.

Van Loan, Charles F. 1978. “Computing Integrals Involving the Matrix
Exponential.” *IEEE Transactions on Automatic Control* 23 (3): 395–404.
<https://doi.org/10.1109/TAC.1978.1101743>.
