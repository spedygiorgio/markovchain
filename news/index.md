# Changelog

## markovchain 1.3.0

- [`ctmcFitPanel()`](../reference/ctmcFitPanel.md) returns in `closed`
  the states that the model lets the chain leave but whose rates were
  all estimated at zero, and
  [`ctmcPanelProperties()`](../reference/ctmcPanelProperties.md) uses
  it. The EM algorithm usually stops at a very small rate instead of
  zero, and such states were missed: there was no warning, and the
  bootstrap interval of
  [`meanAbsorptionTime()`](../reference/meanAbsorptionTime.md) was made
  of arbitrary values and could leave the estimate out. A state is now
  in `closed` when the expected number of exits is negligible and its
  exit rate is far below the largest one, so slow rates with observed
  exits are not affected. A statistic that is lost in all the refits
  gets `NA` limits with a warning, and the others keep their intervals.
- [`probabilityatT()`](../reference/probabilityatT.md) accepts the
  initial state `x0` by name, as
  [`occupationTime()`](../reference/occupationTime.md) does, and not
  only by index.
- [`impreciseProbabilityatT()`](../reference/impreciseProbabilityatT.md)
  accepts times `t` and `s` that are not whole numbers also with the C++
  code (the default), which used to require integers.
- Continuous time chains with very large or very small rates:
  [`kemenyConstant()`](../reference/kemenyConstant.md) for `ctmc`
  objects, and the value of
  `markovSensitivity(statistic = "kemenyConstant")`, lost their digits
  to cancellation when the rates were large (relative error of 1e-4 for
  rates of order 1e6, completely wrong for 1e9), without a warning.
  Kemeny’s constant, the mean first passage and recurrence times and the
  sensitivities of irreducible chains are now computed from the
  generator divided by its largest exit rate, so they no longer depend
  on the time unit. The tests multiply the rates by factors from 1e-13
  to 1e12.
- The checks on generators follow the size of the rates. The rows of a
  `ctmc` must sum to zero up to 5e-6, as before, or up to the rounding
  error of the sum when the rates are very large (most valid generators
  with rates of order 1e11 were rejected). When the sums are within that
  limit but above 0.1% of the largest rate, as in a generator with small
  rates copied from a table with few decimals, there is now a warning
  that says how to correct the diagonal.
  [`generatorToTransitionMatrix()`](../reference/generatorToTransitionMatrix.md)
  takes a state as absorbing if its exit rate is below 1e-10, or 1e-10
  times the largest one when all the rates are below 1; every state of a
  chain with rates of order 1e-11 used to be absorbing.
- `impreciseProbabilityatT(useRCpp = FALSE)` always returned the
  probabilities of the last state, whatever `i`, and made one step too
  many; it now agrees with the C++ code (the default, which was right).
- [`ctmcFitPanel()`](../reference/ctmcFitPanel.md) warns when every rate
  of leaving a state was estimated at zero although `allowed` lets the
  chain leave it.
  [`meanAbsorptionTime()`](../reference/meanAbsorptionTime.md) of the
  estimate then counts that state as absorbing and gives a finite time,
  also when the time to the other absorbing states is infinite. Only
  [`ctmcPanelProperties()`](../reference/ctmcPanelProperties.md) used to
  warn. The estimates do not change.
- [`steadyStates()`](../reference/steadyStates.md) for a `ctmc` whose
  only closed class is an absorbing state returns the distribution that
  puts all the mass on it. It used to divide by the exit rate of that
  state, which is zero, and returned `NaN`. Chains with several closed
  classes still give `NULL` with a warning.
- [`freq2Generator()`](../reference/freq2Generator.md) warns when the
  matrix has a negative eigenvalue, so that its principal logarithm is
  not real, or is singular to working precision. The warning gives the
  reason and the largest absolute difference between `exp(t Q)`, with
  `Q` the returned generator, and the matrix. The estimate does not
  change; it used to be returned without a warning, even when it was far
  from reproducing the matrix.
- [`ctmcFitPanel()`](../reference/ctmcFitPanel.md) gives standard errors
  only when the EM algorithm has converged and the observed information
  is positive definite, beyond the rounding error of the numerical
  Hessian. It used to check only that its inverse had no negative entry
  on the diagonal, which an indefinite matrix can satisfy. The warning
  says whether the information is singular or not positive definite.
  When a rate is so close to zero that the data say nothing about its
  logarithm, it is treated as a rate on the boundary (`NA`) and the
  other rates keep their standard errors; one such rate could make the
  whole matrix singular.
- `ctmcPanelProperties(method = "bootstrap")` leaves out the refits that
  did not converge, which used to enter the percentiles. They are still
  counted in `unconverged`, and a warning is given when more than 5% of
  the refits are left out.
- [`ctmcPanelProperties()`](../reference/ctmcPanelProperties.md) detects
  a state that the model lets the chain leave but whose rates were all
  estimated at zero. Such a state is absorbing in the estimate, and
  [`meanAbsorptionTime()`](../reference/meanAbsorptionTime.md) gave the
  time to it or to the other absorbing states, a finite value in place
  of an infinite one. The bootstrap omits the affected statistics of
  those replicates with a warning and counts the refits in `closed`; at
  the estimate itself there is a warning.
- The refits of `ctmcPanelProperties(method = "bootstrap")` no longer
  keep at zero the rates that were estimated at zero. They started from
  the estimate, where such a rate is a very small positive number that
  the EM algorithm raises too slowly, so some refits stopped below the
  maximum of the likelihood and the intervals ignored the uncertainty of
  those rates. The allowed rates now start at 1% of the largest exit
  rate or more.
- `ctmc` objects now have
  [`show()`](https://rdrr.io/r/methods/show.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) methods.
  [`show()`](https://rdrr.io/r/methods/show.html) (and
  [`print()`](https://rdrr.io/r/base/print.html)) prints the name, the
  states, the orientation and the generator, as for `markovchain`
  objects, instead of the four slots.
  [`summary()`](https://rdrr.io/r/base/summary.html) prints and returns
  (invisibly) the recurrent and transient classes, whether the chain is
  irreducible, the absorbing states and, when they exist, the stationary
  distribution of an irreducible chain or the expected times to
  absorption of a chain with absorbing states.
- `rctmc(out.type = "df")` returned the times as character, because the
  data frame was built from a character matrix (the documentation says
  numeric): the columns are now `states` (character) and `time`
  (numeric), with the same values as the list output.
- The `Description` of the package no longer says that continuous time
  support is basic.
- Added [`ctmcPanelProperties()`](../reference/ctmcPanelProperties.md),
  standard errors and confidence intervals for functions of the
  generator estimated by
  [`ctmcFitPanel()`](../reference/ctmcFitPanel.md) (the mean time to
  absorption, the absorption probabilities, the stationary distribution,
  or any function of a `ctmc` object). `method = "delta"` (the default)
  takes the covariance matrix of the rates of the fit to the statistics
  through the closed Jacobians of
  [`markovSensitivity()`](../reference/markovSensitivity.md) (central
  differences for functions you supply); rates on the boundary of the
  parameter space, which have no variance, are held fixed with a
  warning. `method = "bootstrap"` resamples the subjects, refits the
  model (same states, allowed transitions and `deathExact`) and returns
  percentile intervals; `seed` leaves the caller’s random stream
  untouched. [`ctmcFitPanel()`](../reference/ctmcFitPanel.md) now also
  returns `args`, the column names and tolerances used, which the
  bootstrap needs. The tests check the delta method against the closed
  form for a two-state chain, against a direct computation with
  `fit$vcov`, the mean absorption times of the `cav` data against
  [`msm::efpt.msm()`](https://chjackson.github.io/msm/reference/efpt.msm.html),
  and the reproducibility of the bootstrap.
- [`ctmcFitPanel()`](../reference/ctmcFitPanel.md) gains `deathExact`,
  for absorbing states (usually death) whose time of entry is known
  exactly, as the `deathexact` argument of msm: the interval that ends
  with the entry into such a state contributes the density
  `sum over k of P(d)[a, k] q[k, b]` (the chain is in some unknown state
  just before the jump) instead of the probability `P(d)[a, b]`, and the
  EM algorithm adds the expected origin of the final jump to the jump
  counts. `deathExact = TRUE` selects all the absorbing states declared
  by `allowed`. The default (`NULL`) leaves the fit unchanged. On the
  `cav` data of msm the log likelihood (-2 log L = 3968.798), the rates
  and their standard errors agree with `msm(..., deathexact = 4)`; the
  tests check this, a direct computation of the likelihood and a
  vanishing gradient at the estimate.
- [`rctmc()`](../reference/rctmc.md) runs its simulation loop in C++
  instead of an R loop that grew its result with
  [`c()`](https://rdrr.io/r/base/c.html) at every jump: 100,000 jumps
  take 0.006 s instead of 53 s, and a million jumps 0.07 s. The random
  numbers are drawn in the same order and with the same arithmetic as
  before ([`rexp()`](https://rdrr.io/r/stats/Exponential.html) for the
  holding times, the algorithm of
  [`sample()`](https://rdrr.io/r/base/sample.html) for the next state),
  so a given seed gives exactly the same path; the tests compare the two
  bit for bit, including time horizons, absorbing states and generators
  given by columns. The output, `out.type = "df"` included, is
  unchanged.
- Methods for `ctmc` objects of functions that were available only for
  discrete time chains and failed with “unable to find an inherited
  method”:
  [`communicatingClasses()`](../reference/structuralAnalysis.md),
  [`recurrentClasses()`](../reference/structuralAnalysis.md),
  [`transientClasses()`](../reference/structuralAnalysis.md),
  [`transientStates()`](../reference/structuralAnalysis.md),
  [`absorbingStates()`](../reference/structuralAnalysis.md),
  [`is.irreducible()`](../reference/is.irreducible.md),
  [`is.accessible()`](../reference/is.accessible.md) and
  [`hittingProbabilities()`](../reference/hittingProbabilities.md) (the
  structure and the hitting probabilities of the embedded jump chain),
  and, for irreducible chains,
  [`meanFirstPassageTime()`](../reference/meanFirstPassageTime.md)
  (between every pair of states or to a set of states, in time units),
  [`meanRecurrenceTime()`](../reference/meanRecurrenceTime.md),
  [`kemenyConstant()`](../reference/kemenyConstant.md),
  [`spectralGap()`](../reference/spectralGap.md) and
  [`relaxationTime()`](../reference/relaxationTime.md). The tests check
  them against closed forms for two states, one linear system per
  destination, the sum of `-1 / lambda`, and the uniformized discrete
  time chain `I + Q / q`, whose first passage times and Kemeny constant,
  divided by `q`, are those of the continuous chain.
- Added [`ctmcFitPanel()`](../reference/ctmcFitPanel.md), maximum
  likelihood estimation of the generator of a continuous time Markov
  chain observed only at discrete, possibly irregular, times (panel
  data: visits, rating reviews, inspections), where
  [`ctmcFit()`](../reference/ctmcFit.md) needs the exact time of every
  jump. It maximizes the likelihood conditional on the first observation
  of each subject, as the msm package does, with the EM algorithm of
  Bladt and Sorensen (2005); the expected numbers of jumps and holding
  times of all the intervals of one length come from a single matrix
  exponential of order `2n` (Van Loan 1978), computed in C++.
  Transitions can be restricted with `allowed` (absorbing states,
  progressive models); standard errors come from the Hessian of the log
  likelihood, and [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`coef()`](https://rdrr.io/r/stats/coef.html) work on the result. The
  tests check it against the closed form for equally spaced observations
  (the matrix logarithm of the empirical transition matrix), against a
  vanishing gradient of the likelihood and against the estimates,
  standard errors and log likelihood of msm.
- Faster parametric bootstrap of continuous time chains:
  `bootstrapProperties(model = "ctmc")` now simulates the paths in C++
  instead of an R loop over the jumps. It draws the random numbers
  exactly as before (the holding time with
  [`rexp()`](https://rdrr.io/r/stats/Exponential.html), the next state
  with R’s algorithm of
  [`sample.int()`](https://rdrr.io/r/base/sample.html)), so the
  replicates for a given `seed` are identical to those of earlier
  versions; the tests compare the two implementations bit for bit. With
  2,000 observed jumps and 200 replicates it takes 0.2 s instead of 4.9
  s.
- The sufficient statistics of exact CTMC trajectories (jump counts and
  holding times), used by `ctmcFit(endTime = )`,
  `deltaMethodProperties(model = "ctmc")` and
  `bootstrapProperties(model = "ctmc")`, are now computed without a loop
  over the jumps, about 7 times faster on long paths; the totals are
  added in the same order as before and are identical.
- [`markovSensitivity()`](../reference/markovSensitivity.md) (and
  through it
  [`deltaMethodProperties()`](../reference/deltaMethodProperties.md),
  [`markovElasticity()`](../reference/markovSensitivity.md) and
  [`markovConditionNumber()`](../reference/markovSensitivity.md))
  computes the Jacobians of the stationary distribution, mean first
  passage times, entropy rate, Kemeny’s constant, discounted occupation
  times and absorption statistics with closed rank-one formulas instead
  of one dense matrix product per parameter: for a 100-state chain the
  stationary distribution takes 0.05 s instead of 0.4 s. The results
  agree with the former computation up to rounding (relative differences
  below 1e-14 in the tests).
- [`freq2Generator()`](../reference/freq2Generator.md) no longer depends
  on the ‘ctmcd’ package: the three regularization methods of Kreinin
  and Sidelnikova (2001) are now computed internally, with the same
  arguments, and the function no longer returns `NULL` when ‘ctmcd’ is
  missing. The quasi-optimization estimate (`method = "QO"`, the
  default) is now the closest generator to `log(P) / t` in Euclidean
  norm, row by row. ‘ctmcd’ 1.4.4, which computed it before, always set
  the smallest off-diagonal rate of each row to zero, even when it was
  positive: when the matrix logarithm was already a valid generator it
  was not returned (for a rating matrix with an absorbing default state,
  the default rates of the best ratings became zero). Estimates with
  `"QO"` can therefore differ from earlier versions; those with `"DA"`,
  and with `"WA"` when the last row of the logarithm has no negative
  off-diagonal entry, do not change. The weighted adjustment now also
  regularizes the last row, and the diagonal adjustment always gives
  rows summing to zero. The tests check the estimates against the
  closed-form projection, a quadratic programme and ‘ctmcd’ where it is
  correct. The example of the GSoC vignette, whose count matrix had 15
  entries for 16 cells, is fixed.
- New vignette “Continuous time Markov chains with the markovchain
  package”: a guided tour of the functions for continuous time chains
  (generators, [`ctmcFromEvents()`](../reference/ctmcFromEvents.md) and
  [`birthDeathCTMC()`](../reference/birthDeathCTMC.md),
  [`rctmc()`](../reference/rctmc.md),
  [`probabilityatT()`](../reference/probabilityatT.md),
  [`occupationTime()`](../reference/occupationTime.md), ergodicity and
  stationarity, absorption, reward moments and discounted rewards,
  phase-type laws,
  [`quasiStationary()`](../reference/quasiStationary.md), sensitivity,
  [`ctmcFit()`](../reference/ctmcFit.md) with `endTime`,
  [`deltaMethodProperties()`](../reference/deltaMethodProperties.md) and
  [`bootstrapProperties()`](../reference/bootstrapProperties.md) with
  `model = "ctmc"`, the embedding problem), each example checked with
  [`stopifnot()`](https://rdrr.io/r/base/stopifnot.html) against a
  closed-form result. The section on continuous time chains of the
  introductory vignette is shortened to a summary that points to it; its
  example of the matrix logarithm of the weather chain is dropped,
  because that transition matrix is singular and has no generator. The
  examples of reward moments of an Erlang lifetime and of a censored
  [`ctmcFit()`](../reference/ctmcFit.md) path move from the vignette of
  worked examples to the new one.
- Added raw and discounted state reward moments, variance, standard
  deviation and covariance up to absorption for discrete and continuous
  time chains.
- [`probabilityatT()`](../reference/probabilityatT.md) gains
  `method = "uniformization"`, which computes `P(t)` as the Poisson
  mixture of the powers of `I + Q / q`, `q` the largest exit rate,
  truncated when the remaining Poisson mass is below `epsilon` (default
  `1e-10`). All its terms are non-negative, so it gives a proper
  stochastic matrix for stiff generators. The default, the matrix
  exponential, is unchanged. The tests check it against the closed form
  for two states, the matrix exponential, absorbing chains, generators
  given by columns and the limit given by
  [`steadyStates()`](../reference/steadyStates.md). Contributed by
  Mauricio Ricardo Delgado Quintero.
- Added [`is.CTMCergodic()`](../reference/is.CTMCergodic.md): a finite
  continuous time Markov chain is ergodic if and only if it is
  irreducible, since there is no periodicity in continuous time (a
  birth-death process is ergodic although its embedded jump chain has
  period 2). Contributed by Mauricio Ricardo Delgado Quintero.
- [`is.CTMCirreducible()`](../reference/is.CTMCirreducible.md) now works
  for generators given by columns (`byrow = FALSE`); it used to build
  the embedded chain as if the generator were given by rows and failed
  with “Rows of transition matrix do not sum to one”. Fixed by Mauricio
  Ricardo Delgado Quintero.
- Added [`occupationTime()`](../reference/occupationTime.md), the
  expected occupation times of a continuous time Markov chain: the
  matrix `M(t)`, integral over `[0, t]` of `exp(sQ)`, whose entry
  `(i, j)` is the expected time spent in state `j` during `[0, t]` when
  starting from `i`, or one of its rows (`x0`, by index or name), or its
  product with an initial distribution (`initDist`). It is computed
  exactly, as a block of the exponential of the matrix `[Q I; 0 0] t`
  (Van Loan 1978), so absorbing states and reducible chains need no
  special treatment. The tests check it against the closed form for two
  states, numerical integration of
  [`probabilityatT()`](../reference/probabilityatT.md), the derivative
  `M'(t) = P(t)`, rows summing to `t` and the limit `M(t) / t` given by
  [`steadyStates()`](../reference/steadyStates.md). Contributed by
  Mauricio Ricardo Delgado Quintero.
- Added [`markovSensitivity()`](../reference/markovSensitivity.md),
  [`markovElasticity()`](../reference/markovSensitivity.md) and
  [`markovConditionNumber()`](../reference/markovSensitivity.md) for
  discrete and continuous time chains. The new `jacobianMethod` argument
  of [`deltaMethodProperties()`](../reference/deltaMethodProperties.md)
  selects analytical derivatives for supported statistics by default and
  retains numerical differentiation for custom statistics.
- Added [`finiteHorizonMDP()`](../reference/finiteHorizonMDP.md)
  (experimental: its arguments and the structure of its result may
  change), which solves finite horizon Markov decision processes
  (stochastic dynamic programming) by backward induction, returning the
  optimal value of every state at every epoch and an optimal policy. The
  process may be non-homogeneous: the transition matrices (one per
  action, plain, sparse or `markovchain` objects) and the rewards can be
  given once, as a list with one element per epoch, or as a function of
  the epoch. It maximizes expected total rewards or, with
  `criterion = "min"`, minimizes expected total costs. Actions not
  allowed in a state are marked by `NA`, or by `-Inf` (`Inf` when
  minimizing); a discount factor and a terminal (salvage) value are
  optional. The tests check it against the enumeration of all
  deterministic Markov policies of random non-homogeneous problems,
  against a problem solved by hand, and against the values and policies
  of two independent implementations from a probabilistic models course
  (an inventory problem and a 180-state, 12-epoch cost minimization with
  monthly transition matrices). Contributed by Mauricio Ricardo Delgado
  Quintero.
- Added [`birthDeathCTMC()`](../reference/birthDeathCTMC.md), which
  builds a continuous time birth-death process (a `ctmc` with a
  tridiagonal generator) from its birth and death rates, the continuous
  time counterpart of [`birthDeath()`](../reference/birthDeath.md); the
  documentation shows how to obtain M/M/c/K queues, finite source
  (machine repair) models and truncated M/M/infinity queues.
- [`steadyStates()`](../reference/steadyStates.md) for a `ctmc` whose
  generator is that of an irreducible birth-death process (non-zero only
  on the three central diagonals, with positive rates between adjacent
  states) now uses the closed form given by the detailed balance
  equations, computed on the log scale, instead of the eigenvector of
  the embedded chain. The results are the same up to rounding error
  (checked against the general method, against the closed forms of
  M/M/1/K, Erlang B and truncated Poisson laws, and against chains from
  course projects), and a 1501-state chain takes 0.02 s instead of 10 s.
  Other generators are handled as before. Contributed by Mauricio
  Ricardo Delgado Quintero.
- Added [`boundedRandomWalk()`](../reference/boundedRandomWalk.md), the
  chain of a random walk on `lower, ..., upper` with independent integer
  increments held at the boundaries,
  `X[n+1] = min(upper, max(lower, X[n] + xi))`: discrete time queues
  with a finite buffer, inventories with lost sales or finite dams
  (Moran’s model). The increment is given by its probabilities (finite
  support) or by its distribution function, in which case the matrix is
  exact for increments of infinite support, such as a Poisson number of
  arrivals minus departures, since only the increments between
  `-(upper - lower)` and `upper - lower` matter. The tests check it
  against the definition, against a hand-built discrete time queue from
  a course and against the uniform stationary law of the symmetric walk.
  Contributed by Mauricio Ricardo Delgado Quintero.
- Added [`ctmcFromEvents()`](../reference/ctmcFromEvents.md), which
  builds the `ctmc` of a system described by several variables
  (customers in each station, people in each activity, items in each
  stage) from a list of events, each with the change it makes to the
  state, fixed or depending on the state, and its rate, fixed or
  depending on the state: the way these models are usually written,
  instead of filling the generator cell by cell over a product state
  space. Events of positive rate that lead outside the given state space
  are an error by default, which reveals missing boundary conditions, or
  are blocked with `outside = "drop"`, which truncates infinite state
  spaces. The tests check it against generators written cell by cell for
  two course exam models (people dancing and resting in a zone of
  limited capacity; bags in inspection and transport with batch arrivals
  and a vehicle taking up to `m` bags) and against the product-form
  stationary distribution of two independent queues. Contributed by
  Mauricio Ricardo Delgado Quintero.
- Added [`thinningChain()`](../reference/thinningChain.md), the chain of
  a population in which each member stays from one period to the next
  with a given probability and new members arrive, up to a capacity:
  `X[n+1] = min(upper, Bin(X[n], survival) + A)`, the INAR(1) model of
  Al-Osh and Alzaid (1987) with a capacity, or a discrete time infinite
  server queue (passengers in the seats of a bus, customers in a system,
  a perishable stock). The arrivals are given by their probabilities or
  by their distribution function, exact for distributions of infinite
  support. The tests check it against enumeration of the stays and
  arrivals, against the matrix of a course exercise written by hand, and
  against the Poisson(`mu / (1 - survival)`) stationary law of the
  Poisson INAR(1). Contributed by Mauricio Ricardo Delgado Quintero.
- [`steadyStates()`](../reference/steadyStates.md) for `ctmc` objects
  now returns a real matrix. It used to return a complex one with zero
  imaginary parts (for example `0.3+0i`), because
  [`eigen()`](https://rdrr.io/r/base/eigen.html) of the non-symmetric
  transition matrix of the embedded chain gives complex eigenvectors;
  the imaginary part was checked to be zero but never dropped, so users
  had to write `Re(steadyStates(x))`. The values do not change, and
  reducible chains still give `NULL` with a warning. Reported and fixed
  by Mauricio Ricardo Delgado Quintero.
- [`occupationTime()`](../reference/occupationTime.md) gains a
  `discount` argument: with a discount rate `alpha > 0` it computes the
  discounted occupation times, the integral over `[0, t]` of
  `exp(-alpha s) exp(sQ)`, with the same block matrix exponential (with
  `Q - alpha I`), and also over an infinite horizon, `t = Inf`, as the
  resolvent `(alpha I - Q)^{-1}`. Multiplied by a vector of reward rates
  it gives the expected total discounted reward of a continuous time
  Markov chain. Contributed by Mauricio Ricardo Delgado Quintero.
- Added [`dtmcFromEvents()`](../reference/dtmcFromEvents.md), the
  discrete time counterpart of
  [`ctmcFromEvents()`](../reference/ctmcFromEvents.md): it builds the
  `markovchain` of a system described by several variables from events
  with their changes and probabilities per step, which may depend on the
  state; at most one event occurs in each step and the remaining
  probability is that of staying. Events that lead outside the state
  space are an error, blocked (`outside = "drop"`), or clamped to the
  bounds of each variable (`outside = "clamp"`). The common part of both
  functions is now an internal helper; the results of
  [`ctmcFromEvents()`](../reference/ctmcFromEvents.md) do not change.
  Contributed by Mauricio Ricardo Delgado Quintero.
- Added [`embeddedQueueChain()`](../reference/embeddedQueueChain.md),
  the Markov chain embedded in an M/G/1/K queue at departure epochs or
  in a GI/M/1/K queue at arrival epochs, with the general times given as
  a constant, a discrete distribution or a density (integrated with
  [`integrate()`](https://rdrr.io/r/stats/integrate.html)). The column
  of the full (M/G/1) or empty (GI/M/1) system takes the rest of the
  probability of each row. The tests check it against the M/M/1/K laws
  at departures and at arrivals, the Poisson and negative binomial
  counts of deterministic and Erlang times, and the Pollaczek-Khinchine
  mean. Contributed by Mauricio Ricardo Delgado Quintero.
- Added [`infiniteHorizonMDP()`](../reference/infiniteHorizonMDP.md)
  (experimental: its arguments and the structure of its result may
  change), which solves stationary Markov decision processes over an
  infinite horizon, with the same input as
  [`finiteHorizonMDP()`](../reference/finiteHorizonMDP.md) (transition
  matrices or `markovchain` objects per action, matched by state name;
  rewards with `NA` for actions not allowed; maximization or
  minimization): the expected total discounted reward by policy
  iteration or by value iteration with the stopping rule that guarantees
  an epsilon-optimal policy, or the long run average reward of unichain
  models by policy iteration or by relative value iteration on the
  aperiodic transformation. Added
  [`inducedChain()`](../reference/inducedChain.md), the `markovchain`
  followed under a stationary policy, so that an optimal or a heuristic
  policy can be studied with
  [`steadyStates()`](../reference/steadyStates.md) and the other
  methods. Contributed by Mauricio Ricardo Delgado Quintero.
- New vignette “Inventories, queues and decision processes: worked
  examples checked against the literature”. It applies
  [`dtmcFromEvents()`](../reference/dtmcFromEvents.md),
  [`ctmcFromEvents()`](../reference/ctmcFromEvents.md),
  `probabilityatT(method = "uniformization")`,
  [`occupationTime()`](../reference/occupationTime.md),
  [`is.CTMCergodic()`](../reference/is.CTMCergodic.md),
  [`birthDeathCTMC()`](../reference/birthDeathCTMC.md),
  [`embeddedQueueChain()`](../reference/embeddedQueueChain.md),
  [`thinningChain()`](../reference/thinningChain.md),
  [`boundedRandomWalk()`](../reference/boundedRandomWalk.md),
  [`finiteHorizonMDP()`](../reference/finiteHorizonMDP.md),
  [`infiniteHorizonMDP()`](../reference/infiniteHorizonMDP.md) and
  [`inducedChain()`](../reference/inducedChain.md) to examples from
  Hillier and Lieberman, Puterman, Gross et al. and Al-Osh and Alzaid.
  It compares the results with the published numbers. The only
  differences are due to rounding in the sources.
- Absorption in continuous time Markov chains:
  [`meanAbsorptionTime()`](../reference/meanAbsorptionTime.md) and
  [`absorptionProbabilities()`](../reference/absorptionProbabilities.md)
  now have methods for `ctmc` objects, and the new
  [`expectedAbsorptionReward()`](../reference/ctmcAbsorption.md) gives
  the expected reward accumulated until absorption when a reward is
  earned at a given rate in each state. They solve linear systems with
  the generator restricted to the transient states, after checking that
  every transient state reaches an absorbing one.
  [`ExpectedTime()`](../reference/ExpectedTime.md) now accepts states by
  name, a set of target states (the expected time to reach any of them),
  and returns the expected times from every state when `i` is missing;
  its results for a single target given by index do not change.
  Contributed by Mauricio Ricardo Delgado Quintero.
- Added phase-type distributions, the law of the time until absorption
  of a Markov chain. [`phaseType()`](../reference/phaseType.md) builds
  one from a `ctmc` (continuous phase-type law) or a `markovchain`
  (discrete phase-type law) and an initial distribution or starting
  state, or from the initial probabilities and the matrix between
  phases; mass on absorbing states is an atom at 0.
  [`dphasetype()`](../reference/phaseType.md),
  [`pphasetype()`](../reference/phaseType.md),
  [`qphasetype()`](../reference/phaseType.md) and
  [`rphasetype()`](../reference/phaseType.md) give the density or
  probability function, the distribution function, quantiles and random
  draws, [`phaseTypeMoments()`](../reference/phaseType.md) the moments
  (in discrete time through the factorial moments and the Stirling
  numbers of the second kind), and
  [`mean()`](https://rdrr.io/r/base/mean.html) the mean.
  [`fitPhaseType()`](../reference/fitPhaseType.md) estimates a
  continuous phase-type law with a given number of phases, general or
  Coxian, from observations that may be right-censored and weighted, by
  the EM algorithm of Asmussen, Nerman and Olsson (1996) with censoring
  as in Olsson (1996); the E-step computes the matrix exponential and
  the integral it needs as blocks of one exponential of order `2p` (Van
  Loan 1978), in C++ with Armadillo, and
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) makes
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) available to choose the
  number of phases. The tests check the laws against the gamma,
  exponential, hyperexponential, geometric and negative binomial laws,
  against [`meanAbsorptionTime()`](../reference/meanAbsorptionTime.md)
  and [`probabilityatT()`](../reference/probabilityatT.md) for chains,
  numerical integration and simulation, and the fit against the
  closed-form maximum likelihood estimate of the exponential law, with
  and without censoring. Contributed by Mauricio Ricardo Delgado
  Quintero.
- Added [`quasiStationary()`](../reference/quasiStationary.md), the
  quasi-stationary distribution of a discrete or continuous time
  absorbing chain (Darroch and Seneta 1965, 1967): the left Perron
  eigenvector of the block of the transition matrix or generator between
  the transient states, which must form one class. It also returns the
  stationary distribution of the chain conditioned on never being
  absorbed (the Q-process, Darroch and Seneta’s doubly limiting
  conditional distribution), the probability of surviving one step
  (discrete time) or the decay rate (continuous time), the expected time
  to absorption from the quasi-stationary distribution, and where the
  chain is absorbed from it. The tests check it against the conditional
  distributions given survival computed with matrix powers and
  [`probabilityatT()`](../reference/probabilityatT.md), the geometric
  and exponential times to absorption from it (with
  [`phaseType()`](../reference/phaseType.md)), and the logistic SIS
  epidemic. Contributed by Mauricio Ricardo Delgado Quintero.
- Added
  [`deltaMethodProperties()`](../reference/deltaMethodProperties.md),
  delta method standard errors, covariances and Wald confidence
  intervals for smooth functions of a chain estimated by maximum
  likelihood: the stationary distribution, mean absorption times,
  absorption probabilities, Kemeny’s constant, the entropy rate,
  spectral quantities or any function of the chain. It works for
  discrete time chains (sequences or counts, with the multinomial
  covariance of the rows of Anderson and Goodman 1957) and continuous
  time chains (trajectories as in [`ctmcFit()`](../reference/ctmcFit.md)
  or the numbers of jumps and holding times, with the Poisson covariance
  of the rates of Albert 1962); the Jacobian is computed by central
  differences. The tests check it against closed forms for two states
  and for competing absorption, against the bootstrap, and its coverage
  by simulation. Contributed by Mauricio Ricardo Delgado Quintero.
- [`bootstrapProperties()`](../reference/bootstrapProperties.md) gains
  an `absorbing` argument: the rows of the states declared absorbing are
  fixed instead of estimated, so sequences that end when they are
  absorbed can be used (a state never left in the data used to be an
  error, which the error message now explains). `"meanAbsorptionTime"`
  and `"absorptionProbabilities"` are new built-in statistics. The
  statistics are parsed, and the counts computed, by helpers now shared
  with
  [`deltaMethodProperties()`](../reference/deltaMethodProperties.md);
  the results for existing calls do not change. Contributed by Mauricio
  Ricardo Delgado Quintero.
- The vignette of worked examples now also covers
  [`phaseType()`](../reference/phaseType.md),
  [`fitPhaseType()`](../reference/fitPhaseType.md),
  [`quasiStationary()`](../reference/quasiStationary.md),
  [`deltaMethodProperties()`](../reference/deltaMethodProperties.md) and
  `bootstrapProperties(absorbing = )`. The examples are the waiting time
  for two heads (Feller), a parallel system with repair (Trivedi), the
  mean time to failure, availability and delta method intervals of
  Gavrilopoulos, Trevezas and Votsi (2026), and the quasi-stationary
  distribution of the gambler’s ruin.

## markovchain 0.9.0

CRAN release: 2022-07-01

- Fixed CI calculations

## markovchain 0.11.1

- Added explicit structural-zero support to
  [`assessStationarity()`](../reference/statisticalTests.md).
- Statistical inference functions now return R-standard `htest` objects
  and use the standard `print.htest()` output, while retaining the
  legacy `dof` field for compatibility.
- Standardized [`assessOrder()`](../reference/statisticalTests.md) on
  the same `htest` convention, including `parameter = c(df = ...)` and
  the standard test output.
- Expanded the `statistical_analysis` section with numerical test
  results and time-homogeneity examples.
- Added published literature examples for non-rejection of the Markov
  property and for empirical-versus-theoretical transition matrices.
- Corrected structural-zero regression tests and the
  [`assessStationarity()`](../reference/statisticalTests.md)
  documentation example used by package checks.
- Corrected
  [`verifyEmpiricalToTheoretical()`](../reference/statisticalTests.md)
  to use row totals when constructing expected transition counts for its
  row-wise multinomial likelihood-ratio test. This fixes a historical
  use of column totals and changes the Kullback et al. benchmark from
  6.551795 to 6.518384, without changing its inferential conclusion.
- Added explicit `absorbingStates` support to
  [`markovchainFit()`](../reference/markovchainFit.md) for MLE fits of
  sequence data with known terminal states.

## markovchain 0.11.0

- Fix for numerical issues
- Removed deprecated .Dim methods
- Add check monotonicity
- Fixed a division-by-zero vulnerability in the C++ backend of
  [`generatorToTransitionMatrix()`](../reference/generatorToTransitionMatrix.md).
  The function now safely handles absorbing states (where the diagonal
  element is exactly 0) without returning `NaN`s or crashing.
- Optimized memory allocation in the internal C++ function `clean_nas()`
  (used by [`createSequenceMatrix()`](../reference/markovchainFit.md)
  and other fitting functions). By pre-calculating the exact number of
  valid elements before array instantiation, the package now avoids
  continuous memory reallocations, resulting in faster parsing of large
  sequences containing `NA` values.

## markovchain 0.10.3

CRAN release: 2026-02-02

Handled *R_CHECK_PACKAGES_USED_IN_DEMO*

## markovchain 0.10.2

## markovchain 0.10.1
