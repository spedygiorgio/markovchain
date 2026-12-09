# Changelog

## markovchain (development version)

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
- Added [`finiteHorizonMDP()`](../reference/finiteHorizonMDP.md), which
  solves finite horizon Markov decision processes (stochastic dynamic
  programming) by backward induction, returning the optimal value of
  every state at every epoch and an optimal policy. The process may be
  non-homogeneous: the transition matrices (one per action, plain,
  sparse or `markovchain` objects) and the rewards can be given once, as
  a list with one element per epoch, or as a function of the epoch. It
  maximizes expected total rewards or, with `criterion = "min"`,
  minimizes expected total costs. Actions not allowed in a state are
  marked by `NA`, or by `-Inf` (`Inf` when minimizing); a discount
  factor and a terminal (salvage) value are optional. The tests check it
  against the enumeration of all deterministic Markov policies of random
  non-homogeneous problems, against a problem solved by hand, and
  against the values and policies of two independent implementations
  from a probabilistic models course (an inventory problem and a
  180-state, 12-epoch cost minimization with monthly transition
  matrices). Contributed by Mauricio Ricardo Delgado Quintero.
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
