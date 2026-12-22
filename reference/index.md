# Package index

## Create and inspect Markov chains

- [`markovchain`](markovchain-package.md)
  [`markovchain-package`](markovchain-package.md) : Easy Handling
  Discrete Time Markov Chains
- [`markovchain-class`](markovchain-class.md)
  [`*,markovchain,markovchain-method`](markovchain-class.md)
  [`*,markovchain,matrix-method`](markovchain-class.md)
  [`*,markovchain,numeric-method`](markovchain-class.md)
  [`*,matrix,markovchain-method`](markovchain-class.md)
  [`*,numeric,markovchain-method`](markovchain-class.md)
  [`==,markovchain,markovchain-method`](markovchain-class.md)
  [`!=,markovchain,markovchain-method`](markovchain-class.md)
  [`absorbingStates,markovchain-method`](markovchain-class.md)
  [`transientStates,markovchain-method`](markovchain-class.md)
  [`recurrentStates,markovchain-method`](markovchain-class.md)
  [`transientClasses,markovchain-method`](markovchain-class.md)
  [`recurrentClasses,markovchain-method`](markovchain-class.md)
  [`communicatingClasses,markovchain-method`](markovchain-class.md)
  [`steadyStates,markovchain-method`](markovchain-class.md)
  [`meanNumVisits,markovchain-method`](markovchain-class.md)
  [`is.regular,markovchain-method`](markovchain-class.md)
  [`is.irreducible,markovchain-method`](markovchain-class.md)
  [`is.accessible,markovchain,character,character-method`](markovchain-class.md)
  [`is.accessible,markovchain,missing,missing-method`](markovchain-class.md)
  [`absorptionProbabilities,markovchain-method`](markovchain-class.md)
  [`meanFirstPassageTime,markovchain,character-method`](markovchain-class.md)
  [`meanFirstPassageTime,markovchain,missing-method`](markovchain-class.md)
  [`meanAbsorptionTime,markovchain-method`](markovchain-class.md)
  [`meanRecurrenceTime,markovchain-method`](markovchain-class.md)
  [`conditionalDistribution,markovchain-method`](markovchain-class.md)
  [`hittingProbabilities,markovchain-method`](markovchain-class.md)
  [`canonicForm,markovchain-method`](markovchain-class.md)
  [`coerce,data.frame,markovchain-method`](markovchain-class.md)
  [`coerce,markovchain,data.frame-method`](markovchain-class.md)
  [`coerce,table,markovchain-method`](markovchain-class.md)
  [`coerce,markovchain,igraph-method`](markovchain-class.md)
  [`coerce,markovchain,matrix-method`](markovchain-class.md)
  [`coerce,markovchain,sparseMatrix-method`](markovchain-class.md)
  [`coerce,sparseMatrix,markovchain-method`](markovchain-class.md)
  [`coerce,matrix,markovchain-method`](markovchain-class.md)
  [`coerce,Matrix,markovchain-method`](markovchain-class.md)
  [`coerce,msm,markovchain-method`](markovchain-class.md)
  [`coerce,msm.est,markovchain-method`](markovchain-class.md)
  [`coerce,etm,markovchain-method`](markovchain-class.md)
  [`dim,markovchain-method`](markovchain-class.md)
  [`initialize,markovchain-method`](markovchain-class.md)
  [`names<-,markovchain-method`](markovchain-class.md)
  [`plot,markovchain,missing-method`](markovchain-class.md)
  [`predict,markovchain-method`](markovchain-class.md)
  [`print,markovchain-method`](markovchain-class.md)
  [`show,markovchain-method`](markovchain-class.md)
  [`summary,markovchain-method`](markovchain-class.md)
  [`sort,markovchain-method`](markovchain-class.md)
  [`t,markovchain-method`](markovchain-class.md)
  [`[,markovchain,ANY,ANY,ANY-method`](markovchain-class.md)
  [`^,markovchain,numeric-method`](markovchain-class.md) : Markov Chain
  class
- [`markovchainList-class`](markovchainList-class.md)
  [`[[,markovchainList-method`](markovchainList-class.md)
  [`dim,markovchainList-method`](markovchainList-class.md)
  [`predict,markovchainList-method`](markovchainList-class.md)
  [`print,markovchainList-method`](markovchainList-class.md)
  [`show,markovchainList-method`](markovchainList-class.md) :
  Non-homogeneous discrete time Markov chain class
- [`states()`](states.md) : States of a Markov chain
- [`transitionProbability()`](transitionProbability.md) : Transition
  probability between two states
- [`name()`](getName.md) : Name of a Markov chain
- [`` `name<-`() ``](setName.md) : Set the name of a Markov chain
- [`names(`*`<markovchain>`*`)`](names.md) : Returns the states for a
  Markov chain object
- [`identityChain()`](identityChain.md) : Identity Markov chain
- [`randomMarkovChain()`](randomMarkovChain.md) : Random Markov chain
- [`dirichletChain()`](dirichletChain.md) : Markov chain from a
  Dirichlet process
- [`ones()`](ones.md) : Returns an Identity matrix
- [`zeros()`](zeros.md) : Matrix to create zeros

## Build models for common processes

- [`birthDeath()`](birthDeath.md) : Build a birth-death Markov chain
- [`boundedRandomWalk()`](boundedRandomWalk.md) : Build a bounded random
  walk (discrete time queue, inventory or dam)
- [`gamblersRuin()`](gamblersRuin.md) : Build a gambler's ruin Markov
  chain
- [`urnModel()`](urnModel.md) : Build an Ehrenfest urn model Markov
  chain
- [`populationGeneticsModel()`](populationGeneticsModel.md) : Build a
  population-genetics Markov chain (Moran or Wright-Fisher)
- [`embeddedQueueChain()`](embeddedQueueChain.md) : Build the embedded
  Markov chain of an M/G/1/K or GI/M/1/K queue
- [`thinningChain()`](thinningChain.md) : Build a binomial thinning
  chain (INAR(1), discrete time infinite server queue)

## Discretize continuous state spaces

- [`fitFunction()`](fitFunction.md) : Markov chain approximating a
  continuous transition kernel by quadrature
- [`tauchen()`](tauchen.md) : Discretize an AR(1) process into a Markov
  chain (Tauchen's method)
- [`tauchenHussey()`](tauchenHussey.md) : Discretize an AR(1) process
  into a Markov chain (Tauchen-Hussey method)
- [`rouwenhorst()`](rouwenhorst.md) : Discretize an AR(1) process into a
  Markov chain (Rouwenhorst's method)

## Fit chains and predict transitions

- [`dtmcFromEvents()`](dtmcFromEvents.md) : Build a discrete time Markov
  chain from events
- [`.markovchainFitRcpp()`](markovchainFit.md)
  [`createSequenceMatrix()`](markovchainFit.md)
  [`markovchainFit()`](markovchainFit.md) : Fit a discrete time Markov
  chain
- [`markovchainListFit()`](markovchainListFit.md) : Fit a
  non-homogeneous Markov chain
- [`conditionalDistribution()`](conditionalDistribution.md) :
  Conditional distribution of the next state
- [`priorDistribution()`](priorDistribution.md) : Prior density of a
  transition matrix
- [`inferHyperparam()`](inferHyperparam.md) : Hyperparameters for
  Bayesian estimation of a Markov chain
- [`predictiveDistribution()`](predictiveDistribution.md) : Bayesian
  predictive probability of new data

## Test assumptions and quantify uncertainty

- [`assessIndependence()`](assessIndependence.md) : Test independence of
  consecutive states of an empirical sequence
- [`verifyMarkovProperty()`](statisticalTests.md)
  [`assessOrder()`](statisticalTests.md)
  [`verifyEmpiricalToTheoretical()`](statisticalTests.md)
  [`verifyHomogeneity()`](statisticalTests.md)
  [`assessStationarity()`](statisticalTests.md) : Statistical tests for
  Markov chains
- [`compareChains()`](compareChains.md) : Compare two Markov chains
- [`multinomialConfidenceIntervals()`](multinomialConfidenceIntervals.md)
  : Simultaneous confidence intervals for transition probabilities
- [`bootstrapProperties()`](bootstrapProperties.md) : Bootstrap
  confidence intervals for properties of an estimated chain
- [`deltaMethodProperties()`](deltaMethodProperties.md) : Delta method
  confidence intervals for properties of an estimated chain
- [`markovSensitivity()`](markovSensitivity.md)
  [`markovElasticity()`](markovSensitivity.md)
  [`markovConditionNumber()`](markovSensitivity.md) : Analytical
  parameter sensitivity of Markov chains
- [`sensitivity()`](sensitivity.md) : Sensitivity of the stationary
  distribution to a state's transition row

## Simulate and visualize sequences

- [`rmarkovchain()`](rmarkovchain.md) : Simulate from a homogeneous or
  non-homogeneous Markov chain
- [`markovchainSequence()`](markovchainSequence.md) : Simulate a
  trajectory of a Markov chain
- [`plotSequence()`](plotSequence.md) : Plot state sequences of a Markov
  chain
- [`autoplot.markovchain()`](autoplot.markovchain.md) : Plot a Markov
  chain with ggplot2
- [`timeCorrelations()`](timeCorrelations.md)
  [`timeRelaxations()`](timeCorrelations.md) : Time correlations and
  time relaxations of observed sequences

## Classify states and check chain properties

- [`period()`](structuralAnalysis.md)
  [`communicatingClasses()`](structuralAnalysis.md)
  [`recurrentClasses()`](structuralAnalysis.md)
  [`transientClasses()`](structuralAnalysis.md)
  [`transientStates()`](structuralAnalysis.md)
  [`recurrentStates()`](structuralAnalysis.md)
  [`absorbingStates()`](structuralAnalysis.md)
  [`canonicForm()`](structuralAnalysis.md) : Structural analysis of a
  Markov chain
- [`is.accessible()`](is.accessible.md) : Check whether a state can be
  reached from another
- [`is.irreducible()`](is.irreducible.md) : Check whether a Markov chain
  is irreducible
- [`is.regular()`](is.regular.md) : Check if a DTMC is regular
- [`is.reversible()`](is.reversible.md) : Check whether a Markov chain
  is reversible
- [`is.stochasticallyMonotone()`](is.stochasticallyMonotone.md) : Check
  whether a Markov chain is stochastically monotone

## Find stationary distributions and measure convergence

- [`redistribute()`](redistribute.md) : Evolution of a distribution over
  time
- [`steadyStates()`](steadyStates.md) : Stationary distributions of a
  Markov chain
- [`quasiStationary()`](quasiStationary.md) : Quasi-stationary
  distribution of an absorbing Markov chain
- [`mixingTime()`](mixingTime.md) : Mixing time of a Markov chain
- [`relaxationTime()`](relaxationTime.md) : Relaxation time of a Markov
  chain
- [`spectralGap()`](spectralGap.md) : Spectral gap of a Markov chain
- [`slem()`](slem.md) : Second largest eigenvalue modulus (SLEM) of a
  Markov chain
- [`impliedTimescales()`](impliedTimescales.md) : Implied timescales of
  a Markov chain
- [`kemenyConstant()`](kemenyConstant.md) : Kemeny's constant of a
  Markov chain
- [`markovchainCache`](markovchainCache.md) : Session cache of
  eigenvalues

## Compute passage times and absorption probabilities

- [`firstPassage()`](firstPassage.md) : First passage time distribution
- [`firstPassageMultiple()`](firstPassageMultiple.md) : First passage
  time distribution of a set of states
- [`meanFirstPassageTime()`](meanFirstPassageTime.md) : Mean first
  passage times of an irreducible Markov chain
- [`meanRecurrenceTime()`](meanRecurrenceTime.md) : Mean recurrence time
- [`hittingProbabilities()`](hittingProbabilities.md) : Hitting
  probabilities of a Markov chain
- [`committorAB()`](committorAB.md) : Committor probabilities
- [`absorptionProbabilities()`](absorptionProbabilities.md) : Absorption
  probabilities
- [`meanAbsorptionTime()`](meanAbsorptionTime.md) : Mean absorption time
- [`phaseType()`](phaseType.md) [`dphasetype()`](phaseType.md)
  [`pphasetype()`](phaseType.md) [`qphasetype()`](phaseType.md)
  [`rphasetype()`](phaseType.md) [`phaseTypeMoments()`](phaseType.md)
  [`mean(`*`<phaseType>`*`)`](phaseType.md) : Phase-type distributions
- [`fitPhaseType()`](fitPhaseType.md)
  [`print(`*`<phaseTypeFit>`*`)`](fitPhaseType.md)
  [`logLik(`*`<phaseTypeFit>`*`)`](fitPhaseType.md) : Fit a continuous
  phase-type distribution by the EM algorithm
- [`fundamentalMatrix()`](fundamentalMatrix.md) : Fundamental matrix of
  an absorbing Markov chain

## Count visits and calculate rewards

- [`meanNumVisits()`](meanNumVisits.md) : Mean number of visits to each
  state
- [`noofVisitsDist()`](noofVisitsDist.md) : Expected fraction of the
  first N steps spent in each state
- [`expectedRewards()`](expectedRewards.md) : Expected cumulative reward
  of a Markov chain
- [`absorptionRewardMoments()`](absorptionRewardMoments.md)
  [`discountedRewardMoments()`](absorptionRewardMoments.md)
  [`absorptionRewardCovariance()`](absorptionRewardMoments.md)
  [`absorptionRewardVariance()`](absorptionRewardMoments.md) : State
  reward moments until absorption
- [`expectedRewardsBeforeHittingA()`](expectedRewardsBeforeHittingA.md)
  : Expected reward collected before hitting a set of states

## Measure entropy and divergence

- [`entropyRate()`](entropyRate.md) : Entropy rate of a Markov chain
- [`normalizedEntropyRate()`](normalizedEntropyRate.md) : Normalized
  entropy rate of a Markov chain
- [`topologicalEntropy()`](topologicalEntropy.md) : Topological entropy
  of a Markov chain
- [`divergenceRate()`](divergenceRate.md) : Kullback-Leibler divergence
  rate between two Markov chains

## Transform chains and aggregate states

- [`subchain()`](subchain.md) : Restrict a Markov chain to a subset of
  states
- [`mergeWith()`](mergeWith.md) : Merge two Markov chains by convex
  combination of their transition matrices
- [`lazyChain()`](lazyChain.md) : Build a lazy version of a Markov chain
- [`toNthOrder()`](toNthOrder.md) : Return the n-step transition chain
- [`closestReversible()`](closestReversible.md) : Closest reversible
  approximation of a Markov chain
- [`toBoundedChain()`](toBoundedChain.md) : Apply a boundary condition
  to a Markov chain's first and last state
- [`is.lumpable()`](is.lumpable.md) : Check exact lumpability of a
  Markov chain
- [`lump()`](lump.md) : Aggregate a Markov chain over a partition
- [`autoLump()`](autoLump.md) : Aggregate a Markov chain by spectral
  clustering
- [`aggregateStates()`](aggregateStates.md) : Aggregate a Markov chain's
  state space by Kullback-Leibler minimization

## Build and fit continuous-time chains

- [`ctmc-class`](ctmc-class.md) [`dim,ctmc-method`](ctmc-class.md)
  [`initialize,ctmc_method`](ctmc-class.md)
  [`states,ctmc-method`](ctmc-class.md)
  [`steadyStates,ctmc-method`](ctmc-class.md)
  [`plot,ctmc,missing-method`](ctmc-class.md)
  [`show,ctmc-method`](ctmc-class.md)
  [`summary,ctmc-method`](ctmc-class.md) : Continuous time Markov chain
  class
- [`birthDeathCTMC()`](birthDeathCTMC.md) : Build a continuous time
  birth-death Markov chain
- [`ctmcFromEvents()`](ctmcFromEvents.md) : Build a continuous time
  Markov chain from events
- [`ctmcFit()`](ctmcFit.md) : Fit a continuous time Markov chain
- [`communicatingClasses(`*`<ctmc>`*`)`](ctmcAnalysis.md)
  [`recurrentClasses(`*`<ctmc>`*`)`](ctmcAnalysis.md)
  [`transientClasses(`*`<ctmc>`*`)`](ctmcAnalysis.md)
  [`transientStates(`*`<ctmc>`*`)`](ctmcAnalysis.md)
  [`absorbingStates(`*`<ctmc>`*`)`](ctmcAnalysis.md)
  [`is.irreducible(`*`<ctmc>`*`)`](ctmcAnalysis.md)
  [`is.accessible(`*`<ctmc>`*`,`*`<character>`*`,`*`<character>`*`)`](ctmcAnalysis.md)
  [`is.accessible(`*`<ctmc>`*`,`*`<missing>`*`,`*`<missing>`*`)`](ctmcAnalysis.md)
  [`hittingProbabilities(`*`<ctmc>`*`)`](ctmcAnalysis.md)
  [`meanFirstPassageTime(`*`<ctmc>`*`,`*`<missing>`*`)`](ctmcAnalysis.md)
  [`meanFirstPassageTime(`*`<ctmc>`*`,`*`<character>`*`)`](ctmcAnalysis.md)
  [`meanRecurrenceTime(`*`<ctmc>`*`)`](ctmcAnalysis.md)
  [`kemenyConstant(`*`<ctmc>`*`)`](ctmcAnalysis.md)
  [`spectralGap(`*`<ctmc>`*`)`](ctmcAnalysis.md)
  [`relaxationTime(`*`<ctmc>`*`)`](ctmcAnalysis.md) : Structure, first
  passage times and spectrum of continuous time chains
- [`ctmcFitPanel()`](ctmcFitPanel.md) : Fit a continuous time Markov
  chain to panel data
- [`ctmcPanelProperties()`](ctmcPanelProperties.md) : Confidence
  intervals for properties of a continuous time chain fitted to panel
  data
- [`freq2Generator()`](freq2Generator.md) : Generator matrix estimated
  from a matrix of transition frequencies
- [`transition2Generator()`](transition2Generator.md) : Generator matrix
  from a transition matrix
- [`generatorToTransitionMatrix()`](generatorToTransitionMatrix.md) :
  Transition matrix of the embedded jump chain

## Simulate and analyze continuous-time chains

- [`rctmc()`](rctmc.md) : Simulate a continuous time Markov chain
- [`probabilityatT()`](probabilityatT.md) : Transition probabilities of
  a continuous time Markov chain at time t
- [`is.CTMCirreducible()`](is.CTMCirreducible.md) : Check whether a
  continuous time Markov chain is irreducible
- [`is.CTMCergodic()`](is.CTMCergodic.md) : Check whether a continuous
  time Markov chain is ergodic
- [`is.TimeReversible()`](is.TimeReversible.md) : Check whether a
  continuous time Markov chain is time reversible
- [`ExpectedTime()`](ExpectedTime.md) : Expected hitting time of a state
  in a continuous time Markov chain
- [`occupationTime()`](occupationTime.md) : Expected occupation times of
  a continuous time Markov chain
- [`meanAbsorptionTime(`*`<ctmc>`*`)`](ctmcAbsorption.md)
  [`absorptionProbabilities(`*`<ctmc>`*`)`](ctmcAbsorption.md)
  [`expectedAbsorptionReward()`](ctmcAbsorption.md) : Absorption times,
  probabilities and rewards of a continuous time Markov chain
- [`ictmc-class`](ictmc-class.md) [`ictmc`](ictmc-class.md) : An S4
  class for representing Imprecise Continuous Time Markovchains
- [`impreciseProbabilityatT()`](impreciseProbabilityatT.md) : Lower
  transition probability of an imprecise continuous time Markov chain

## Fit and predict higher-order chains

- [`selectOrder()`](selectOrder.md) : Select the order of a Markov chain
  by information criteria
- [`HigherOrderMarkovChain-class`](HigherOrderMarkovChain-class.md) :
  Higher order Markov Chains class
- [`fitHigherOrder()`](fitHigherOrder.md)
  [`seq2freqProb()`](fitHigherOrder.md)
  [`seq2matHigh()`](fitHigherOrder.md) : Fit a higher order Markov chain
- [`fitMTD()`](fitMTD.md) : Fit a mixture transition distribution (MTD)
  model
- [`higherOrderLogLik()`](higherOrderLogLik.md) : Log-likelihood,
  deviance and information criteria of a higher order Markov chain
- [`higherOrderPredict()`](higherOrderPredict.md)
  [`higherOrderSimulate()`](higherOrderPredict.md) : Next-state
  probabilities and simulation for higher order Markov chains
- [`hommc-class`](hommc-class.md) [`hommc`](hommc-class.md) : Higher
  order multivariate Markov chain class
- [`fitHighOrderMultivarMC()`](fitHighOrderMultivarMC.md) : Fit a higher
  order multivariate Markov chain
- [`show(`*`<hommc>`*`)`](hommc-show.md) : Function to display the
  details of hommc object
- [`predictHommc()`](predictHommc.md) : Simulate from a higher order
  multivariate Markov chain

## Solve Markov decision processes

- [`finiteHorizonMDP()`](finiteHorizonMDP.md) : Finite horizon Markov
  decision processes by backward induction
- [`infiniteHorizonMDP()`](infiniteHorizonMDP.md) : Infinite horizon
  Markov decision processes
- [`inducedChain()`](inducedChain.md) : Markov chain induced by a policy
  of a Markov decision process

## Export chains

- [`toDictionary()`](toDictionary.md)
  [`fromDictionary()`](toDictionary.md) : Represent a Markov chain as a
  plain R list
- [`toDot()`](toDot.md) [`toMermaid()`](toDot.md) : Export the
  transition graph as Graphviz DOT or Mermaid text
- [`toFile()`](toFile.md) [`fromFile()`](toFile.md) : Write or read a
  Markov chain to or from a file

## Example datasets

- [`blanden`](blanden.md) : Mobility between income quartiles
- [`craigsendi`](craigsendi.md) : CD4 cells counts on HIV Infects
  between zero and six month
- [`holson`](holson.md) : Holson data set
- [`kullback`](kullback.md) : Example from Kullback and Kupperman Tests
  for Contingency Tables
- [`preproglucacon`](preproglucacon.md) : Preprogluccacon DNA protein
  bases sequences
- [`rain`](rain.md) : Alofi island daily rainfall
- [`sales`](sales.md) : Sales Demand Sequences
- [`tm_abs`](tm_abs.md) : Single Year Corporate Credit Rating
  Transititions
