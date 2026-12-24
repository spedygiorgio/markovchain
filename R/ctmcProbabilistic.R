#' Simulate a continuous time Markov chain
#'
#' @description Simulates the jumps of a continuous time Markov chain: in each
#'   state \eqn{i} the chain waits an exponential time with rate
#'   \eqn{-Q_{ii}}, then jumps to \eqn{j \ne i} with probability
#'   \eqn{-Q_{ij} / Q_{ii}} (the embedded jump chain, see
#'   [generatorToTransitionMatrix()]).
#'
#' @param n Number of jumps to simulate: a positive integer, or `Inf` to
#'   simulate up to time `T`.
#' @param ctmc A [`ctmc`][ctmc-class] object.
#' @param initDist Distribution of the initial state, a probability vector in
#'   the order of `states(ctmc)`. The default, an empty vector, draws the initial
#'   state uniformly at random.
#' @param T Time horizon: the jumps after time `T` are not returned. The
#'   default `0` means no horizon, which requires a finite `n`.
#' @param include.T0 Logical: include the initial state, at time 0, in the
#'   output?
#' @param out.type `"list"` (default) or `"df"`, the form of the output.
#'
#' @details The simulation stops after `n` jumps, at the first jump after
#'   `T` (when `T > 0`), or when an absorbing state (zero exit rate) is
#'   reached, whichever comes first. The generator is used in the orientation
#'   given by the `byrow` slot of `ctmc`.
#'
#' @return With `out.type = "list"`, an unnamed list of two vectors of equal
#'   length: the states visited (character) and the times at which they were
#'   entered (numeric). With `out.type = "df"`, a data frame with the same
#'   content in the columns `states` and `time`.
#'
#' @references Anderson, D. F. (2013). Introduction to Stochastic Processes
#'   with Applications in the Biosciences. University of Wisconsin at Madison.
#'
#' @author Sai Bhargav Yalamanchi
#' @family continuous time Markov chains
#' @examples
#' energyStates <- c("sigma", "sigma_star")
#' gen <- matrix(c(-3, 3, 1, -1), nrow = 2, byrow = TRUE,
#'               dimnames = list(energyStates, energyStates))
#' molecularCTMC <- new("ctmc", states = energyStates, byrow = TRUE,
#'                      generator = gen, name = "Molecular Transition Model")
#'
#' # all the jumps up to time 1
#' rctmc(n = Inf, ctmc = molecularCTMC, T = 1)
#' # five jumps from an initial state drawn from c(0.8, 0.2)
#' rctmc(n = 5, ctmc = molecularCTMC, initDist = c(0.8, 0.2),
#'       include.T0 = FALSE, out.type = "df")
#' @export
# rctmc(): simulates a continuous time chain. Algorithm: in the current state i the chain waits an
# exponential time with rate -Q[i,i] (the total rate of leaving i), then jumps to a state j drawn
# with probabilities given by the embedded jump chain. It stops after n jumps or at time T.
rctmc <- function(n, ctmc, initDist = numeric(), T = 0, include.T0 = TRUE, 
                  out.type = "list") {
  # Step 1: validate the arguments.
  if (!is(ctmc, "ctmc")) stop("ctmc must be a ctmc object")
  if (length(n) != 1L || is.na(n) || n <= 0 ||
      (!is.finite(n) && !is.infinite(n)) ||
      (is.finite(n) && (n != floor(n) || n > .Machine$integer.max))) {
    stop("n must be a positive integer or Inf")
  }
  if (length(T) != 1L || is.na(T) || !is.finite(T) || T < 0) {
    stop("T must be a finite non-negative number")
  }
  if (is.infinite(n) && T <= 0) {
    stop("a finite positive T is required when n is infinite")
  }
  if (!out.type %in% c("list", "df")) {
    stop("out.type must be 'list' or 'df'")
  }
  # Step 2: choose the initial state (random, or according to the distribution initDist).
  if (identical(initDist, numeric()))
    state <- sample(ctmc@states, 1) # sample state randomly
  else if (!is.numeric(initDist) || length(initDist) != dim(ctmc) ||
           anyNA(initDist) || any(!is.finite(initDist)) || any(initDist < 0) ||
           abs(sum(initDist) - 1) > 1e-8)
    stop("Error! Provide a valid initial state probability distribution")
  else 
    state <- sample(ctmc@states, 1, prob = initDist) # if valid probability distribution,
  # sample accordingly
  
  # Step 3: probabilities of the jump chain: P[i,j] = Q[i,j] / (-Q[i,i]), for j != i.
  # The generator is taken by rows: a generator stored by columns (byrow = FALSE)
  # is transposed first (before version 1.2.1 it was read by rows, which
  # simulated the wrong chain).
  generator <- if (ctmc@byrow) ctmc@generator else t(ctmc@generator)
  trans <- generatorToTransitionMatrix(generator)
  
  
  # Step 4: simulation loop, in C++ (.rctmcRcpp in src/rctmc.cpp). In the
  # current state i the chain waits an exponential time with rate -Q[i, i], then
  # jumps with the probabilities of the embedded chain; a state with zero exit
  # rate is absorbing. The loop used to be written here in R and grew its
  # vectors with c(), which made it quadratic in the number of jumps; the C++
  # version draws the same random numbers in the same order, so a given seed
  # gives the same path (the R loop is kept in the tests as a reference).
  path <- .rctmcRcpp(unname(generator), unname(trans), match(state, ctmc@states) - 1L,
                     as.double(n), as.double(T), include.T0)
  states <- if (length(path$states)) ctmc@states[path$states]   # NULL when empty, as before
  time <- if (length(path$time)) path$time
  
  # Step 5: return the visited states and the jump times, as a list or a data frame.
  out <- list(states, time)
  if (out.type == "list")
    return(out)
  else if(out.type == "df"){
    # the states stay character and the times numeric, as documented (the
    # data frame used to be built from a character matrix, so that the times
    # were returned as text)
    df <- data.frame(states = if (is.null(states)) character(0) else states,
                     time = if (is.null(time)) numeric(0) else time,
                     stringsAsFactors = FALSE)
    return(df)
  }
  else
    stop("Not a valid output type")
}


#' Generator matrix from a transition matrix
#'
#' @description Computes the generator \eqn{Q} of a continuous time Markov
#'   chain whose transition matrix over a period of length `t` is `P`, as the
#'   matrix logarithm \eqn{Q = \log(P) / t}, so that
#'   \eqn{\exp(t Q) = P}.
#'
#' @param P A transition matrix (rows summing to one) over a period of length
#'   `t`.
#' @param t Length of the period, a positive number.
#' @param method Method used: only `"logarithm"`, the principal matrix
#'   logarithm computed by [expm::logm()], is available.
#'
#' @details Not every transition matrix is the transition matrix of a
#'   continuous time chain (the embedding problem): the matrix returned is a
#'   valid generator only if its off-diagonal entries are non-negative, which
#'   is not checked. [freq2Generator()] gives regularized estimates that are
#'   always valid generators.
#'
#' @return A square matrix with the dimensions of `P`, the generator
#'   \eqn{\log(P) / t}.
#'
#' @family continuous time Markov chains
#' @examples
#' P <- matrix(c(0.4, 0.6, 0.1, 0.9), nrow = 2, byrow = TRUE)
#' Q <- transition2Generator(P)
#' Q
#' expm::expm(Q) # gives back P
#' @export
# Generator from a transition matrix over a period t: Q = log(P) / t (matrix logarithm).
# It only gives a valid generator if the matrix logarithm has non-negative off-diagonal entries.
transition2Generator<-function(P, t = 1,method = "logarithm") {
  if (method == "logarithm") {
    Q = logm(P)/t
  } #else 
  return(Q)
}


#' Generator matrix estimated from a matrix of transition frequencies
#'
#' @description Estimates the generator of a continuous time Markov chain from
#'   the empirical transition matrix observed over a period of length `t`,
#'   with the regularization algorithms of Kreinin and Sidelnikova (2001),
#'   which return a valid generator (non-negative off-diagonal rates, rows
#'   summing to zero) even when the matrix logarithm of `P` is not one.
#'
#' @param P Matrix of relative transition frequencies over the period: a
#'   square matrix whose rows sum to one.
#' @param t Length of the observation period, a positive number (default 1).
#' @param method Regularization algorithm: `"QO"` (quasi-optimization, the
#'   default), `"WA"` (weighted adjustment) or `"DA"` (diagonal adjustment).
#' @param logmethod Method of the matrix logarithm, passed to [expm::logm()]
#'   (default `"Eigen"`).
#'
#' @details Let \eqn{L = \log(P) / t}{L = log(P) / t}, computed by
#'   [expm::logm()]. Each row of \eqn{L} is regularized separately:
#'   \describe{
#'     \item{`"QO"`}{the row is replaced by the closest valid generator row in
#'       Euclidean norm, that is the projection of the row onto the set of
#'       vectors with non-negative off-diagonal entries summing to zero
#'       (Kreinin and Sidelnikova 2001), computed exactly by sorting the
#'       off-diagonal entries.}
#'     \item{`"WA"`}{the negative off-diagonal entries are set to zero and
#'       their total is taken from the positive off-diagonal entries in
#'       proportion to their size (the definition of the \pkg{ctmcd}
#'       package).}
#'     \item{`"DA"`}{the negative off-diagonal entries are set to zero and the
#'       diagonal entry is set so that the row sums to zero.}
#'   }
#'   When \eqn{L} is already a valid generator (the embedding problem has a
#'   solution, see [transition2Generator()]), the three methods return
#'   \eqn{L} itself, the generator with \eqn{e^{Lt} = P}{expm(L t) = P}.
#'   Otherwise the exponential of the estimate is close to `P`, not equal to
#'   it.
#'
#'   The principal logarithm is not real when `P` has a negative eigenvalue,
#'   which is common in small samples, and it is not reliable when `P` is
#'   singular to working precision. The estimate is then returned with a
#'   warning that gives the reason and the largest absolute difference between
#'   \eqn{e^{Qt}}{expm(Q t)}, with \eqn{Q} the returned generator, and `P`: the
#'   estimate can reproduce `P` well or be far from it. A logarithm that is not
#'   finite is an error.
#'
#'   The computation used to be delegated to the \pkg{ctmcd} package. Up to
#'   version 1.4.4 its quasi-optimization always set the smallest
#'   off-diagonal rate of each row to zero, even when it was positive, so
#'   that the estimate of `"QO"` could differ from \eqn{L} when \eqn{L} was
#'   already a generator (for a rating matrix, every default rate could be
#'   set to zero), and its weighted adjustment left the last row
#'   unregularized. The implementation is now internal: the estimates of
#'   `"QO"` follow the definition above and can differ from those of
#'   earlier versions of \pkg{markovchain}, while those of `"DA"`, and of
#'   `"WA"` when the last row of \eqn{L} has no negative off-diagonal entry
#'   (for instance when the last state is absorbing), do not change, and
#'   \pkg{ctmcd} is no longer needed.
#'
#' @return The estimated generator, a matrix with the dimensions and dimnames
#'   of `P`.
#'
#' @references Kreinin, A. and Sidelnikova, M. (2001). Regularization
#'   algorithms for transition matrices. Algo Research Quarterly 4(1), 23-40.
#'
#'   Pfeuffer, M. (2017). ctmcd: an R package for estimating the parameters
#'   of a continuous-time Markov chain from discrete-time data. The R
#'   Journal 9(2), 127-141.
#'
#' @family continuous time Markov chains
#' @examples
#' counts <- matrix(c(150, 2, 1, 1,
#'                    1, 200, 2, 1,
#'                    2, 1, 175, 1,
#'                    1, 1, 1, 150), nrow = 4, byrow = TRUE)
#' # relative frequencies, with the last state made absorbing
#' rel <- rbind((counts / rowSums(counts))[1:3, ], c(0, 0, 0, 1))
#' freq2Generator(rel, 1)
#'
#' # rating transitions (quasi-optimization estimate)
#' data(tm_abs)
#' tmRel <- rbind((tm_abs / rowSums(tm_abs))[1:7, ], c(rep(0, 7), 1))
#' freq2Generator(tmRel, 1)
#' freq2Generator(tmRel, 1, method = "DA")
#' @export
#' 
# Estimates a generator from the frequencies P of a discrete time process over a period t,
# regularizing the rows of log(P) / t (Kreinin and Sidelnikova 2001).
freq2Generator <- function(P,t = 1,method = "QO",logmethod = "Eigen"){
  method <- match.arg(method, c("QO", "WA", "DA"))
  P <- as.matrix(P)
  if (!is.numeric(P) || nrow(P) != ncol(P) || nrow(P) < 2 || anyNA(P))
    stop("'P' must be a square numeric matrix with at least two rows and no missing values")
  if (!is.numeric(t) || length(t) != 1L || !is.finite(t) || t <= 0)
    stop("'t' must be a positive number")
  L <- logm(P, method = logmethod) / t
  if (!is.numeric(L) || any(!is.finite(L)))
    stop("the matrix logarithm of 'P' could not be computed as a real matrix")
  regularize <- switch(method,
                       QO = .generatorRowQO,
                       WA = .generatorRowWA,
                       DA = .generatorRowDA)
  out <- L
  for (i in seq_len(nrow(L))) out[i, ] <- regularize(L[i, ], i)
  dimnames(out) <- dimnames(P)
  # The principal logarithm is real only if no eigenvalue is zero or a negative
  # real number; logm() does not report it. The estimate can still be useful,
  # so the warning says how well it reproduces P.
  ev <- eigen(P, only.values = TRUE)$values
  small <- 100 * .Machine$double.eps  # exp(t Q) can have very small eigenvalues
  reason <- if (any(Im(ev) == 0 & Re(ev) <= -small)) {
    "'P' has a negative eigenvalue, so its principal logarithm is not real"
  } else if (any(Mod(ev) < small)) {
    "'P' is singular to working precision, so its logarithm is not reliable"
  }
  if (!is.null(reason)) {
    gap <- max(abs(expm(t * out) - P))
    warning(reason, ". The largest absolute difference between exp(t Q) and 'P', ",
            "with Q the returned generator, is ", signif(gap, 2), call. = FALSE)
  }
  out
}

# Rows of a generator from the rows `a` of log(P) / t; `i` is the position of
# the diagonal entry.

# Quasi-optimization: Euclidean projection of `a` onto
# {z : z[j] >= 0 for j != i, sum(z) = 0}. The solution is
# z[j] = max(a[j] - c, 0) for j != i, z[i] = a[i] - c, with c the root of the
# decreasing function c -> a[i] - c + sum(max(a[j] - c, 0)); with the
# off-diagonal entries sorted increasingly, c is found as the first k (number
# of entries set to zero) for which the smallest kept entry is at least c.
.generatorRowQO <- function(a, i) {
  d <- a[i]
  s <- sort(a[-i])
  n1 <- length(s)
  shift <- d
  for (k in 0:(n1 - 1L)) {
    ck <- (d + sum(s[(k + 1L):n1])) / (n1 - k + 1)
    if (s[k + 1L] >= ck) {
      shift <- ck
      break
    }
  }
  z <- a - shift
  z[-i] <- pmax(z[-i], 0)
  z[i] <- -sum(z[-i])
  z
}

# Weighted adjustment as in ctmcd::gmWA: the total B of the negative
# off-diagonal entries is taken from the positive ones in proportion to their
# size, then negative entries are set to zero.
.generatorRowWA <- function(a, i) {
  off <- a[-i]
  neg <- sum(pmax(-off, 0))
  pos <- sum(pmax(off, 0))
  if (neg > 0 && pos > 0) off <- off - neg / pos * abs(off)
  off <- pmax(off, 0)
  z <- a
  z[-i] <- off
  z[i] <- -sum(off)
  z
}

# Diagonal adjustment: negative off-diagonal entries set to zero, diagonal
# entry set so that the row sums to zero.
.generatorRowDA <- function(a, i) {
  z <- a
  z[-i] <- pmax(a[-i], 0)
  z[i] <- -sum(z[-i])
  z
}

#' Expected hitting time of a state in a continuous time Markov chain
#'
#' @description Expected time for a continuous time Markov chain started in
#'   state `i` to reach state `j` for the first time, or, if `j` is a set of
#'   states, to reach any of them.
#'
#' @param C A [`ctmc`][ctmc-class] object.
#' @param i Starting state, given by its index (position in `states(C)`) or
#'   its name. If missing, the expected hitting times from every state are
#'   returned.
#' @param j Target state, or a vector of target states, given by their
#'   indices or names.
#' @param useRCpp Logical: solve the linear system in C++ (default) or with
#'   [base::solve()]?
#'
#' @details The expected hitting times \eqn{m_k} of the set \eqn{J} from the
#'   states \eqn{k \notin J} solve \eqn{\sum_{l \notin J} Q_{kl} m_l = -1}
#'   (Norris 1997, Section 3.3), and \eqn{m_k = 0} for \eqn{k \in J}. Every
#'   state outside `j` must have a positive exit rate, otherwise an error is
#'   given; the times are finite only if `j` is reachable from every state,
#'   otherwise the system is singular. With `j` the absorbing states of an
#'   absorbing chain these are the mean absorption times
#'   ([meanAbsorptionTime()]).
#'
#' @return With `i`, a number, the expected hitting time of `j` from `i` (0
#'   if `i` is in `j`). Without `i`, a named vector with the expected hitting
#'   time from each state.
#'
#' @references Norris, J. R. (1997). Markov Chains. Cambridge University
#'   Press.
#'
#' @author Vandit Jain; sets of target states and names by Mauricio Ricardo
#'   Delgado Quintero
#' @family continuous time Markov chains
#' @examples
#' states <- c("a", "b", "c", "d")
#' gen <- matrix(c(-1, 1/2, 1/2, 0,
#'                 1/4, -1/2, 0, 1/4,
#'                 1/6, 0, -1/3, 1/6,
#'                 0, 0, 0, 0), nrow = 4, byrow = TRUE,
#'               dimnames = list(states, states))
#' ctmc <- new("ctmc", states = states, byrow = TRUE, generator = gen,
#'             name = "testctmc")
#' ExpectedTime(ctmc, 1, 4) # from "a" to the absorbing state "d"
#' ExpectedTime(ctmc, "a", c("c", "d")) # from "a" to "c" or "d"
#' ExpectedTime(ctmc, j = "d") # from every state
#' @export
# Expected time to reach the set of states j starting from state i. Let Q' be the generator restricted
# to the states outside j; the vector m of expected hitting times solves the linear system  Q' m = -1.
ExpectedTime <- function(C, i, j, useRCpp = TRUE) {
  # take generator from ctmc-class object
  Q <- as.matrix(C@generator)

  # in case where generator is written column wise
  if (!C@byrow) {
    Q <- t(Q)
  }
  NoofStates <- dim(C)

  # states given by index or by name
  toIndex <- function(x, what) {
    if (is.character(x)) {
      idx <- match(x, C@states)
    } else if (is.numeric(x) && all(!is.na(x)) && all(x == round(x))) {
      idx <- as.integer(x)
      idx[idx < 1 | idx > NoofStates] <- NA
    } else {
      idx <- NA
    }
    if (length(x) == 0 || anyNA(idx)) {
      stop("'", what, "' must give states of C by index or name")
    }
    idx
  }
  j <- unique(toIndex(j, "j"))
  if (!missing(i)) {
    if (length(i) != 1) {
      stop("'i' must be a single state")
    }
    i <- toIndex(i, "i")
  }

  # states outside the target set
  Exceptj <- setdiff(seq_len(NoofStates), j)
  m <- numeric(NoofStates)
  if (length(Exceptj) > 0) {
    # build matrix with values from Q such that neither the row nor the column is in j
    Q_Exceptj <- Q[Exceptj, Exceptj, drop = FALSE]

    # check for positivity of holding times except for the states in j
    if (!all(diag(Q_Exceptj) != 0)) {
      stop("Holding times for all states except j should be greater than 0")
    }

    # Right-hand side b = (-1, ..., -1) and the system  Q' x = b.
    b <- rep(-1, length(Exceptj))
    if (useRCpp) {
      out <- .ExpectedTimeRCpp(Q_Exceptj, b)
    } else {
      out <- solve(Q_Exceptj, b)
    }
    m[Exceptj] <- as.numeric(out)
  }
  names(m) <- C@states

  if (missing(i)) {
    return(m)
  }
  m[[i]]
}

#' Transition probabilities of a continuous time Markov chain at time t
#'
#' @description Computes the transition matrix \eqn{P(t) = \exp(t Q)} of a
#'   continuous time Markov chain with generator \eqn{Q}, or one of its rows.
#'
#' @param C A [`ctmc`][ctmc-class] object.
#' @param t Time, a non-negative number.
#' @param x0 Optional index (position in `states(C)`) of the initial state.
#' @param useRCpp Logical: compute the matrix exponential in C++ (default) or
#'   with [expm::expm()]? Only used with `method = "expm"`.
#' @param method `"expm"` (default) for the matrix exponential, or
#'   `"uniformization"`.
#' @param epsilon Truncation error of the Poisson series when
#'   `method = "uniformization"`.
#'
#' @details With `method = "uniformization"`, \eqn{P(t)} is computed as
#'   \deqn{P(t) = \sum_{k \ge 0} e^{-qt} \frac{(qt)^k}{k!} \hat{P}^k,
#'   \qquad \hat{P} = I + Q / q,}
#'   where \eqn{q = \max_i |Q_{ii}|}, and the series is truncated when the
#'   remaining Poisson mass is below `epsilon`, so every entry is within
#'   `epsilon` of the exact value. All the terms are non-negative, so the
#'   result is a proper stochastic matrix even for stiff generators; the
#'   number of terms grows with \eqn{qt}.
#'
#' @return Without `x0`, the matrix \eqn{P(t)}, with the states as dimnames,
#'   whose entry \eqn{(i, j)} is the probability of being in state `j` at time
#'   `t` when starting from `i`. With `x0`, row `x0` of that matrix: the
#'   distribution of the state at time `t` when starting from `x0`.
#'
#' @references Dobrow, R. P. (2016). Introduction to Stochastic Processes with
#'   R. Wiley.
#'
#'   Stewart, W. J. (2009). Probability, Markov Chains, Queues, and
#'   Simulation. Princeton University Press.
#'
#' @author Vandit Jain; uniformization by Mauricio Ricardo Delgado Quintero
#' @family continuous time Markov chains
#' @examples
#' states <- c("a", "b", "c", "d")
#' gen <- matrix(c(-1, 1/2, 1/2, 0,
#'                 1/4, -1/2, 0, 1/4,
#'                 1/6, 0, -1/3, 1/6,
#'                 0, 0, 0, 0), nrow = 4, byrow = TRUE,
#'               dimnames = list(states, states))
#' ctmc <- new("ctmc", states = states, byrow = TRUE, generator = gen,
#'             name = "testctmc")
#' probabilityatT(ctmc, 1)
#' probabilityatT(ctmc, 1, x0 = 1)
#' probabilityatT(ctmc, 1, method = "uniformization")
#' @export
# Transition probabilities of a continuous chain at time t: P(t) = exp(t Q) (matrix exponential),
# or its uniformization series.
probabilityatT <- function(C, t, x0, useRCpp = TRUE,
                           method = c("expm", "uniformization"), epsilon = 1e-10){
  method <- match.arg(method)

  if(!is(C,"ctmc")){
    stop("Provided object is not a ctmc object")
  }
  if(t < 0){
    stop("Time provided should be greater than equal to 0")
  }
  # take generator from ctmc-class object
  Q <- C@generator
  
  # in case where generator is written column wise
  if (!C@byrow) {
    Q <- t(Q)
  }
  NoofStates <- dim(C)
  
  
  # Matrix exponential, in C++ or with expm::expm().
  # calculate transition functoin at time t using Kolmogorov backward equation
  if (method == "uniformization") {
    P <- .uniformizedProbabilityatT(unname(as.matrix(Q)), t, epsilon)
  } else if (useRCpp) {
    P <- .probabilityatTRCpp(t*Q);
  }
  else{
  P <- expm(t*Q)
  }
  
  
  # With x0 only the row of the starting state is returned, otherwise the whole matrix.
  # return the row vector according to state at time t=0 if x0 is provided
  # if x0 not provided returns the whole matrix
  # hence returns probability of being at state j at time t if state at t =0 is x0
  # where j is from 1:noofStates
  if(missing(x0)){
    P <- matrix(P, nrow = NoofStates, dimnames = list(C@states,C@states))
    return(P)
  } else {
    if(x0 > NoofStates || x0 < 1){
      stop("Initial state provided is not correct")
    }
    return(P[x0,])
  }
}

# Uniformization: P(t) = sum_k dpois(k, q t) Phat^k with Phat = I + Q / q and q = max_i |Q_ii|.
# Q is a generator by rows. The series stops at the (1 - epsilon) Poisson quantile, so the
# omitted mass, and the error of every entry, is below epsilon.
.uniformizedProbabilityatT <- function(Q, t, epsilon) {
  if (!is.numeric(epsilon) || length(epsilon) != 1 || is.na(epsilon) ||
      epsilon <= 0 || epsilon >= 1) {
    stop("epsilon must be a number in (0, 1)")
  }
  n <- nrow(Q)
  q <- max(-diag(Q))
  if (q <= 0 || t == 0) return(diag(n))
  Phat <- diag(n) + Q / q
  Phat[Phat < 0] <- 0  # round-off of 1 + Q_ii / q in the state with the largest rate
  qt <- q * t
  K <- qpois(1 - epsilon, qt)
  P <- dpois(0, qt) * diag(n)
  term <- diag(n)
  for (k in seq_len(K)) {
    term <- term %*% Phat
    P <- P + dpois(k, qt) * term
  }
  P
}




#' Expected occupation times of a continuous time Markov chain
#'
#' @description Computes the expected time that a continuous time Markov
#'   chain with generator \eqn{Q} spends in each state during \eqn{[0, t]}:
#'   the occupation time matrix
#'   \deqn{M(t) = \int_0^t P(s) \, ds = \int_0^t \exp(s Q) \, ds,}
#'   whose entry \eqn{(i, j)} is the expected time spent in state `j` up to
#'   time `t` when starting from state `i`, or one of its rows, or the
#'   expected occupation times from an initial distribution. With a discount
#'   rate \eqn{\alpha > 0} it computes the discounted occupation times
#'   \deqn{M_\alpha(t) = \int_0^t e^{-\alpha s} \exp(s Q) \, ds,}
#'   also over an infinite horizon, \eqn{t = \infty}.
#'
#' @param C A [`ctmc`][ctmc-class] object.
#' @param t Time, a non-negative number; `Inf` is allowed when
#'   `discount > 0`.
#' @param x0 Optional initial state, given by its index (position in
#'   `states(C)`) or its name.
#' @param initDist Optional initial distribution: a probability vector with one
#'   element per state, in the order of `states(C)`. At most one of `x0` and
#'   `initDist` may be given.
#' @param discount Discount rate \eqn{\alpha}, a non-negative number
#'   (default 0, no discounting): time spent at time \eqn{s} is weighted by
#'   \eqn{e^{-\alpha s}}.
#'
#' @details The integral is computed exactly, up to rounding error, as the
#'   upper right block of the exponential of the block matrix
#'   \deqn{\left(\begin{array}{cc} Q & I \\ 0 & 0 \end{array}\right) t}{[Q I; 0 0] t}
#'   (Van Loan 1978), with [expm::expm()]. No diagonalization or inversion of
#'   \eqn{Q} is needed, so absorbing states and reducible chains are handled.
#'
#'   Each row of \eqn{M(t)} sums to `t`, and for an irreducible chain
#'   \eqn{M(t) / t} tends, as `t` grows, to a matrix whose rows are the
#'   stationary distribution ([steadyStates()]).
#'
#'   With a discount rate \eqn{\alpha > 0}, \eqn{Q} is replaced by
#'   \eqn{Q - \alpha I} in the block matrix, and each row of
#'   \eqn{M_\alpha(t)} sums to \eqn{(1 - e^{-\alpha t}) / \alpha}. Over
#'   an infinite horizon, \eqn{M_\alpha(\infty) = (\alpha I - Q)^{-1}}, the
#'   resolvent of \eqn{Q}, computed by solving a linear system; its rows sum
#'   to \eqn{1 / \alpha}. If a reward is earned at rate \eqn{r_j} while in
#'   state \eqn{j}, `occupationTime(C, Inf, discount = alpha) %*% r` is the
#'   expected total discounted reward from each initial state.
#'
#' @return Without `x0` and `initDist`, the matrix \eqn{M(t)}, with the states
#'   as dimnames. With `x0`, row `x0` of that matrix, a named vector: the
#'   expected time spent in each state up to time `t` when starting from `x0`.
#'   With `initDist`, the named vector `initDist %*% M(t)`.
#'
#' @references Van Loan, C. F. (1978). Computing integrals involving the
#'   matrix exponential. IEEE Transactions on Automatic Control 23(3),
#'   395-404.
#'
#'   Kulkarni, V. G. (2011). Introduction to Modeling and Analysis of
#'   Stochastic Systems, 2nd ed. Springer. Section 6.5.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @family continuous time Markov chains
#' @seealso [probabilityatT()], whose value \eqn{P(t)} is the derivative of
#'   \eqn{M(t)}.
#' @examples
#' states <- c("a", "b", "c", "d")
#' gen <- matrix(c(-1, 1/2, 1/2, 0,
#'                 1/4, -1/2, 0, 1/4,
#'                 1/6, 0, -1/3, 1/6,
#'                 0, 0, 0, 0), nrow = 4, byrow = TRUE,
#'               dimnames = list(states, states))
#' ctmc <- new("ctmc", states = states, byrow = TRUE, generator = gen,
#'             name = "testctmc")
#' occupationTime(ctmc, 2)
#' occupationTime(ctmc, 2, x0 = "a")
#' occupationTime(ctmc, 2, initDist = c(0.5, 0.5, 0, 0))
#' # discounted at rate 0.1, over [0, 2] and over an infinite horizon
#' occupationTime(ctmc, 2, x0 = "a", discount = 0.1)
#' occupationTime(ctmc, Inf, x0 = "a", discount = 0.1)
#' @export
# Occupation times of a continuous chain: M(t) = int_0^t exp(s Q) ds. Van Loan (1978): the
# exponential of the block matrix [Q I; 0 0] t is [exp(tQ) M(t); 0 I], so M(t) is its upper right block.
# With a discount rate alpha, exp(-alpha s) exp(s Q) = exp(s (Q - alpha I)): the same with Q - alpha I,
# and for t = Inf the integral is the resolvent (alpha I - Q)^{-1}.
occupationTime <- function(C, t, x0, initDist, discount = 0) {

  if (!is(C, "ctmc")) {
    stop("Provided object is not a ctmc object")
  }
  if (!is.numeric(discount) || length(discount) != 1 || is.na(discount) ||
      !is.finite(discount) || discount < 0) {
    stop("'discount' must be a single finite non-negative number")
  }
  if (!is.numeric(t) || length(t) != 1 || is.na(t) || t < 0 ||
      (!is.finite(t) && discount == 0)) {
    stop("'t' must be a single non-negative number, finite unless 'discount' is positive")
  }
  if (!missing(x0) && !missing(initDist)) {
    stop("Give at most one of 'x0' and 'initDist'")
  }

  Q <- as.matrix(C@generator)
  # generator stored by columns
  if (!C@byrow) {
    Q <- t(Q)
  }
  n <- dim(C)

  if (is.infinite(t)) {
    # Infinite horizon with discounting: the resolvent (alpha I - Q)^{-1}.
    M <- solve(discount * diag(n) - Q)
  } else {
    # Block matrix A = [Q - alpha I, I; 0 0]; exp(t A) has M(t) in rows 1:n, columns (n+1):(2n).
    A <- matrix(0, 2 * n, 2 * n)
    A[1:n, 1:n] <- Q - discount * diag(n)
    A[1:n, (n + 1):(2 * n)] <- diag(n)
    M <- expm::expm(t * A)[1:n, (n + 1):(2 * n), drop = FALSE]
  }
  M <- matrix(as.numeric(M), nrow = n, dimnames = list(C@states, C@states))

  if (!missing(x0)) {
    if (length(x0) != 1 || is.na(x0)) {
      stop("'x0' must be a single state index or name")
    }
    if (is.character(x0)) {
      if (!(x0 %in% C@states)) {
        stop("Initial state provided is not correct")
      }
    } else if (!is.numeric(x0) || x0 != round(x0) || x0 < 1 || x0 > n) {
      stop("Initial state provided is not correct")
    }
    return(M[x0, ])
  }

  if (!missing(initDist)) {
    if (!is.numeric(initDist) || length(initDist) != n || anyNA(initDist) ||
        any(initDist < 0) || abs(sum(initDist) - 1) > sqrt(.Machine$double.eps)) {
      stop("'initDist' must be a probability vector with one element per state")
    }
    out <- as.numeric(initDist %*% M)
    names(out) <- C@states
    return(out)
  }

  M
}


#' Build a continuous time Markov chain from events
#'
#' @description Builds the [`ctmc`][ctmc-class] of a system described by
#'   several variables (for example the number of customers in each station
#'   of a network) from a list of events, each with the change it makes to
#'   the variables and its rate, as these models are usually written: "a
#'   customer arrives at rate \eqn{\lambda}, adding one to the first
#'   variable; each busy server finishes at rate \eqn{\mu}, \dots". The
#'   generator over all the states of `space` is assembled from the events.
#'
#' @param space The state space: a data frame or a matrix with one named
#'   column per variable and one row per state, the values being numbers (for
#'   example `expand.grid(x = 0:N, y = 0:N)`, keeping the rows with
#'   `x + y <= N`).
#' @param events A named list of events. Each event is a list with elements
#'   \describe{
#'     \item{`change`}{The change of the state when the event occurs: a
#'       numeric vector with one element per variable (in the order of the
#'       columns of `space`, or named after them), or a function of the state
#'       returning one, for changes that depend on the state (such as "a
#'       vehicle takes `min(y, m)` items").}
#'     \item{`rate`}{The rate of the event: a non-negative number, or a
#'       function of the state returning one (for example
#'       `function(s) mu * s[["x"]]`).}
#'   }
#'   The functions receive the state as a named numeric vector.
#' @param outside What to do when an event of positive rate leads outside
#'   `space`: `"error"` (default), since it usually reveals a missing
#'   boundary condition, or `"drop"`, to ignore the event in that state (the
#'   event is blocked, as an arrival to a full system), which is the usual
#'   way to truncate an infinite state space.
#' @param sep Separator of the values of the variables in the state names.
#' @param name Name of the chain.
#'
#' @details The rate from state \eqn{s} to state \eqn{s' \neq s} is the sum
#'   of the rates of the events that lead from \eqn{s} to \eqn{s'}; events
#'   that leave the state unchanged (such as a vehicle arriving at an empty
#'   platform) do not appear in the generator, and the diagonal makes each row
#'   sum to zero. The states are named after the values of the variables
#'   joined by `sep`, for instance `"2,1"`.
#'
#' @return A [`ctmc`][ctmc-class] object stored by rows.
#'
#' @references Kulkarni, V. G. (2011). Introduction to Modeling and Analysis
#'   of Stochastic Systems, 2nd ed. Springer. Chapter 6.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @seealso [steadyStates()], [probabilityatT()], [generatorToTransitionMatrix()]
#'
#' @examples
#' # People dancing (x) and resting (y) in a zone of capacity 4: arrivals at
#' # rate 1, each dancer leaves at rate 0.2 and gets tired at rate 0.5, each
#' # resting person ends the rest at rate 1 and then dances again or leaves
#' # with probability 1/2.
#' N <- 4
#' space <- subset(expand.grid(x = 0:N, y = 0:N), x + y <= N)
#' events <- list(
#'   arrival = list(change = c(1, 0), rate = function(s) if (sum(s) < N) 1 else 0),
#'   leave   = list(change = c(-1, 0), rate = function(s) 0.2 * s[["x"]]),
#'   tired   = list(change = c(-1, 1), rate = function(s) 0.5 * s[["x"]]),
#'   back    = list(change = c(1, -1), rate = function(s) 0.5 * s[["y"]]),
#'   goHome  = list(change = c(0, -1), rate = function(s) 0.5 * s[["y"]])
#' )
#' zone <- ctmcFromEvents(space, events)
#' pi <- as.numeric(steadyStates(zone))
#' # mean number of people in the zone
#' sum(pi * rowSums(space))
#' @export
# ctmcFromEvents(): every state of `space` gets a key (its values joined by sep). For each state and
# event the destination is state + change; its key is looked up among the keys of the space and the
# rate is added to the generator entry. The diagonal makes the rows sum to zero.
ctmcFromEvents <- function(space, events, outside = c("error", "drop"), sep = ",",
                           name = "CTMC from events") {
  outside <- match.arg(outside)
  if (!is.character(name) || length(name) != 1L) {
    stop("name must be a single character string.")
  }
  m <- .chainFromEvents(space, events, outside, sep, field = "rate")
  Q <- m$weights
  diag(Q) <- -rowSums(Q)

  new("ctmc", states = m$keys, byrow = TRUE, generator = Q, name = name)
}

#' Lower transition probability of an imprecise continuous time Markov chain
#'
#' @description For an imprecise continuous time Markov chain, whose
#'   transition rates are only known to lie in intervals, computes the lower
#'   probability of being in state `i` at time `s`, as a function of the state
#'   at time `t` (Krak et al. 2017).
#'
#' @param C An `ictmc` object: its slot `Q` is a generator and row \eqn{k} of
#'   the rates may be scaled by any factor in `range[k, ]`.
#' @param i Index (position in the states of `C`) of the state whose lower
#'   probability is computed.
#' @param t Initial time (default 0).
#' @param s Final time, larger than `t`.
#' @param error Maximum approximation error (default 0.001).
#' @param useRCpp Logical: use the C++ implementation (default)? It requires
#'   `t` and `s` to be integer-valued.
#'
#' @details The lower transition operator is approximated by
#'   \eqn{n} steps \eqn{g \leftarrow g + \delta \underline{Q} g}, with
#'   \eqn{\delta = (s - t) / n} and \eqn{n} chosen so that the error is below
#'   `error`, starting from the indicator of state `i`; \eqn{\underline{Q}}
#'   takes, in each row, the smaller of the values given by the two extremes of
#'   the interval of rates.
#'
#' @return A numeric vector with one element per state \eqn{x}: the lower
#'   probability that the chain is in state `i` at time `s` given that it is in
#'   \eqn{x} at time `t`. With degenerate intervals (`range` equal to 1) it is
#'   column `i` of \eqn{\exp((s - t) Q)}, up to `error`.
#'
#' @references Krak, T., De Bock, J. and Siebes, A. (2017). Imprecise
#'   continuous-time Markov chains. International Journal of Approximate
#'   Reasoning 88, 452-528.
#'
#' @author Vandit Jain
#' @family continuous time Markov chains
#' @examples
#' states <- c("n", "y")
#' Q <- matrix(c(-1, 1, 1, -1), nrow = 2, byrow = TRUE,
#'             dimnames = list(states, states))
#' range <- matrix(c(1/52, 3/52, 1/2, 2), nrow = 2, byrow = TRUE)
#' ictmc <- new("ictmc", states = states, Q = Q, range = range,
#'              name = "testictmc")
#' impreciseProbabilityatT(ictmc, i = 2, t = 0, s = 1, error = 1e-3)
#' @export
# Imprecise CTMC: the rates are only known to lie within intervals. This function computes the LOWER
# expectation of the indicator of state i at time s (Krak et al. 2017) by repeated small Euler steps:
#   g <- g + delta * lower(Q g),  delta = (s - t)/n ,
# where the number of steps n is chosen so that the error is below `error`.
impreciseProbabilityatT <- function(C, i, t=0, s, error = 10^-3, useRCpp = TRUE){
  if (length(error) != 1L || is.na(error) || !is.finite(error) || error <= 0) {
    stop("error must be a finite positive number")
  }
  if (length(t) != 1L || length(s) != 1L || anyNA(c(t, s)) ||
      any(!is.finite(c(t, s)))) {
    stop("t and s must be finite scalar time points")
  }
  ##  input validity checking
  if(s <= t){
    stop("Please provide time points such that initial time is greater than or equal to end point")
  }
  
  if(!is(C,'ictmc')){
    stop("Please provide a valid ictmc-class object")
  }
  noOfstates <-length(C@states)
  if (length(i) != 1L || is.na(i) || !is.finite(i) || i != floor(i)) {
    stop("Please provide a valid initial state")
  }
  if (useRCpp && (t != floor(t) || s != floor(s))) {
    stop("t and s must be integer-valued when useRCpp is TRUE")
  }
  
  if(i <= 0 || i > noOfstates){
    stop("Please provide a valid initial state")
  }
  ### validity checking ends
  if (useRCpp) {
    Qgx <- .impreciseProbabilityatTRCpp(C,i,t,s,error)
  } else {
  ## extract values from ictmc object 
  Q <- C@Q
  range <- C@range
  
  # Norm of the operator Q: the largest row sum of |Q| times the upper range.
  ### calculate ||QI_i||
  
  #initialise Q norm value
  QNorm <- -1
  
  for(i in 1:noOfstates){
    sum <- 0
    for(j in 1:noOfstates){
      sum <- sum + abs(Q[i,j])
    }
    QNorm <- max(sum*range[i,2],QNorm)
  }
  
  # n = number of Euler steps needed to reach the required precision.
  ### calculate no of iterations
  # The 1 is for norm of I_s i.e. ||I_s|| which equals 1
  n <- max((s-t)*QNorm, (s-t)*(s-t)*QNorm*QNorm*1/(2*error))
  
  ### calculate delta
  delta <- (s-t)/n
  
  ### build I_i vector
  Ii <- rep(0, noOfstates)
  Ii[i] <- 1
  
  
  # Lower operator: for each state take the minimum of the two extremes of the interval.
  ### calculate value of lower operator _QI_i(x) for all x belongs to no ofStates
  values <- Q%*%Ii
  Qgx <- rep(0, noOfstates)
  for(i in 1:noOfstates){
    Qgx[i] <- min(values[i]*range[i,1], values[i]*range[i,2])
  }
  Qgx <- delta*Qgx
  Qgx <- Ii + Qgx
  for(iter in 1:n-1){
    temp <- Qgx
    values <- Q%*%Qgx
    for(i in 1:noOfstates){
      Qgx[i] <- min(values[i]*range[i,1], values[i]*range[i,2])
    }
    Qgx <- delta*Qgx
    Qgx <- temp + Qgx
  }
  }
  return(Qgx)
}



#' Check whether a continuous time Markov chain is irreducible
#'
#' @description A continuous time Markov chain is irreducible if every state
#'   can be reached from every other state, which is the case if and only if
#'   its embedded jump chain is irreducible.
#'
#' @param ctmc A [`ctmc`][ctmc-class] object.
#'
#' @return `TRUE` if the chain is irreducible, `FALSE` otherwise.
#'
#' @references Sigman, K. (2009). Continuous-time Markov chains. Lecture
#'   notes, Columbia University.
#'
#' @author Vandit Jain
#' @family continuous time Markov chains
#' @examples
#' energyStates <- c("sigma", "sigma_star")
#' gen <- matrix(c(-3, 3, 1, -1), nrow = 2, byrow = TRUE,
#'               dimnames = list(energyStates, energyStates))
#' molecularCTMC <- new("ctmc", states = energyStates, byrow = TRUE,
#'                      generator = gen, name = "Molecular Transition Model")
#' is.CTMCirreducible(molecularCTMC)
#' @export
# A CTMC is irreducible iff its embedded jump chain is irreducible.
is.CTMCirreducible <- function(ctmc) {
  
  if(!is(ctmc, 'ctmc') ) {
    stop("please provide a valid ctmc class object")
  }
  
  ## gets the embeded chain matrix, in the same orientation as the generator
  embeddedChainMatrix <- generatorToTransitionMatrix(ctmc@generator,
                                                     byrow = ctmc@byrow)


  ## forms a markovchain object related to embedded transition matrix
  markovchainObject <- new("markovchain",states = ctmc@states,
                           byrow = ctmc@byrow,
                           transitionMatrix = embeddedChainMatrix)
  
  ## returns result using is.irreducible function on embedded chain transition matrix
  return(is.irreducible(markovchainObject))

}

#' Check whether a continuous time Markov chain is ergodic
#'
#' @description A finite continuous time Markov chain is ergodic, that is, it
#'   has a unique stationary distribution \eqn{\pi} and
#'   \eqn{P(t) \to \mathbf{1}\pi} as \eqn{t \to \infty} from every initial
#'   state, if and only if it is irreducible.
#'
#' @param ctmc A [`ctmc`][ctmc-class] object.
#'
#' @details Unlike discrete time chains, no aperiodicity condition is needed:
#'   the holding times are exponential, so \eqn{P(t)} has positive diagonal
#'   for every \eqn{t > 0} and a continuous time chain cannot be periodic,
#'   even when its embedded jump chain is (a birth-death chain, for example).
#'
#' @return `TRUE` if the chain is ergodic, `FALSE` otherwise.
#'
#' @references Norris, J. R. (1997). Markov Chains. Cambridge University
#'   Press.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @family continuous time Markov chains
#' @seealso [is.CTMCirreducible()], [steadyStates()]
#' @examples
#' energyStates <- c("sigma", "sigma_star")
#' gen <- matrix(c(-3, 3, 1, -1), nrow = 2, byrow = TRUE,
#'               dimnames = list(energyStates, energyStates))
#' molecularCTMC <- new("ctmc", states = energyStates, byrow = TRUE,
#'                      generator = gen, name = "Molecular Transition Model")
#' is.CTMCergodic(molecularCTMC)
#'
#' # an absorbing state makes the chain non ergodic
#' absorbing <- matrix(c(-1, 1, 0, 0), nrow = 2, byrow = TRUE,
#'                     dimnames = list(energyStates, energyStates))
#' is.CTMCergodic(new("ctmc", states = energyStates, byrow = TRUE,
#'                    generator = absorbing))
#' @export
# A finite CTMC is ergodic iff it is irreducible (no periodicity in continuous time).
is.CTMCergodic <- function(ctmc) {
  if (!is(ctmc, "ctmc")) {
    stop("please provide a valid ctmc class object")
  }
  is.CTMCirreducible(ctmc)
}



#' Check whether a continuous time Markov chain is time reversible
#'
#' @description A continuous time Markov chain with stationary distribution
#'   \eqn{\pi} is time reversible if it satisfies the detailed balance
#'   equations \eqn{\pi_i Q_{ij} = \pi_j Q_{ji}} for all states \eqn{i, j}.
#'
#' @param ctmc A [`ctmc`][ctmc-class] object.
#'
#' @details The equations are checked up to a relative tolerance of
#'   \eqn{\sqrt{\epsilon}} (about \eqn{1.5 \times 10^{-8}}) of the largest
#'   flow \eqn{\pi_i |Q_{ij}|}, because \eqn{\pi} is computed numerically.
#'   When the chain has several stationary distributions they must all
#'   satisfy them.
#'
#' @return `TRUE` if the chain is time reversible, `FALSE` otherwise.
#'
#' @references Dobrow, R. P. (2016). Introduction to Stochastic Processes with
#'   R. Wiley.
#'
#' @author Vandit Jain
#' @family continuous time Markov chains
#' @examples
#' energyStates <- c("sigma", "sigma_star")
#' gen <- matrix(c(-3, 3, 1, -1), nrow = 2, byrow = TRUE,
#'               dimnames = list(energyStates, energyStates))
#' molecularCTMC <- new("ctmc", states = energyStates, byrow = TRUE,
#'                      generator = gen, name = "Molecular Transition Model")
#' is.TimeReversible(molecularCTMC)
#'
#' # a birth-death chain is reversible, a cycle is not
#' s <- c("a", "b", "c")
#' birthDeath <- matrix(c(-0.3, 0.3, 0,
#'                        0.1, -0.5, 0.4,
#'                        0, 0.7, -0.7), nrow = 3, byrow = TRUE,
#'                      dimnames = list(s, s))
#' is.TimeReversible(new("ctmc", states = s, byrow = TRUE, generator = birthDeath))
#' cycle <- matrix(c(-1, 1, 0, 0, -1, 1, 1, 0, -1), nrow = 3, byrow = TRUE,
#'                 dimnames = list(s, s))
#' is.TimeReversible(new("ctmc", states = s, byrow = TRUE, generator = cycle))
#' @export
# Time reversibility (detailed balance in continuous time): pi_i Q_ij = pi_j Q_ji for all i, j.
is.TimeReversible <- function(ctmc) {
  
  if(!is(ctmc,"ctmc")) {
    stop("please provide a valid ctmc-class object")
  }
  
  ## get steady state probabilities
  Pi <- steadyStates(ctmc)
  
  ## initialise boolean result
  check <- TRUE
  
  ## checks for byrow
  if (!ctmc@byrow)
    gen <- t(ctmc@generator)
  else
    gen <- ctmc@generator
  
  # Detailed balance pi_i Q_ij = pi_j Q_ji, checked on the flow matrix
  # F = diag(pi) Q against its transpose, up to a relative tolerance: pi is
  # computed numerically, so an exact comparison (as before version 1.2.1)
  # wrongly rejected reversible chains. With several stationary
  # distributions (one per row, or per column if byrow = FALSE) each must
  # satisfy it.
  if (is.null(Pi)) return(FALSE)
  Pi <- as.matrix(Pi)
  if (!ctmc@byrow) Pi <- t(Pi)
  for (k in seq_len(nrow(Pi))) {
    flows <- Pi[k, ] * gen
    scale <- max(abs(flows))
    if (any(abs(flows - t(flows)) > sqrt(.Machine$double.eps) * scale)) check <- FALSE
  }
  
  return(check)
  
}



# Old, disabled code kept for reference (a search for generators of a transition matrix).
# `generator/nextki` <- function(k) {
#   if(k >= 0) return(-1-k)
#   return(-k)
# }
# 
# `generator/nextk` <- function(k, Kmin, Kmax) {
#   if(is.null(k)) {
#     k <- rep(0, length(Kmin))
#     return(list(ans = TRUE, k = k))
#   }
#   
#   if(length(Kmin) == 0) {
#     return(list(ans = FALSE, k = k))
#   }
#   
#   i <- 1
#   kl <- k
#   kl[i] <- `generator/nextki`(kl[i])
#   while (kl[i] > Kmax[i] || kl[i] < Kmin[i]) {
#     kl[i] <- 0
#     i <- i+1
#     if(i > length(kl)) {
#       k <- kl
#       return(list(ans = FALSE, k = k))
#     }
#     kl[i] <- `generator/nextki`(kl[i])
#   }
#   k <- kl
#   return(list(ans = TRUE, k = k))
# }
# 
# `generator/generator` <- function(Po, Di, odi) {
#   P <- Po
#   N <- nrow(P)
#   
#   if(Di > 22) return(NULL) # bad idea
#   options(digits = Di)
#   odigs <- odi
#   
#   rSum <- rowSums(P)
#   if(! all(abs(1-rSum) < 0.001)) {
#     stop("Sum of each rows of Po should be equal to 1")
#   }
#   
#   P <- P/rSum
#   d <- det(P)
#   
#   if(d <= 0) {
#     cat("Matrix has non-positive determinant")
#     return(NULL)
#   }
#   
#   diagP <- 1
#   for(i in 1:nrow(P)) diagP <- diagP * P[i, i]
#   
#   if(d >= diagP) {
#     cat("Determinant exceeds product of diagonal elements\n")
#     return(NULL)
#   }
#   
#   E <- eigen(P)[[1]]
#   B <- eigen(P)[[2]]
#   
#   print("Eigenvalues")
#   print(E)
#   
#   # risky 
#   if(length(unique(E)) != length(E)) {
#     warning("Matrix does not have distinct eigenvalues")
#   }
#   
#   L <- abs(log(d))
#   addigs <- 2 + round(log10(1/Matrix::rcond(B))) + round(L/log(10)) # problem
#   
#   if(options()$digits < odigs + addigs) {
#     if(odigs + addigs > 100) {
#       print("Eigenvector matrix is singular")
#       return(NULL)
#     }
#     
#     cat('Going to', odigs + addigs, "digits")
#     return(`generator/generator`(Po, odigs + addigs, odigs))
#   }
#   
#   Bi <- solve(B)
#   
#   posevs <- NULL
#   negevs <- NULL
#   bestj <- NULL
#   bestQ <- NULL
#   marks <- rep(TRUE, length(E))
#   
#   for(i in 1:length(E)) { 
#     if(marks[i] && !(Re(E[i]) > 0 && Im(E[i]) == 0)) { # invalid comparison of complex number
#       cj <- Conj(E[i])
#       best <- Inf
#       if(i+1 <= length(E)) {
#         for(j in (i+1):length(E)) {
#          if(marks[j]) {
#            score <- abs(cj-E[j])
#            if(score < best) {
#              best <- score
#              bestj <- j
#            }
#          }
#         }
#       }
#         
#       if(best > 10^(3-options()$digits)) {
#         cat("Unpaired non-positive eigenvalue", E[i])
#         return(NULL)
#       }
#       marks[bestj] <- FALSE
#       if(Im(E[i]) >= 0) {
#         posevs <- c(posevs, i)
#         negevs <- c(negevs, bestj)
#         if(Im(E[bestj]) == 0) {
#           E[bestj] <- complex(real = E[bestj], imaginary = 0)
#         }
#       } else {
#         posevs <- c(posevs, bestj)  
#         negevs <- c(negevs, i)
#         if(Im(E[i]) == 0) {
#           E[i] <- complex(real = E[i], imaginary = 0)
#         }
#       }
#     }
#   }
#   
#   npairs <- length(posevs)
#   # display conjugate pairs
#   
#   Kmax <- rep(0, npairs)
#   Kmin <- Kmax
#   
#   for(i in 1:npairs) {
#     a <- Arg(E[posevs[i]])
#     Kmax[i] <- trunc((L-a)/2*pi)
#     Kmin[i] <- trunc((-L-a)/2*pi)
#   }
#   
#   # display K-max
#   # display K-min
#   
#   best <- -0.001
#   DD <- diag(log(E))
#   DK <- matlab::zeros(N)
#   res <- list(); p <- 1
#   k <- NULL
#   while(TRUE) {
#     
#     dlist <- `generator/nextk`(k, Kmin, Kmax)
#     k <- dlist$k
#     
#     if(dlist$ans == FALSE) {break}
#     
#     # display value of k
#     for(i in 1:npairs) {
#       ke <- complex(real = 0, imaginary = 2*pi*k[i])
#       DK[posevs[i], posevs[i]] <- ke
#       DK[negevs[i], negevs[i]] <- -ke
#     }
#     
#     Q <- B %*% (DD + DK) %*% Bi
#     # Q <- fnormal(Re(Q), options()$digits, 5*(10^(-1-odigs))) # define fnormal of maple
#     qmin <- Q[1,2]
#     for(i in 1:N) {
#       for(j in 1:N) {
#         if(i != j) {
#           if(Q[i, j] < qmin) qmin <- Q[i, j]
#         }
#       }
#     }
#     
#     if(EnvAllGenerators == TRUE) {
#       if(qmin > -.001) {
#         cat("Possible generator with qmin =", qmin)
#         res[[p]] <- round(Q, odigs)
#         p <- p + 1  
#       } else {
#         cat("qmin =", qmin)  
#       }
#       
#     } else {
#       if(qmin >= 0) {
#         cat("Found a generator")
#         return(round(Q, odigs))
#       } else {
#         if(qmin > best) {
#           best <- qmin
#           bestQ <- Q
#         }
#         if(qmin > -.001) {
#           cat("Approximate generator with qmin = ", qmin)
#         } else {
#           cat("qmin =", qmin)
#         }
#       }
#     }
#   }
#   
#   if(EnvAllGenerators == TRUE) {
#     return(res)
#   }
#   
#   warning("No completely valid generator found")
#   
#   if(! is.null(bestQ)) {
#     return(round(bestQ, odigs))
#   } else return(NULL)
#   
# }
# 
# generator <- function(Po, digits = 10) {
#   odigs <- digits
#   options(digits = 15)
#   if(is.matrix(Po)) {
#     P <- Po
#   } else {
#     stop("Po must be matrix")
#   }
#   
#   if(nrow(P) != ncol(P)) {
#     print(P)
#     stop('Po must be square matrix')
#   }
#   
#   if(! all(P >= 0)) {
#     print(P)
#     stop('Po must be non negative square matrix')
#   }
#   
#   `generator/generator`(P, options()$digits, odigs)
# }
