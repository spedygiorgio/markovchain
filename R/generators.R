#' Build a birth-death Markov chain
#'
#' Constructs a \code{markovchain} object for a birth-death process: a chain
#' on linearly ordered states \eqn{1,2,\ldots,n} that, from any state, can
#' only move to itself or to an immediately adjacent state.
#'
#' @param p A numeric vector of length \eqn{n-1}: \code{p[i]} is the "birth"
#'   probability of moving from state \eqn{i} up to state \eqn{i+1}.
#' @param q A numeric vector of length \eqn{n-1}, the same length as
#'   \code{p}: \code{q[i]} is the "death" probability of moving from state
#'   \eqn{i+1} down to state \eqn{i}.
#' @param states An optional character vector of \eqn{n=\code{length(p)}+1}
#'   state names. Defaults to \code{as.character(1:n)}.
#'
#' @return A new, row-stochastic \code{markovchain} object on \eqn{n}
#'   states, with transition matrix
#'   \deqn{P_{ii}=1-p_i-q_{i-1},\quad P_{i,i+1}=p_i,\quad P_{i,i-1}=q_{i-1}}
#'   (boundary terms \eqn{q_0} and \eqn{p_n} are understood to not exist,
#'   i.e. \eqn{P_{11}=1-p_1} and \eqn{P_{nn}=1-q_{n-1}}).
#'
#' @details
#' \strong{Why \code{p} and \code{q} have length \eqn{n-1}, not \eqn{n}.}
#' Every birth-death transition is a move between two adjacent states, and
#' there are exactly \eqn{n-1} adjacent pairs among \eqn{n} linearly ordered
#' states: \code{p[i]}/\code{q[i]} unambiguously describe the pair
#' \eqn{(i,i+1)}. This sidesteps a common source of confusion in this
#' construction, namely what to do with a stray "birth probability of the
#' top state" or "death probability of the bottom state" -- quantities
#' that do not correspond to any actual transition, since there is no state
#' \eqn{n+1} to be born into or state \eqn{0} to die into. Some
#' implementations accept two length-\eqn{n} vectors and quietly renormalize
#' every row so that any such leftover probability mass is redistributed
#' among the transitions that do exist; \code{birthDeath()} instead makes
#' the \eqn{n-1} genuine transition probabilities the only inputs, so there
#' is no leftover mass to (silently) dispose of in the first place.
#'
#' Every row's diagonal entry is determined by the requirement that the row
#' sums to \eqn{1}, so \code{p} and \code{q} alone fully determine \eqn{P}:
#' no separate "staying" probability is accepted or needed. \code{p+q} is
#' allowed to reach \eqn{1} for an interior state (no staying probability
#' there), but each element of \code{p} and \code{q} must itself lie in
#' \eqn{[0,1]} and \code{p[i]+q[i]} for the shared index \eqn{i} need not be
#' checked against 1 the way it would for a single state's own two
#' probabilities, since \code{p[i]} leaves state \eqn{i} while \code{q[i]}
#' leaves state \eqn{i+1}: the actual per-state constraint,
#' \eqn{p_i+q_{i-1}\le 1}, is checked directly on the assembled diagonal.
#'
#' The two boundary states \eqn{1} and \eqn{n} are reflecting only in the
#' weak sense that no birth/death carries them outside \eqn{\{1,\ldots,n\}}
#' -- they still generally have a positive probability of staying put
#' (\eqn{1-p_1} and \eqn{1-q_{n-1}} respectively) rather than being forced
#' to bounce back, unlike \code{\link{gamblersRuin}}'s absorbing ends or
#' \code{\link{toBoundedChain}}'s explicit reflecting condition, which can
#' be applied afterwards to force deterministic bouncing or absorption at
#' the ends of any chain, including one built here.
#'
#' @seealso \code{\link{gamblersRuin}}, \code{\link{toBoundedChain}},
#'   \code{\link{urnModel}}
#'
#' @examples
#' # A simple 4-state birth-death chain with constant birth/death rates.
#' bd <- birthDeath(p = c(0.3, 0.4, 0.5), q = c(0.2, 0.3, 0.1))
#' bd
#' rowSums(bd@transitionMatrix)
#'
#' @export
# birthDeath(): a chain on states 1..n that, at each step, can only move to a neighbour:
# up with probability p[i] (a 'birth'), down with probability q[i] (a 'death') or stay.
# The transition matrix is therefore tridiagonal (non-zero only on the diagonal and the two
# adjacent diagonals).
birthDeath <- function(p, q, states = NULL) {
  if (!is.numeric(p) || length(p) < 1L || anyNA(p) ||
      any(!is.finite(p)) || any(p < 0) || any(p > 1)) {
    stop("p must be a non-empty numeric vector with entries in [0, 1].")
  }
  if (!is.numeric(q) || length(q) != length(p) || anyNA(q) ||
      any(!is.finite(q)) || any(q < 0) || any(q > 1)) {
    stop("q must be a numeric vector of entries in [0, 1], the same length as p.")
  }

  # m = number of pairs of adjacent states, n = number of states = m + 1.
  m <- length(p) # number of adjacent pairs
  n <- m + 1L    # number of states

  if (!is.null(states)) {
    if (!is.character(states) || length(states) != n || anyNA(states) ||
        anyDuplicated(states)) {
      stop("states, if supplied, must be a character vector of ", n,
           " unique, non-missing names.")
    }
  } else {
    states <- as.character(seq_len(n))
  }

  # Fill the matrix: first the diagonal (probability of staying = 1 - probability of moving) ...
  P <- matrix(0, n, n, dimnames = list(states, states))
  # Interior diagonal: state i (2 <= i <= n-1) has birth p[i] and death
  # q[i-1] (the pair (i-1, i) is described by index i-1 of p/q).
  diagVals <- numeric(n)
  diagVals[1] <- 1 - p[1]
  if (n > 2L) {
    diagVals[2:(n - 1)] <- 1 - p[2:m] - q[1:(m - 1)]
  }
  diagVals[n] <- 1 - q[m]
  if (any(diagVals < -sqrt(.Machine$double.eps))) {
    stop(paste0(
      "Some implied diagonal entry is negative: for interior state i, ",
      "p[i] + q[i-1] must not exceed 1."
    ))
  }
  diag(P) <- pmax(diagVals, 0)

  # ... then the entries above (birth) and below (death) the diagonal.
  for (i in seq_len(m)) {
    P[i, i + 1L] <- p[i]
    P[i + 1L, i] <- q[i]
  }

  new("markovchain", states = states, byrow = TRUE, transitionMatrix = P,
      name = "Birth-Death Chain")
}

#' Build a continuous time birth-death Markov chain
#'
#' Constructs a [`ctmc`][ctmc-class] object for a birth-death process in
#' continuous time: a chain on the states \eqn{0, 1, \ldots, n-1} (for
#' example the number of customers in a queue, of infected people or of
#' machines under repair) that, from state \eqn{k}, can only jump to
#' \eqn{k+1} (a "birth", at rate \eqn{\lambda_k}) or to \eqn{k-1} (a
#' "death", at rate \eqn{\mu_k}). It is the continuous time counterpart of
#' [birthDeath()], with rates instead of probabilities.
#'
#' @param lambda A numeric vector of length \eqn{n-1} of non-negative birth
#'   rates: `lambda[k]` is the rate of the jump from the `k`-th state to the
#'   next one (from \eqn{k-1} to \eqn{k} with the default names).
#' @param mu A numeric vector of non-negative death rates, the same length as
#'   `lambda`: `mu[k]` is the rate of the jump from the `(k + 1)`-th state
#'   back to the `k`-th one (from \eqn{k} to \eqn{k-1} with the default
#'   names).
#' @param states An optional character vector of \eqn{n} = `length(lambda) + 1`
#'   unique state names. Defaults to `as.character(0:(n - 1))`, the size of
#'   the population.
#' @param name Name of the chain.
#'
#' @details The generator is tridiagonal: \eqn{Q_{k,k+1} = \lambda_k},
#'   \eqn{Q_{k+1,k} = \mu_k} and each diagonal entry is minus the sum of the
#'   other entries of its row. As for [birthDeath()], `lambda` and `mu` have
#'   one element per pair of adjacent states, so there is no birth rate for
#'   the last state nor death rate for the first one to be ignored.
#'
#'   When all the rates are positive the chain is irreducible and its
#'   stationary distribution follows from the detailed balance equations,
#'   \deqn{\pi_{k+1} = \pi_k \frac{\lambda_k}{\mu_k};}{pi[k+1] = pi[k] lambda[k] / mu[k];}
#'   [steadyStates()] uses this closed form, computed on the log scale, for
#'   every `ctmc` whose generator is that of an irreducible birth-death
#'   process, whether it was built by this function or not. This is exact up
#'   to rounding error and takes a linear time, where the general method
#'   computes the eigenvectors of a dense matrix.
#'
#'   Common queueing and population models are birth-death processes (with
#'   \eqn{K} the largest population and states \eqn{0, \ldots, K}):
#'   \itemize{
#'     \item M/M/c/K queue, arrivals at rate \eqn{\lambda} and \eqn{c}
#'       servers of rate \eqn{\mu}: `lambda = rep(lambda, K)`,
#'       `mu = pmin(1:K, c) * mu`;
#'     \item finite source (machine repair) model, \eqn{K} machines failing
#'       at rate \eqn{\lambda} each and \eqn{c} repairers:
#'       `lambda = (K:1) * lambda`, `mu = pmin(1:K, c) * mu`;
#'     \item M/M/\eqn{\infty} queue truncated at \eqn{K}:
#'       `lambda = rep(lambda, K)`, `mu = (1:K) * mu`.
#'   }
#'
#' @return A [`ctmc`][ctmc-class] object on \eqn{n} states, stored by rows.
#'
#' @references Kulkarni, V. G. (2011). Introduction to Modeling and Analysis
#'   of Stochastic Systems, 2nd ed. Springer. Chapter 7.
#'
#'   Gross, D., Shortle, J. F., Thompson, J. M. and Harris, C. M. (2008).
#'   Fundamentals of Queueing Theory, 4th ed. Wiley.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @seealso [birthDeath()] for the discrete time version, [steadyStates()],
#'   [ctmc-class]
#'
#' @examples
#' # M/M/3/10 queue: arrivals at rate 2, three servers of rate 1
#' queue <- birthDeathCTMC(lambda = rep(2, 10), mu = pmin(1:10, 3) * 1)
#' pi <- steadyStates(queue)
#' pi
#' # mean number in the system and probability that an arrival is lost
#' sum(pi * 0:10)
#' pi[, "10"]
#'
#' # Five machines failing at rate 0.1 each, two repairers of rate 0.5
#' repair <- birthDeathCTMC(lambda = (5:1) * 0.1, mu = pmin(1:5, 2) * 0.5)
#' steadyStates(repair)
#' @export
birthDeathCTMC <- function(lambda, mu, states = NULL, name = "Birth-death CTMC") {
  if (!is.numeric(lambda) || length(lambda) < 1L || anyNA(lambda) ||
      any(!is.finite(lambda)) || any(lambda < 0)) {
    stop("lambda must be a non-empty numeric vector of finite non-negative rates.")
  }
  if (!is.numeric(mu) || length(mu) != length(lambda) || anyNA(mu) ||
      any(!is.finite(mu)) || any(mu < 0)) {
    stop("mu must be a numeric vector of finite non-negative rates, the same length as lambda.")
  }
  n <- length(lambda) + 1L
  if (is.null(states)) {
    states <- as.character(seq_len(n) - 1L)
  } else if (!is.character(states) || length(states) != n || anyNA(states) ||
             anyDuplicated(states)) {
    stop("states, if supplied, must be a character vector of ", n,
         " unique, non-missing names.")
  }
  if (!is.character(name) || length(name) != 1L) {
    stop("name must be a single character string.")
  }

  # Tridiagonal generator: births above the diagonal, deaths below, rows summing to zero.
  Q <- matrix(0, n, n, dimnames = list(states, states))
  Q[cbind(1:(n - 1), 2:n)] <- lambda
  Q[cbind(2:n, 1:(n - 1))] <- mu
  diag(Q) <- -rowSums(Q)

  new("ctmc", states = states, byrow = TRUE, generator = Q, name = name)
}

#' Build a bounded random walk (discrete time queue, inventory or dam)
#'
#' Constructs the [`markovchain`][markovchain-class] of a random walk on the
#' integers `lower, ..., upper` with independent, identically distributed
#' integer increments, held at the boundaries:
#' \deqn{X_{n+1} = \min\{u, \max\{l, X_n + \xi_{n+1}\}\}.}{X[n+1] = min(u, max(l, X[n] + xi[n+1])).}
#' This is the chain of a discrete time queue with a finite buffer (arrivals
#' minus departures in a period), of an inventory with a capacity and lost
#' sales, or of a finite dam (Moran's model): the Lindley recursion with two
#' barriers.
#'
#' @param increments The distribution of the increment \eqn{\xi}, in one of
#'   two forms:
#'   \itemize{
#'     \item a numeric vector of probabilities whose names are the integer
#'       increments, for an increment with finite support (for example
#'       `c("-1" = 0.3, "0" = 0.2, "1" = 0.5)`);
#'     \item a function returning the distribution function
#'       \eqn{F(k) = P(\xi \le k)} at integer `k` (vectorized), for any
#'       distribution, of finite support or not; for instance
#'       `function(k) ppois(k + 1, 2)` for a Poisson(2) number of arrivals
#'       minus one departure.
#'   }
#' @param lower,upper The integer boundaries \eqn{l < u}.
#' @param states An optional character vector of the `upper - lower + 1`
#'   unique state names. Defaults to `as.character(lower:upper)`.
#' @param name Name of the chain.
#'
#' @details From state \eqn{x}, the walk moves to \eqn{x + k} with
#'   probability \eqn{P(\xi = k)} when \eqn{l < x + k < u}; all the
#'   probability of \eqn{x + \xi \le l} goes to \eqn{l} and all that of
#'   \eqn{x + \xi \ge u} to \eqn{u}. Only the increments between
#'   \eqn{-(u - l)} and \eqn{u - l} matter, the two tails being always held
#'   at a boundary, so with a distribution function the transition matrix is
#'   exact for distributions of infinite support; with a vector, the
#'   probabilities must sum to 1.
#'
#' @return A row-stochastic [`markovchain`][markovchain-class] object on
#'   `upper - lower + 1` states.
#'
#' @references Moran, P. A. P. (1954). A probability theory of dams and
#'   storage systems. Australian Journal of Applied Science 5, 116-124.
#'
#'   Feller, W. (1968). An Introduction to Probability Theory and Its
#'   Applications, Vol. 1, 3rd ed. Wiley. Chapter XIV.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @seealso [birthDeath()], [gamblersRuin()], [toBoundedChain()]
#'
#' @examples
#' # Simple random walk on 0..4 held at the boundaries
#' boundedRandomWalk(c("-1" = 0.4, "0" = 0.2, "1" = 0.4), lower = 0, upper = 4)
#'
#' # Discrete time queue with buffer 5: a Poisson(3) number of arrivals per
#' # period, and one departure with probability 0.3 (an arrival may be served
#' # in the period it arrives); the increment is arrivals minus departures.
#' p <- 0.3
#' queue <- boundedRandomWalk(function(k) (1 - p) * ppois(k, 3) + p * ppois(k + 1, 3),
#'                            lower = 0, upper = 5)
#' steadyStates(queue)
#' @export
# boundedRandomWalk(): X' = min(upper, max(lower, X + xi)). The probabilities of the increments
# between -d and d (d = upper - lower) are computed, with all the mass of xi <= -d put on -d and
# that of xi >= d on d (from any state those increments end at a boundary); then row x takes
# m[y - x] for the interior states y and the tails of m for the two boundaries.
boundedRandomWalk <- function(increments, lower = 0, upper, states = NULL,
                              name = "Bounded random walk") {
  if (missing(upper)) {
    stop("upper must be given.")
  }
  isInt <- function(x) is.numeric(x) && length(x) == 1 && !is.na(x) && is.finite(x) && x == round(x)
  if (!isInt(lower) || !isInt(upper) || upper <= lower) {
    stop("lower and upper must be integers with lower < upper.")
  }
  d <- as.integer(upper - lower)
  n <- d + 1L
  ks <- -d:d

  if (is.function(increments)) {
    F <- increments(c(ks, -d - 1))
    if (!is.numeric(F) || length(F) != length(ks) + 1 || anyNA(F) ||
        any(F < -sqrt(.Machine$double.eps)) || any(F > 1 + sqrt(.Machine$double.eps)) ||
        any(diff(F[seq_along(ks)]) < -sqrt(.Machine$double.eps))) {
      stop("increments, as a function, must return the values of a distribution function.")
    }
    Fk <- F[seq_along(ks)]
    m <- diff(c(F[length(F)], Fk))   # P(xi = k), -d < k < d (first one corrected below)
    m[1] <- Fk[1]                     # P(xi <= -d)
    m[length(m)] <- 1 - Fk[length(Fk) - 1]  # P(xi >= d)
  } else {
    k <- suppressWarnings(as.numeric(names(increments)))
    if (!is.numeric(increments) || length(increments) == 0 || is.null(names(increments)) ||
        anyNA(k) || any(k != round(k)) || anyDuplicated(k) || anyNA(increments) ||
        any(increments < -sqrt(.Machine$double.eps)) ||
        abs(sum(increments) - 1) > sqrt(.Machine$double.eps)) {
      stop("increments, as a vector, must be probabilities summing to 1 named by distinct integer increments.")
    }
    k <- pmin(pmax(k, -d), d)       # tails are held at a boundary from any state
    m <- vapply(ks, function(kk) sum(increments[k == kk]), numeric(1))
  }
  m <- pmax(m, 0)

  if (is.null(states)) {
    states <- as.character(lower:upper)
  } else if (!is.character(states) || length(states) != n || anyNA(states) ||
             anyDuplicated(states)) {
    stop("states, if supplied, must be a character vector of ", n,
         " unique, non-missing names.")
  }
  if (!is.character(name) || length(name) != 1L) {
    stop("name must be a single character string.")
  }

  # mass(k) = P(xi = k) for k in -d..d, with the tails lumped at -d and d.
  mass <- function(k) m[k + d + 1L]
  P <- matrix(0, n, n, dimnames = list(states, states))
  for (x in 0:d) {
    if (d > 1) {
      y <- 1:(d - 1)
      P[x + 1L, y + 1L] <- mass(y - x)
    }
    P[x + 1L, 1L] <- sum(mass(-d:(-x)))      # x + xi <= lower
    P[x + 1L, n] <- sum(mass((d - x):d))     # x + xi >= upper
  }
  P <- P / rowSums(P)   # removes rounding error only: the rows already sum to 1

  new("markovchain", states = states, byrow = TRUE, transitionMatrix = P, name = name)
}

#' Build a binomial thinning chain (INAR(1), discrete time infinite server queue)
#'
#' Constructs the [`markovchain`][markovchain-class] of a population observed
#' at the end of each period in which each member stays, independently, with
#' probability `survival`, and then new members arrive, up to a capacity:
#' \deqn{X_{n+1} = \min\{u, \mathrm{Bin}(X_n, \alpha) + A_{n+1}\},}{X[n+1] = min(u, Bin(X[n], alpha) + A[n+1]),}
#' with \eqn{\alpha} the survival probability and \eqn{A_{n+1}} independent,
#' identically distributed arrivals; the arrivals that do not fit are lost.
#' Examples are passengers occupying the seats of a bus between stations,
#' customers in a discrete time system with unlimited servers, or a
#' perishable stock. Without the capacity this is the first order integer
#' autoregressive model INAR(1) of Al-Osh and Alzaid (1987).
#'
#' @param survival The probability \eqn{\alpha} that each member stays from
#'   one period to the next, a number in \eqn{[0, 1]}.
#' @param arrivals The distribution of the number of arrivals in a period, in
#'   one of two forms: a numeric vector of probabilities named by the
#'   non-negative integer numbers of arrivals (for example
#'   `c("0" = 0.5, "1" = 0.3, "2" = 0.2)`), or a function returning its
#'   distribution function \eqn{F(k) = P(A \le k)} at integer `k`
#'   (vectorized), such as `function(k) ppois(k, 2)`, exact for
#'   distributions of infinite support.
#' @param upper The capacity \eqn{u}, a positive integer: the states are
#'   \eqn{0, 1, \ldots, u}.
#' @param states An optional character vector of the `upper + 1` unique state
#'   names. Defaults to `as.character(0:upper)`.
#' @param name Name of the chain.
#'
#' @details The members leave before the new ones arrive, so an arrival stays
#'   at least until the end of its period. The transition probabilities are
#'   \deqn{P_{ij} = \sum_{b=0}^{\min(i, j)} \binom{i}{b} \alpha^b (1-\alpha)^{i-b} P(A = j - b), \quad j < u,}{P[i, j] = sum_b dbinom(b, i, alpha) P(A = j - b), j < u,}
#'   and \eqn{P_{iu} = \sum_{b=0}^{i} \binom{i}{b} \alpha^b (1-\alpha)^{i-b} P(A \ge u - b)}.
#'
#'   With Poisson(\eqn{\mu}) arrivals and no capacity, the stationary
#'   distribution is Poisson(\eqn{\mu / (1 - \alpha)}); a large `upper`
#'   approximates it.
#'
#' @return A row-stochastic [`markovchain`][markovchain-class] object on
#'   `upper + 1` states.
#'
#' @references Al-Osh, M. A. and Alzaid, A. A. (1987). First-order
#'   integer-valued autoregressive (INAR(1)) process. Journal of Time Series
#'   Analysis 8(3), 261-275.
#'
#'   McKenzie, E. (1985). Some simple models for discrete variate time
#'   series. Water Resources Bulletin 21(4), 645-650.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @seealso [birthDeath()], [gamblersRuin()]
#' @importFrom stats dbinom
#'
#' @examples
#' # Two preferential seats in a bus: each occupant gets off at a station with
#' # probability 0.4, and passengers who need them arrive at the station at
#' # rate 0.2 a minute, a bus passing every 3 minutes (those who find the
#' # seats taken take another bus).
#' seats <- thinningChain(survival = 1 - 0.4, arrivals = function(k) ppois(k, 3 * 0.2),
#'                        upper = 2)
#' seats
#' steadyStates(seats)
#' @export
# thinningChain(): X' = min(upper, Bin(X, survival) + A). For each state i the binomial law of the
# members who stay is convolved with the law of the arrivals; all the mass at or above `upper` is
# put on `upper` (computed from the tail P(A >= upper - b), not as one minus the rest).
thinningChain <- function(survival, arrivals, upper, states = NULL,
                          name = "Binomial thinning chain") {
  if (!is.numeric(survival) || length(survival) != 1 || is.na(survival) ||
      survival < 0 || survival > 1) {
    stop("survival must be a probability.")
  }
  if (missing(upper) || !is.numeric(upper) || length(upper) != 1 || is.na(upper) ||
      !is.finite(upper) || upper < 1 || upper != round(upper)) {
    stop("upper must be a positive integer.")
  }
  u <- as.integer(upper)
  eps <- sqrt(.Machine$double.eps)

  # pa[k + 1] = P(A = k) for k = 0..u-1, and tail[k + 1] = P(A >= k) for k = 0..u.
  if (is.function(arrivals)) {
    F <- arrivals(-1:u)
    if (!is.numeric(F) || length(F) != u + 2 || anyNA(F) || any(F < -eps) || any(F > 1 + eps) ||
        any(diff(F) < -eps) || abs(F[1]) > eps) {
      stop("arrivals, as a function, must return the values of the distribution function of a non-negative integer variable.")
    }
    F <- pmin(pmax(F, 0), 1)
    pa <- diff(F)[1:u]
    tail <- 1 - F[1:(u + 1)]
  } else {
    k <- suppressWarnings(as.numeric(names(arrivals)))
    if (!is.numeric(arrivals) || length(arrivals) == 0 || is.null(names(arrivals)) ||
        anyNA(k) || any(k != round(k)) || any(k < 0) || anyDuplicated(k) || anyNA(arrivals) ||
        any(arrivals < -eps) || abs(sum(arrivals) - 1) > eps) {
      stop("arrivals, as a vector, must be probabilities summing to 1 named by distinct non-negative integers.")
    }
    arrivals <- pmax(arrivals, 0)
    pa <- vapply(0:(u - 1), function(kk) sum(arrivals[k == kk]), numeric(1))
    tail <- vapply(0:u, function(kk) sum(arrivals[k >= kk]), numeric(1))
  }

  if (is.null(states)) {
    states <- as.character(0:u)
  } else if (!is.character(states) || length(states) != u + 1 || anyNA(states) ||
             anyDuplicated(states)) {
    stop("states, if supplied, must be a character vector of ", u + 1,
         " unique, non-missing names.")
  }
  if (!is.character(name) || length(name) != 1L) {
    stop("name must be a single character string.")
  }

  P <- matrix(0, u + 1, u + 1, dimnames = list(states, states))
  # Each additional individual contributes one Bernoulli trial.
  # Once at the cap, both outcomes stay there. Keep the tail explicit
  # to retain small overflow probabilities without subtracting from one.
  P[1L, ] <- c(pa, tail[u + 1L])
  left <- seq_len(u)
  for (i in left) {
    prev <- P[i, ]
    P[i + 1L, ] <- (1 - survival) * prev +
      survival * c(0, prev[left])
    P[i + 1L, u + 1L] <- prev[u + 1L] + survival * prev[u]
  }
  P <- P / rowSums(P)   # removes rounding error only

  new("markovchain", states = states, byrow = TRUE, transitionMatrix = P, name = name)
}

#' Build the embedded Markov chain of an M/G/1/K or GI/M/1/K queue
#'
#' @description Constructs the [`markovchain`][markovchain-class] embedded in
#'   a single server queue with capacity \eqn{K} (customers in the system,
#'   including the one in service; arrivals that find it full are lost):
#'   \describe{
#'     \item{M/G/1/K}{Poisson arrivals at rate `rate` and general service
#'       times, observed just after each departure. The state is the number
#'       of customers left behind, \eqn{0, \ldots, K - 1}.}
#'     \item{GI/M/1/K}{General interarrival times and exponential service at
#'       rate `rate`, observed just before each arrival. The state is the
#'       number of customers the arrival finds, \eqn{0, \ldots, K}.}
#'   }
#'
#' @param type `"M/G/1"` (default) or `"GI/M/1"`.
#' @param rate The rate of the exponential side: the arrival rate
#'   \eqn{\lambda} for `"M/G/1"`, the service rate \eqn{\mu} for `"GI/M/1"`.
#' @param distribution The distribution of the general times (service times
#'   for `"M/G/1"`, interarrival times for `"GI/M/1"`), in one of three
#'   forms: a positive number, for deterministic times; a numeric vector of
#'   probabilities named by the possible times (for example
#'   `c("1" = 0.5, "3" = 0.5)`), for a discrete distribution; or a function
#'   returning the density at `t` (vectorized), for a continuous distribution
#'   on \eqn{(0, \infty)}, such as `function(t) dgamma(t, 2, 4)`.
#' @param capacity The capacity \eqn{K}, a positive integer.
#' @param states An optional character vector of state names. Defaults to the
#'   numbers of customers.
#' @param name Name of the chain.
#'
#' @details The probability of \eqn{k} Poisson events (arrivals in an M/G/1
#'   queue, potential service completions in a GI/M/1 queue) during one
#'   general time \eqn{T} is
#'   \deqn{w_k = E\left[ e^{-\nu T} (\nu T)^k / k! \right],}{w_k = E[ exp(-nu T) (nu T)^k / k! ],}
#'   with \eqn{\nu} = `rate`, computed exactly for deterministic and discrete
#'   times and with [stats::integrate()] for densities.
#'
#'   In the M/G/1/K chain, from \eqn{i \ge 1} the next departure leaves
#'   \eqn{\min(i - 1 + A, K - 1)} customers, \eqn{A} being the arrivals
#'   during the service, and from 0 it leaves \eqn{\min(A, K - 1)}. In the
#'   GI/M/1/K chain, an arrival that finds \eqn{i} customers leaves
#'   \eqn{n = \min(i + 1, K)}, and the next one finds \eqn{n} minus the
#'   services completed in between, at most \eqn{n}. The last column (the
#'   full system), respectively the first (the empty system), is computed
#'   as one minus the rest of the row, so the rows sum to 1 exactly and the
#'   error of the integration only affects the other entries.
#'
#' @return A row-stochastic [`markovchain`][markovchain-class] object, on
#'   `capacity` states for `"M/G/1"` and `capacity + 1` states for
#'   `"GI/M/1"`.
#'
#' @references Kulkarni, V. G. (2011). Introduction to Modeling and Analysis
#'   of Stochastic Systems, 2nd ed. Springer. Section 7.6.
#'
#'   Gross, D., Shortle, J. F., Thompson, J. M. and Harris, C. M. (2008).
#'   Fundamentals of Queueing Theory, 4th ed. Wiley. Chapter 6.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @seealso [birthDeathCTMC()] for the M/M/1/K queue in continuous time,
#'   [steadyStates()].
#'
#' @examples
#' # M/D/1/5: arrivals at rate 0.8 an hour, services of exactly 1 hour
#' md1 <- embeddedQueueChain("M/G/1", rate = 0.8, distribution = 1, capacity = 5)
#' md1
#' steadyStates(md1)
#'
#' # M/G/1/10 with Erlang-2 service times of mean 1/2 hour
#' mg1 <- embeddedQueueChain("M/G/1", rate = 1.5,
#'                           distribution = function(t) dgamma(t, shape = 2, rate = 4),
#'                           capacity = 10)
#'
#' # GI/M/1/4: interarrival times of 1 or 3 minutes, services at rate 0.6
#' gim1 <- embeddedQueueChain("GI/M/1", rate = 0.6,
#'                            distribution = c("1" = 0.5, "3" = 0.5), capacity = 4)
#' steadyStates(gim1)
#' @export
# embeddedQueueChain(): w[k + 1] = P(k Poisson events during a general time), k = 0..m-1, then the
# rows of the embedded chain are shifts of w; the column of the full (M/G/1) or empty (GI/M/1) system
# takes the rest of the probability of the row.
embeddedQueueChain <- function(type = c("M/G/1", "GI/M/1"), rate, distribution, capacity,
                               states = NULL, name = NULL) {
  type <- match.arg(type)
  if (missing(rate) || !is.numeric(rate) || length(rate) != 1 || is.na(rate) ||
      !is.finite(rate) || rate <= 0) {
    stop("rate must be a positive number.")
  }
  if (missing(capacity) || !is.numeric(capacity) || length(capacity) != 1 || is.na(capacity) ||
      !is.finite(capacity) || capacity < 1 || capacity != round(capacity)) {
    stop("capacity must be a positive integer.")
  }
  K <- as.integer(capacity)
  if (missing(distribution)) {
    stop("distribution must be given.")
  }
  # number of Poisson-count probabilities needed
  m <- if (type == "M/G/1") K else K + 1L

  if (is.function(distribution)) {
    total <- stats::integrate(distribution, 0, Inf, rel.tol = 1e-10)$value
    if (!is.finite(total) || abs(total - 1) > 1e-6) {
      stop("distribution, as a function, must be a density on (0, Inf) (it integrates to ",
           format(total, digits = 6), ").")
    }
    w <- vapply(0:(m - 1), function(k) {
      stats::integrate(function(t) stats::dpois(k, rate * t) * distribution(t),
                       0, Inf, rel.tol = 1e-10)$value
    }, numeric(1))
  } else if (is.numeric(distribution) && is.null(names(distribution)) &&
             length(distribution) == 1) {
    if (is.na(distribution) || !is.finite(distribution) || distribution <= 0) {
      stop("distribution, as a number, must be a positive time.")
    }
    w <- stats::dpois(0:(m - 1), rate * distribution)
  } else {
    tt <- suppressWarnings(as.numeric(names(distribution)))
    if (!is.numeric(distribution) || is.null(names(distribution)) || anyNA(tt) ||
        any(!is.finite(tt)) || any(tt < 0) || anyDuplicated(tt) || anyNA(distribution) ||
        any(distribution < 0) || abs(sum(distribution) - 1) > sqrt(.Machine$double.eps)) {
      stop("distribution must be a positive number, probabilities summing to 1 named by ",
           "distinct non-negative times, or a density function.")
    }
    w <- vapply(0:(m - 1), function(k) sum(distribution * stats::dpois(k, rate * tt)),
                numeric(1))
  }
  w <- pmax(w, 0)

  n <- if (type == "M/G/1") K else K + 1L
  if (is.null(states)) {
    states <- as.character(0:(n - 1))
  } else if (!is.character(states) || length(states) != n || anyNA(states) ||
             anyDuplicated(states)) {
    stop("states, if supplied, must be a character vector of ", n,
         " unique, non-missing names.")
  }
  if (is.null(name)) {
    name <- paste0(type, "/", K, " embedded chain")
  } else if (!is.character(name) || length(name) != 1L) {
    stop("name must be a single character string.")
  }

  P <- matrix(0, n, n, dimnames = list(states, states))
  if (type == "M/G/1") {
    # leaving i: min(max(i, 1) - 1 + A, K - 1) customers
    for (i in 0:(n - 1)) {
      base <- max(i, 1) - 1
      if (n > 1) {
        P[i + 1, (base + 1):(n - 1)] <- w[seq_len(n - 1 - base)]
      }
      P[i + 1, n] <- max(0, 1 - sum(P[i + 1, ]))
    }
  } else {
    # finding i: the arrival leaves s = min(i + 1, K); the next one finds s - min(D, s)
    for (i in 0:(n - 1)) {
      s <- min(i + 1L, K)
      P[i + 1, 1L + seq_len(s)] <- w[s:1L]
      P[i + 1, 1] <- max(0, 1 - sum(P[i + 1, ]))
    }
  }
  P <- P / rowSums(P)   # removes rounding error only

  new("markovchain", states = states, byrow = TRUE, transitionMatrix = P, name = name)
}

#' Build a gambler's ruin Markov chain
#'
#' Constructs the classic gambler's ruin chain: a gambler with a fortune
#' between \code{0} and \code{upperBound} wins each round (and gains one
#' unit) with probability \code{prob}, otherwise loses one unit; play stops
#' as soon as the fortune reaches \code{0} (ruin) or \code{upperBound}
#' (the gambler's target).
#'
#' @param upperBound A single positive integer: the fortune at which the
#'   gambler stops (having won). The chain has \code{upperBound + 1} states,
#'   \eqn{0,1,\ldots,\code{upperBound}}.
#' @param prob A single number in \eqn{[0,1]}: the probability of winning
#'   an individual round (moving up by one unit) while the fortune is
#'   strictly between \code{0} and \code{upperBound}.
#' @param states An optional character vector of \code{upperBound + 1}
#'   state names, in increasing order of fortune. Defaults to
#'   \code{as.character(0:upperBound)}.
#'
#' @return A new, row-stochastic \code{markovchain} object with
#'   \code{upperBound + 1} states. States \code{"0"} and
#'   \code{as.character(upperBound)} are absorbing; every interior state
#'   \eqn{i} has \eqn{P_{i,i+1}=\code{prob}} and \eqn{P_{i,i-1}=1-\code{prob}}.
#'
#' @details
#' This is the special case of \code{\link{birthDeath}} with constant birth
#' probability \code{prob} and constant death probability \code{1-prob} at
#' every interior state, together forced to be \emph{absorbing} rather than
#' merely reflecting at the two ends -- which is why it is provided as its
#' own constructor rather than expressed purely in terms of
#' \code{birthDeath()}, which cannot produce absorbing boundaries by itself
#' (see \code{\link{toBoundedChain}} for turning any chain's ends
#' absorbing or reflecting after construction).
#'
#' With \code{prob != 0.5}, the classical ruin probability of reaching
#' \code{0} before \code{upperBound}, starting from fortune \eqn{i}, is
#' \deqn{P(\text{ruin}\mid X_0=i) =
#'   \frac{\left(\frac{1-\code{prob}}{\code{prob}}\right)^{i} -
#'         \left(\frac{1-\code{prob}}{\code{prob}}\right)^{\code{upperBound}}}
#'        {1-\left(\frac{1-\code{prob}}{\code{prob}}\right)^{\code{upperBound}}},}
#' and \eqn{i/\code{upperBound}} when \code{prob = 0.5}; this is a standard
#' textbook result (see Norris (1998), Section 1.3) and is not itself
#' computed by this function, but can be read off from
#' \code{\link{absorptionProbabilities}} applied to the returned chain.
#'
#' @references
#' Norris, J. R. (1998). \emph{Markov Chains}. Cambridge University Press.
#'
#' @seealso \code{\link{birthDeath}}, \code{\link{absorptionProbabilities}},
#'   \code{\link{toBoundedChain}}
#'
#' @examples
#' ruin <- gamblersRuin(upperBound = 5, prob = 0.4)
#' ruin
#' absorbingStates(ruin)
#'
#' @export
# gamblersRuin(): a player with capital 0..upperBound wins 1 with probability `prob`, loses 1
# otherwise; capital 0 and capital upperBound are absorbing (ruin and goal).
gamblersRuin <- function(upperBound, prob, states = NULL) {
  if (length(upperBound) != 1L || !is.numeric(upperBound) ||
      is.na(upperBound) || upperBound != as.integer(upperBound) ||
      upperBound < 2L) {
    stop("upperBound must be a single integer of at least 2.")
  }
  upperBound <- as.integer(upperBound)
  if (length(prob) != 1L || !is.numeric(prob) || is.na(prob) ||
      prob < 0 || prob > 1) {
    stop("prob must be a single number in [0, 1].")
  }

  n <- upperBound + 1L
  if (!is.null(states)) {
    if (!is.character(states) || length(states) != n || anyNA(states) ||
        anyDuplicated(states)) {
      stop("states, if supplied, must be a character vector of ", n,
           " unique, non-missing names.")
    }
  } else {
    states <- as.character(0:upperBound)
  }

  # States 0 and upperBound are absorbing (probability 1 of staying); every interior state moves
  # up with probability prob and down with probability 1 - prob.
  P <- matrix(0, n, n, dimnames = list(states, states))
  P[1, 1] <- 1
  P[n, n] <- 1
  if (n > 2L) {
    for (i in 2:(n - 1L)) {
      P[i, i - 1L] <- 1 - prob
      P[i, i + 1L] <- prob
    }
  }

  new("markovchain", states = states, byrow = TRUE, transitionMatrix = P,
      name = paste0("Gambler's Ruin (upperBound = ", upperBound, ")"))
}

#' Build an Ehrenfest urn model Markov chain
#'
#' Constructs the Ehrenfest diffusion model: \code{balls} balls are split
#' between two urns, A and B; at each step, one of the \code{balls} balls is
#' chosen uniformly at random and moved to the other urn. The chain tracks
#' the number of balls in urn A.
#'
#' @param balls A single positive integer, the total number of balls. The
#'   chain has \code{balls + 1} states, \eqn{0,1,\ldots,\code{balls}}
#'   (the possible counts of balls in urn A).
#' @param states An optional character vector of \code{balls + 1} state
#'   names, in increasing order of ball count. Defaults to
#'   \code{as.character(0:balls)}.
#'
#' @return A new, row-stochastic \code{markovchain} object with
#'   \code{balls + 1} states. From state \eqn{i} (\eqn{0<i<\code{balls}}),
#'   \deqn{P_{i,i-1} = i/\code{balls}, \qquad P_{i,i+1} = 1 - i/\code{balls},}
#'   the probability that the ball moved was one of the \eqn{i} currently in
#'   urn A (decreasing A's count) versus one of the \eqn{\code{balls}-i}
#'   currently in urn B (increasing it). States \eqn{0} and \code{balls}
#'   (all balls in one urn) are \emph{reflecting}: the next ball moved must
#'   come from the only non-empty urn, so \eqn{P_{0,1}=P_{\code{balls},
#'   \code{balls}-1}=1} exactly.
#'
#' @details
#' The Ehrenfest model is the classical example of a chain whose
#' equilibrium behaviour matches thermodynamic intuition despite every
#' individual transition being fully reversible: its stationary
#' distribution is \eqn{\mathrm{Binomial}(\code{balls}, 1/2)} (each ball is,
#' at equilibrium, independently in urn A or B with probability \eqn{1/2}),
#' sharply concentrated around \eqn{\code{balls}/2} for large
#' \code{balls} even though the chain only ever moves one ball at a time
#' and is reflecting, not absorbing, at the boundaries. It is irreducible
#' and reversible for every \code{balls}, but periodic with period \eqn{2}
#' (the parity of the ball count in urn A alternates every step): pass the
#' result through \code{\link{lazyChain}} first if an aperiodic chain is
#' needed, e.g. for \code{\link{mixingTime}}.
#'
#' @references
#' Ehrenfest, P. and Ehrenfest, T. (1907). Uber zwei bekannte Einwande gegen
#' das Boltzmannsche H-Theorem. \emph{Physikalische Zeitschrift}, 8,
#' 311-314.
#'
#' @seealso \code{\link{birthDeath}}, \code{\link{lazyChain}}
#'
#' @examples
#' ehrenfest <- urnModel(balls = 4)
#' ehrenfest
#' steadyStates(ehrenfest) # approximately Binomial(4, 0.5): 1/16 6/16 ...
#' dbinom(0:4, 4, 0.5)
#'
#' @export
# urnModel(): the Ehrenfest urn. `balls` balls are distributed between two urns; at each step
# one ball chosen at random changes urn. The state is the number of balls in urn A.
urnModel <- function(balls, states = NULL) {
  if (length(balls) != 1L || !is.numeric(balls) || is.na(balls) ||
      balls != as.integer(balls) || balls < 1L) {
    stop("balls must be a single positive integer.")
  }
  balls <- as.integer(balls)

  n <- balls + 1L
  if (!is.null(states)) {
    if (!is.character(states) || length(states) != n || anyNA(states) ||
        anyDuplicated(states)) {
      stop("states, if supplied, must be a character vector of ", n,
           " unique, non-missing names.")
    }
  } else {
    states <- as.character(0:balls)
  }

  # From state k (balls in A): with probability k/balls a ball leaves A (k - 1);
  # otherwise a ball from B enters (k + 1).
  P <- matrix(0, n, n, dimnames = list(states, states))
  P[1, 2] <- 1
  P[n, n - 1L] <- 1
  if (n > 2L) {
    for (i in 2:(n - 1L)) {
      k <- i - 1L # ball count in urn A at this state (0-indexed)
      P[i, i - 1L] <- k / balls
      P[i, i + 1L] <- 1 - (k / balls)
    }
  }

  new("markovchain", states = states, byrow = TRUE, transitionMatrix = P,
      name = paste0("Ehrenfest Urn Model (balls = ", balls, ")"))
}

# Both Tauchen and Rouwenhorst approximate a continuous AR(1) process
#  y_t = (1 - rho) alpha + rho y_{t-1} + eps_t  by a finite Markov chain, used in economics.
# Shared argument checking for tauchen() and rouwenhorst(): both discretize
# the same AR(1) process y_t = (1-rho)*alpha + rho*y_{t-1} + eps_t.
.checkAR1Args <- function(alpha, sigma, rho, size) {
  if (length(alpha) != 1L || !is.numeric(alpha) || !is.finite(alpha)) {
    stop("alpha must be a single finite number.")
  }
  if (length(sigma) != 1L || !is.numeric(sigma) || !is.finite(sigma) || sigma <= 0) {
    stop("sigma must be a single finite positive number.")
  }
  if (length(rho) != 1L || !is.numeric(rho) || !is.finite(rho) ||
      rho <= -1 || rho >= 1) {
    stop("rho must be a single finite number in (-1, 1).")
  }
  if (length(size) != 1L || !is.numeric(size) || is.na(size) ||
      size != as.integer(size) || size < 2L) {
    stop("size must be a single integer of at least 2.")
  }
  invisible(NULL)
}

#' Discretize an AR(1) process into a Markov chain (Tauchen's method)
#'
#' Approximates the stationary first-order autoregressive process
#' \deqn{y_t = (1-\rho)\alpha + \rho y_{t-1} + \varepsilon_t, \qquad
#'   \varepsilon_t \overset{\mathrm{iid}}{\sim} \mathcal N(0,\sigma^2)}
#' by a finite-state Markov chain on an evenly spaced grid, following
#' Tauchen (1986).
#'
#' @param alpha A single finite number: the unconditional mean of the
#'   process.
#' @param sigma A single finite positive number: the standard deviation of
#'   the innovation \eqn{\varepsilon_t}.
#' @param rho A single number in \eqn{(-1,1)}: the autocorrelation
#'   (persistence) of the process.
#' @param size A single integer of at least \code{2}: the number of grid
#'   points (states) of the discretized chain.
#' @param k A single positive number, the half-width of the grid in units
#'   of the process's unconditional standard deviation
#'   \eqn{\sigma_y=\sigma/\sqrt{1-\rho^2}}. The default, \code{3}, follows
#'   Tauchen (1986)'s own recommendation and covers the great majority of
#'   the stationary distribution's mass for typical \code{rho}.
#'
#' @return A named list with two elements:
#'   \describe{
#'     \item{\code{chain}}{The discretized \code{markovchain} object, with
#'       state names equal to the grid values of \eqn{y} formatted to 4
#'       significant digits.}
#'     \item{\code{states}}{The numeric grid of \eqn{y}-values themselves,
#'       in the same order as \code{chain}'s states. Returning the actual
#'       levels alongside the chain, rather than only generic state labels
#'       \code{"1"}, \code{"2"}, \ldots, is deliberate: the whole point of
#'       discretizing an AR(1) process is usually to do further numeric
#'       work with the levels (e.g. plugging them into a pricing formula),
#'       and re-deriving the grid from \code{alpha}, \code{sigma}, \code{rho}
#'       and \code{k} a second time by hand is both extra work and a place
#'       for an off-by-one or rounding mismatch to creep in.}
#'   }
#'
#' @details
#' The grid is \eqn{n=\code{size}} evenly spaced points
#' \eqn{y_1<\cdots<y_n} spanning
#' \eqn{[\alpha-k\sigma_y,\ \alpha+k\sigma_y]}, with half-spacing
#' \eqn{w=(y_n-y_1)/(2(n-1))}. Writing \eqn{\Phi} for the standard normal
#' CDF, the transition probabilities from grid point \eqn{y_i} are
#' \deqn{P_{i1} = \Phi\!\left(\frac{y_1-(1-\rho)\alpha-\rho y_i+w}{\sigma}\right),}
#' \deqn{P_{in} = 1-\Phi\!\left(\frac{y_n-(1-\rho)\alpha-\rho y_i-w}{\sigma}\right),}
#' \deqn{P_{ij} = \Phi\!\left(\frac{y_j-(1-\rho)\alpha-\rho y_i+w}{\sigma}\right) -
#'   \Phi\!\left(\frac{y_j-(1-\rho)\alpha-\rho y_i-w}{\sigma}\right),
#'   \quad 1<j<n,}
#' i.e. the probability that \eqn{y_t} (a normal draw centred at the AR(1)
#' conditional mean) lands in the half-open bin around \eqn{y_j}, with the
#' two end bins extended to \eqn{\pm\infty} so that rows sum to exactly
#' \eqn{1}.
#'
#' Tauchen's method is simple and fast (\eqn{O(n^2)} normal CDF
#' evaluations) but the grid width is fixed by \code{k} regardless of
#' \code{size}: for a coarse grid (small \code{size}) it under-resolves the
#' bulk of the distribution, and for \code{rho} close to \eqn{\pm1} the true
#' unconditional variance is large and sensitive to \code{k}. See
#' \code{\link{rouwenhorst}} for an alternative that tends to match the
#' persistence of near-unit-root processes more accurately and needs no
#' arbitrary grid-width parameter.
#'
#' @references
#' Tauchen, G. (1986). Finite state markov-chain approximations to
#' univariate and vector autoregressions. \emph{Economics Letters}, 20(2),
#' 177-181.
#'
#' @seealso \code{\link{rouwenhorst}}
#'
#' @examples
#' out <- tauchen(alpha = 0, sigma = 1, rho = 0.9, size = 5)
#' out$states
#' out$chain
#' # The chain's own stationary variance should be close to the AR(1)'s
#' # theoretical unconditional variance sigma^2 / (1 - rho^2).
#' pi <- as.numeric(steadyStates(out$chain))
#' sum(pi * (out$states - sum(pi * out$states))^2)
#' 1 / (1 - 0.9^2)
#'
#' @export
# tauchen(): discretises the AR(1) on a grid of `size` equally spaced points between
# alpha -/+ k standard deviations. P[i, j] = probability that the continuous process, started from
# grid point i, falls in the interval around grid point j (computed with the normal CDF pnorm).
tauchen <- function(alpha, sigma, rho, size, k = 3) {
  .checkAR1Args(alpha, sigma, rho, size)
  if (length(k) != 1L || !is.numeric(k) || !is.finite(k) || k <= 0) {
    stop("k must be a single finite positive number.")
  }
  n <- as.integer(size)

  # Standard deviation of the stationary distribution of the AR(1).
  yStd <- sigma / sqrt(1 - rho^2)
  yMax <- alpha + k * yStd
  yMin <- alpha - k * yStd
  y <- seq(yMin, yMax, length.out = n)
  w <- 0.5 * (yMax - yMin) / (n - 1)

  # Row i: conditional mean of the next value; the first and last cells collect the tails.
  P <- matrix(0, n, n)
  condMean <- (1 - rho) * alpha + rho * y # length n, one per row
  P[, 1] <- stats::pnorm((y[1] - condMean + w) / sigma)
  P[, n] <- 1 - stats::pnorm((y[n] - condMean - w) / sigma)
  if (n > 2L) {
    # Work by column to bound temporary storage at O(n).
    for (j in 2:(n - 1L)) {
      offset <- y[j] - condMean
      P[, j] <- stats::pnorm((offset + w) / sigma) -
        stats::pnorm((offset - w) / sigma)
    }
  }

  # Use the grid values as state names (rounded); fall back on 1..n if the names would be duplicated.
  states <- format(signif(y, 4))
  states <- trimws(states)
  if (anyDuplicated(states)) {
    states <- as.character(seq_len(n))
  }
  dimnames(P) <- list(states, states)

  list(
    chain = new("markovchain", states = states, byrow = TRUE,
                transitionMatrix = P,
                name = paste0("Tauchen AR(1) Approximation (rho = ", rho, ")")),
    states = stats::setNames(y, states)
  )
}

#' Discretize an AR(1) process into a Markov chain (Rouwenhorst's method)
#'
#' Approximates the stationary first-order autoregressive process
#' \deqn{y_t = (1-\rho)\alpha + \rho y_{t-1} + \varepsilon_t, \qquad
#'   \varepsilon_t \overset{\mathrm{iid}}{\sim} \mathcal N(0,\sigma^2)}
#' by a finite-state Markov chain, following Rouwenhorst (1995). Unlike
#' \code{\link{tauchen}}, no grid-width parameter is needed and the method
#' remains accurate for \code{rho} close to \eqn{\pm 1}.
#'
#' @param alpha A single finite number: the unconditional mean of the
#'   process.
#' @param sigma A single finite positive number: the standard deviation of
#'   the innovation \eqn{\varepsilon_t}.
#' @param rho A single number in \eqn{(-1,1)}: the autocorrelation
#'   (persistence) of the process.
#' @param size A single integer of at least \code{2}: the number of grid
#'   points (states) of the discretized chain.
#'
#' @return A named list with two elements, \code{chain} and \code{states},
#'   in the same form as returned by \code{\link{tauchen}}.
#'
#' @details
#' The grid is \eqn{n=\code{size}} evenly spaced points spanning
#' \eqn{[\alpha-\psi,\ \alpha+\psi]} with
#' \eqn{\psi=\sigma_y\sqrt{n-1}}, where
#' \eqn{\sigma_y=\sigma/\sqrt{1-\rho^2}} is the process's unconditional
#' standard deviation: this particular width (rather than a fixed multiple
#' of \eqn{\sigma_y} as in \code{\link{tauchen}}) is what the method needs
#' in order to match the AR(1)'s variance and first-order autocorrelation
#' exactly at every \code{size}, including for \code{rho} near \eqn{\pm1}.
#' The transition matrix is built recursively. Let
#' \eqn{\theta=(1+\rho)/2} and, for two states,
#' \deqn{\Theta_2 = \begin{pmatrix}\theta & 1-\theta\\ 1-\theta & \theta\end{pmatrix}.}
#' For \eqn{m} states (\eqn{2<m\le n}), form the \eqn{m\times m} matrix
#' \deqn{\Theta_m = \theta\begin{pmatrix}\Theta_{m-1} & 0\\ 0 & 0\end{pmatrix}
#'   + (1-\theta)\begin{pmatrix}0 & \Theta_{m-1}\\ 0 & 0\end{pmatrix}
#'   + (1-\theta)\begin{pmatrix}0 & 0\\ \Theta_{m-1} & 0\end{pmatrix}
#'   + \theta\begin{pmatrix}0 & 0\\ 0 & \Theta_{m-1}\end{pmatrix},}
#' then divide every interior row (all but the first and last) by \eqn{2}
#' to restore row-stochasticity, since those rows receive contributions
#' from two of the four corner blocks above.
#'
#' Rouwenhorst's method reproduces the AR(1)'s unconditional variance and
#' lag-1 autocorrelation \eqn{\rho} exactly, for every \code{size}
#' (Kopecky and Suen (2010) find it outperforms \code{\link{tauchen}} and
#' several other methods across the persistence range typically seen in
#' quarterly macroeconomic and actuarial time series, e.g. discretized
#' short-rate or inflation processes for reserving and ALM work).
#'
#' @references
#' Rouwenhorst, K. G. (1995). Asset pricing implications of equilibrium
#' business cycle models. In T. F. Cooley (Ed.), \emph{Frontiers of
#' Business Cycle Research}, 294-330. Princeton University Press.
#'
#' Kopecky, K. A. and Suen, R. M. H. (2010). Finite state Markov-chain
#' approximations to highly persistent processes. \emph{Review of Economic
#' Dynamics}, 13(3), 701-714.
#'
#' @seealso \code{\link{tauchen}}
#'
#' @examples
#' out <- rouwenhorst(alpha = 0, sigma = 1, rho = 0.9, size = 5)
#' out$states
#' pi <- as.numeric(steadyStates(out$chain))
#' sum(pi * (out$states - sum(pi * out$states))^2) # matches 1/(1-rho^2) closely
#' 1 / (1 - 0.9^2)
#'
#' @export
# rouwenhorst(): another discretisation of the AR(1), better than Tauchen when rho is close to 1.
# The matrix for n points is built recursively from the one for n - 1 points.
rouwenhorst <- function(alpha, sigma, rho, size) {
  .checkAR1Args(alpha, sigma, rho, size)
  n <- as.integer(size)
  theta <- (1 + rho) / 2

  # Recursive construction (Rouwenhorst, 1995): the m x m matrix is the sum of four copies of the
  # (m-1) x (m-1) one, placed in the four corners (top-left and bottom-right weighted by theta,
  # the other two by 1 - theta); interior rows are halved because they were counted twice.
  buildTheta <- function(m) {
    if (m == 2L) {
      # base case: two states, stay with probability theta
      return(matrix(c(theta, 1 - theta, 1 - theta, theta), 2, 2, byrow = TRUE))
    }
    inner <- buildTheta(m - 1L)
    out <- matrix(0, m, m)
    out[1:(m - 1L), 1:(m - 1L)] <- out[1:(m - 1L), 1:(m - 1L)] + theta * inner
    out[1:(m - 1L), 2:m] <- out[1:(m - 1L), 2:m] + (1 - theta) * inner
    out[2:m, 1:(m - 1L)] <- out[2:m, 1:(m - 1L)] + (1 - theta) * inner
    out[2:m, 2:m] <- out[2:m, 2:m] + theta * inner
    if (m > 2L) {
      out[2:(m - 1L), ] <- out[2:(m - 1L), ] / 2
    }
    out
  }

  P <- buildTheta(n)

  # Grid of the values taken by the process: n equally spaced points centred on `alpha`
  # (the mean), with half-width psi = sqrt(n - 1) times the unconditional standard deviation
  # sigma / sqrt(1 - rho^2) of the AR(1).
  yStd <- sigma / sqrt(1 - rho^2)
  psi <- yStd * sqrt(n - 1)
  y <- seq(alpha - psi, alpha + psi, length.out = n)

  # State names are the grid values rounded to 4 significant digits; if rounding makes
  # two names equal, plain indices are used instead.
  states <- format(signif(y, 4))
  states <- trimws(states)
  if (anyDuplicated(states)) {
    states <- as.character(seq_len(n))
  }
  dimnames(P) <- list(states, states)

  list(
    chain = new("markovchain", states = states, byrow = TRUE,
                transitionMatrix = P,
                name = paste0("Rouwenhorst AR(1) Approximation (rho = ", rho, ")")),
    states = stats::setNames(y, states)
  )
}

#' Build a population-genetics Markov chain (Moran or Wright-Fisher)
#'
#' Constructs the Markov chain tracking the number of copies of a mutant
#' allele in a population of \code{n} individuals under mutation and
#' viability selection, for either the Moran or the Wright-Fisher model of
#' population genetics.
#'
#' @param model Either \code{"moran"} or \code{"wright-fisher"}, selecting
#'   which reproduction scheme generates the transition matrix.
#' @param n A single integer of at least \code{2}: the (constant)
#'   population size. The chain has \code{n + 1} states,
#'   \eqn{0,1,\ldots,n}, the possible mutant-allele counts.
#' @param s A single finite number greater than \code{-1}: the selection
#'   coefficient. The mutant allele's fitness relative to the wild-type is
#'   \eqn{1+s} (\code{s = 0} is neutral drift, \code{s > 0} favours the
#'   mutant, \code{-1 < s < 0} disfavours it).
#' @param u A single number in \eqn{[0,1]}: the backward mutation rate,
#'   mutant to wild-type. Defaults to \code{1e-9}, matching the effectively
#'   mutation-free chain conventionally used for the neutral/absorbing case.
#' @param v A single number in \eqn{[0,1]}: the forward mutation rate,
#'   wild-type to mutant. Defaults to \code{1e-9}.
#' @param states An optional character vector of \code{n + 1} state names.
#'   Defaults to \code{as.character(0:n)}.
#'
#' @return A new, row-stochastic \code{markovchain} object on \code{n + 1}
#'   states. States \code{"0"} and \code{as.character(n)} (loss and
#'   fixation of the mutant allele) are absorbing, following the standard
#'   textbook treatment of both models; every interior state has a
#'   transition row determined by \code{model}, \code{s}, \code{u} and
#'   \code{v} as detailed below.
#'
#' @details
#' \strong{Moran model.} At each step one individual is chosen to reproduce
#' (with probability proportional to its type's relative fitness, mutant
#' fitness \eqn{r=1+s} against wild-type fitness \eqn{1}) and one
#' individual, chosen uniformly at random, dies and is replaced by the
#' offspring, which mutates with probability \code{u} or \code{v}
#' depending on the parent's type. From interior state \eqn{i}
#' (\eqn{0<i<n}), writing \eqn{r_i=(1+s)i} and \eqn{m_i=n-i},
#' \deqn{P_{i,i-1}=\frac{i}{n}\cdot\frac{r_i v + m_i(1-u)}{r_i+m_i},\qquad
#'   P_{i,i+1}=\frac{m_i}{n}\cdot\frac{r_i(1-u) + m_i v}{r_i+m_i},}
#' with \eqn{P_{ii}} the remainder.
#'
#' \strong{Wright-Fisher model.} Generations are discrete and
#' non-overlapping: from interior state \eqn{i}, the mutant-allele
#' frequency \eqn{k=i/n} is first updated for mutation,
#' \eqn{p=k(1-u)+(1-k)v}, then for viability selection,
#' \eqn{p'=\min\bigl(p(1+s)/(1+ps),\,1\bigr)}, and the next generation's
#' mutant count is \eqn{\mathrm{Binomial}(n,p')}-distributed:
#' \eqn{P_{ij}=\binom{n}{j}p'^{\,j}(1-p')^{n-j}}.
#'
#' Both constructions follow \pkg{PyDTMC}'s
#' \code{population_genetics_model}, with two deliberate differences. First, this
#' function uses mutant relative fitness \eqn{1+s} in \emph{both} models
#' (PyDTMC's Moran implementation instead uses \eqn{1-s}, so that a
#' positive \code{s} there favours the wild-type rather than the mutant,
#' the opposite of its own Wright-Fisher convention and of the usual
#' textbook one). Second, in the mutation terms: for
#' \code{u != v} the probability \eqn{P_{i,i-1}} follows the description of
#' the model (a mutant parent has a wild-type offspring with probability
#' \code{u}, a wild-type parent with probability \code{1-v}), whereas
#' PyDTMC uses \eqn{r_i v} in place of \eqn{r_i u} in the numerator, which
#' makes its chain depend on how the two alleles are labelled; for
#' \code{u = v} (the default) the two coincide. With \code{s = 0} and
#' \code{u = v} the two packages' Moran chains are identical; otherwise they
#' differ by construction, by design (for \code{s}, to keep its meaning
#' consistent between \code{"moran"} and \code{"wright-fisher"} within this
#' package). As \code{u, v} shrink to
#' \code{0}, both reduce to the classical drift-only chains with absorbing
#' loss/fixation states, going back to Wright (1931) and Moran (1958); see
#' Ewens (2004) for a modern textbook treatment of both.
#'
#' @references
#' Wright, S. (1931). Evolution in Mendelian populations. \emph{Genetics},
#' 16(2), 97-159.
#'
#' Moran, P. A. P. (1958). Random processes in genetics.
#' \emph{Mathematical Proceedings of the Cambridge Philosophical Society},
#' 54(1), 60-71.
#'
#' Ewens, W. J. (2004). \emph{Mathematical Population Genetics I:
#' Theoretical Introduction} (2nd ed.). Springer.
#'
#' @seealso \code{\link{birthDeath}}, \code{\link{gamblersRuin}}
#'
#' @examples
#' # Neutral drift (s = 0): absorption ("fixation") probability of the
#' # mutant allele from state i equals i/n, the classical result.
#' neutral <- populationGeneticsModel(model = "moran", n = 8, s = 0)
#' ap <- absorptionProbabilities(neutral)
#' ap["4", "8"] # close to 4/8 = 0.5
#'
#' # Positive selection increases the fixation probability from any
#' # interior starting count.
#' favoured <- populationGeneticsModel(model = "wright-fisher", n = 8, s = 0.5)
#' absorptionProbabilities(favoured)["4", "8"]
#'
#' @export
# populationGeneticsModel(): number of copies of an allele (0..n) in a population of fixed size n,
# with selection s and mutation rates u, v. States 0 and n are absorbing when u = v = 0.
# Moran model: at each step one individual reproduces and one dies, so the count changes by -1, 0 or +1.
# Wright-Fisher model: the whole population is resampled at once, a binomial draw.
populationGeneticsModel <- function(model = c("moran", "wright-fisher"),
                                     n, s = 0, u = 1e-9, v = 1e-9,
                                     states = NULL) {
  model <- match.arg(model)
  if (length(n) != 1L || !is.numeric(n) || is.na(n) ||
      n != as.integer(n) || n < 2L) {
    stop("n must be a single integer of at least 2.")
  }
  n <- as.integer(n)
  if (length(s) != 1L || !is.numeric(s) || !is.finite(s) || s <= -1) {
    stop("s must be a single finite number greater than -1.")
  }
  if (length(u) != 1L || !is.numeric(u) || is.na(u) || u < 0 || u > 1) {
    stop("u must be a single number in [0, 1].")
  }
  if (length(v) != 1L || !is.numeric(v) || is.na(v) || v < 0 || v > 1) {
    stop("v must be a single number in [0, 1].")
  }

  size <- n + 1L
  if (!is.null(states)) {
    if (!is.character(states) || length(states) != size || anyNA(states) ||
        anyDuplicated(states)) {
      stop("states, if supplied, must be a character vector of ", size,
           " unique, non-missing names.")
    }
  } else {
    states <- as.character(0:n)
  }

  # State i (= i copies of the mutant allele) is row i + 1. The boundary states 0 and n are
  # absorbing (loss and fixation of the mutant allele); only the interior rows are filled below.
  P <- matrix(0, size, size, dimnames = list(states, states))
  P[1L, 1L] <- 1
  P[size, size] <- 1

  ui <- 1 - u      # probability that a mutant parent has a mutant offspring
  vi <- 1 - v      # probability that a wild-type parent has a wild-type offspring

  if (model == "moran") {
    # Moran: one birth and one death per step, so the count moves by -1, 0 or +1.
    # ri = total reproductive weight of the mutants, nmi = that of the wild types.
    r <- 1 + s
    for (i in seq_len(n - 1L)) {
      nmi <- n - i
      ri <- r * i
      # pm1 = P(i -> i - 1) = P(a mutant dies) * P(the offspring is wild type);
      # pp1 = P(i -> i + 1) = P(a wild type dies) * P(the offspring is a mutant).
      # Mutation: a mutant parent has a wild-type offspring with probability u, a wild-type parent
      # a wild-type offspring with probability 1 - v (PyDTMC uses ri * v in the first numerator,
      # which equals this only for u = v).
      pm1 <- (i / n) * ((ri * u + nmi * vi) / (ri + nmi))
      pp1 <- (nmi / n) * ((ri * ui + nmi * v) / (ri + nmi))
      P[i + 1L, i] <- pm1
      P[i + 1L, i + 1L] <- 1 - pm1 - pp1     # nothing changes
      P[i + 1L, i + 2L] <- pp1
    }
  } else {
    # Wright-Fisher: the next generation is a Binomial(n, ps) sample, so every row of the
    # interior is dense. k = current frequency of the mutant allele.
    for (i in seq_len(n - 1L)) {
      k <- i / n
      pm <- k * ui + (1 - k) * v                        # frequency after mutation
      ps <- min((pm * (1 + s)) / (1 + pm * s), 1)       # frequency after selection
      P[i + 1L, ] <- stats::dbinom(0:n, n, ps)
    }
  }

  modelLabel <- if (model == "moran") "Moran" else "Wright-Fisher"
  new("markovchain", states = states, byrow = TRUE, transitionMatrix = P,
      name = paste0(modelLabel, " Population Genetics Model (n = ", n, ")"))
}

#' Identity Markov chain
#'
#' Builds the Markov chain whose transition matrix is the identity: every
#' state is absorbing, so the chain never moves.
#'
#' @param n The number of states. It can be omitted when \code{states} is
#'   given.
#' @param states An optional character vector of \code{n} state names.
#'   Defaults to \code{as.character(1:n)}.
#' @param name The \code{name} slot of the result.
#'
#' @details
#' The chain is the neutral element of the product of transition matrices
#' (\code{identityChain(n) * mc} equals \code{mc} for a chain \code{mc} on
#' the same states) and the extreme case of \code{\link{lazyChain}}. Every
#' state is its own closed class, so every distribution is stationary.
#'
#' @return A \code{markovchain} object with \code{n} states.
#'
#' @seealso \code{\link{randomMarkovChain}}, \code{\link{lazyChain}}
#'
#' @examples
#' identityChain(3)
#' identityChain(states = c("a", "b"))
#' absorbingStates(identityChain(3))
#'
#' @export
# identityChain(): the chain that never moves (identity matrix): every state is absorbing.
identityChain <- function(n, states = NULL, name = "Identity chain") {
  st <- .generatorStates(if (missing(n)) NULL else n, states)
  P <- diag(st$n)
  dimnames(P) <- list(st$states, st$states)
  new("markovchain", states = st$states, transitionMatrix = P, name = name)
}
