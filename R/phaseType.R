# Phase-type distributions: the law of the time until absorption of a Markov chain, continuous (a
# ctmc) or discrete (a markovchain), and their estimation by the EM algorithm.

#' Phase-type distributions
#'
#' @description A phase-type distribution is the law of the time until
#'   absorption of a Markov chain whose states are some transient
#'   \emph{phases} and absorbing states. `phaseType()` builds one from a
#'   continuous time chain (a [`ctmc`][ctmc-class], giving a continuous
#'   phase-type law) or a discrete time one (a
#'   [`markovchain`][markovchain-class], giving a discrete phase-type law)
#'   and an initial distribution, or directly from the initial distribution
#'   and the matrix of rates (or probabilities) between phases.
#'   `dphasetype()`, `pphasetype()`, `qphasetype()` and `rphasetype()` give
#'   its density (or probability function), distribution function,
#'   quantiles and random draws, and `phaseTypeMoments()` its moments.
#'
#' @param x For `phaseType()`: a [`ctmc`][ctmc-class] object, a
#'   [`markovchain`][markovchain-class] object, or a square matrix: the
#'   sub-generator \eqn{S} of a continuous law (non-negative off the
#'   diagonal, rows summing to at most 0) or the sub-stochastic matrix
#'   \eqn{T} of a discrete one. For `dphasetype()`: the points. For
#'   `mean()`: a `"phaseType"` object.
#' @param initial The initial distribution: a probability vector over the
#'   states of the chain or over the phases (by name or in their order), or
#'   the name of the starting state. Mass on absorbing states is an atom at
#'   0.
#' @param type With a matrix `x`, `"continuous"` or `"discrete"`.
#' @param ph A `"phaseType"` object.
#' @param q Quantiles.
#' @param p Probabilities.
#' @param n Number of draws.
#' @param k Orders of the moments, positive integers.
#' @param log,log.p Logical: give the logarithm of the density or
#'   probability?
#' @param lower.tail Logical: \eqn{P(X \le q)} (default) or \eqn{P(X > q)}?
#' @param seed Optional whole number; the draws are made after
#'   `set.seed(seed)` and the caller's random number stream is left
#'   untouched.
#'
#' @details For a chain with transient phases \eqn{1, \ldots, p}, let
#'   \eqn{\alpha} be the initial probabilities of the phases (the rest,
#'   \eqn{\alpha_0 = 1 - \alpha 1}, is the probability of starting absorbed)
#'   and \eqn{S} the block of the generator between phases, with exit rates
#'   \eqn{s = -S 1}. The time \eqn{X} until absorption has survival function
#'   \eqn{P(X > x) = \alpha e^{Sx} 1}, density \eqn{\alpha e^{Sx} s} for
#'   \eqn{x > 0} and moments \eqn{E[X^k] = k!\,\alpha (-S)^{-k} 1}. In
#'   discrete time, with \eqn{T} the block of the transition matrix between
#'   phases and \eqn{t = 1 - T 1}, \eqn{P(X > x) = \alpha T^x 1},
#'   \eqn{P(X = x) = \alpha T^{x-1} t} for \eqn{x = 1, 2, \ldots}, and the
#'   factorial moments are \eqn{E[X(X-1)\cdots(X-k+1)] = k!\,\alpha T^{k-1}
#'   (I - T)^{-k} 1}, from which the ordinary ones follow with the Stirling
#'   numbers of the second kind (Neuts 1981, Bladt and Nielsen 2017).
#'
#'   For a chain, the phases are its transient states: the states with a
#'   non-zero exit rate for a `ctmc` (every one of them must reach an
#'   absorbing state), the transient states for a `markovchain`; absorption
#'   is entering any other state. Every phase must lead to absorption, so
#'   that \eqn{S} and \eqn{I - T} are invertible.
#'
#'   The density of a continuous law and the distribution functions are
#'   computed with the matrix exponential (`expm::expm()`); a discrete law
#'   uses matrix powers. `qphasetype()` inverts the distribution function
#'   numerically (by `uniroot()` in continuous time, by accumulating the
#'   probabilities in discrete time). `rphasetype()` simulates the chain
#'   until absorption.
#'
#'   Exponential, Erlang, hyperexponential and Coxian laws are continuous
#'   phase-type laws; geometric and negative binomial laws are discrete ones.
#'   [fitPhaseType()] estimates a continuous law from data.
#'
#' @return `phaseType()`: an object of class `"phaseType"`, a list with
#'   `alpha`, `S` (the matrix between phases), `exit` (the exit rates or
#'   probabilities), `atom` (\eqn{\alpha_0}) and `type`. `dphasetype()`,
#'   `pphasetype()`, `qphasetype()`: numeric vectors of the length of their
#'   first argument. `rphasetype()`: `n` draws. `phaseTypeMoments()`: the
#'   moments of orders `k`, named by them. `mean()` of a `"phaseType"`
#'   object gives its mean.
#'
#' @references Neuts, M. F. (1981). Matrix-Geometric Solutions in
#'   Stochastic Models: An Algorithmic Approach. Johns Hopkins University
#'   Press. Chapter 2.
#'
#'   Bladt, M. and Nielsen, B. F. (2017). Matrix-Exponential Distributions
#'   in Applied Probability. Springer. Chapters 1 and 3.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @seealso [fitPhaseType()], [meanAbsorptionTime()], [quasiStationary()]
#' @name phaseType
#' @examples
#' # the machine of ?ctmcAbsorption: time until failure from a working state
#' states <- c("W", "D", "F1", "F2")
#' gen <- matrix(c(-0.6, 0.5, 0, 0.1,
#'                 0.2, -1.5, 1, 0.3,
#'                 0, 0, 0, 0,
#'                 0, 0, 0, 0), nrow = 4, byrow = TRUE,
#'               dimnames = list(states, states))
#' machine <- new("ctmc", states = states, byrow = TRUE, generator = gen)
#' life <- phaseType(machine, initial = "W")
#' life
#' mean(life)                      # meanAbsorptionTime(machine)["W"]
#' phaseTypeMoments(life, 1:3)
#' pphasetype(c(1, 5, 10), life)   # probability of failure within 1, 5, 10 years
#' qphasetype(0.5, life)           # median lifetime
#' dphasetype(2, life)
#' rphasetype(5, life, seed = 1)
#'
#' # an Erlang law with 3 phases of rate 2 is a gamma law
#' S <- matrix(c(-2, 2, 0, 0, -2, 2, 0, 0, -2), 3, byrow = TRUE)
#' erlang <- phaseType(S, initial = c(1, 0, 0))
#' all.equal(pphasetype(1.3, erlang), pgamma(1.3, shape = 3, rate = 2))
#'
#' # discrete time: steps until a gambler with 2 euros is ruined or reaches 4
#' ruin <- gamblersRuin(4, 0.5)
#' steps <- phaseType(ruin, initial = "2")
#' dphasetype(0:6, steps)
#' mean(steps)
NULL

# Tolerance for row sums and probabilities.
.phTol <- function(x) sqrt(.Machine$double.eps) * max(1, max(abs(x)))

# Check that every phase leads to absorption: a backwards search from the phases with a positive exit,
# along positive entries between phases.
.phCheckAbsorption <- function(S, exit, names) {
  reach <- exit > .phTol(S)
  repeat {
    new <- !reach & rowSums(S[, reach, drop = FALSE] > 0 & !diag(nrow(S))[, reach, drop = FALSE]) > 0
    if (!any(new)) break
    reach[new] <- TRUE
  }
  if (!all(reach)) {
    stop("The phase(s) ", paste(names[!reach], collapse = ", "),
         " cannot reach absorption")
  }
}

#' @rdname phaseType
#' @export
phaseType <- function(x, initial, type = c("continuous", "discrete")) {
  if (missing(initial)) {
    stop("'initial' must be given: the initial distribution or the starting state")
  }
  allStates <- NULL
  if (is(x, "ctmc")) {
    b <- .ctmcAbsorptionBlocks(x)
    S <- b$QT
    phases <- b$transient
    allStates <- x@states
    type <- "continuous"
  } else if (is(x, "markovchain")) {
    P <- x@transitionMatrix
    if (!x@byrow) P <- t(P)
    phases <- transientStates(x)
    if (length(phases) == 0L) {
      stop("The chain has no transient states")
    }
    S <- P[phases, phases, drop = FALSE]
    allStates <- x@states
    type <- "discrete"
  } else if (is.matrix(x) && is.numeric(x) && nrow(x) == ncol(x) && nrow(x) > 0L) {
    S <- x
    storage.mode(S) <- "double"
    type <- match.arg(type)
    phases <- if (is.null(rownames(S))) as.character(seq_len(nrow(S))) else rownames(S)
  } else {
    stop("'x' must be a ctmc object, a markovchain object or a square numeric matrix")
  }
  dimnames(S) <- list(phases, phases)
  if (any(!is.finite(S))) stop("The matrix between phases must be finite")
  tol <- .phTol(S)
  if (type == "continuous") {
    if (any(S[row(S) != col(S)] < 0) || any(rowSums(S) > tol)) {
      stop("A sub-generator must be non-negative off the diagonal, with rows summing to at most 0")
    }
    exit <- pmax(-rowSums(S), 0)
  } else {
    if (any(S < 0) || any(S > 1 + tol) || any(rowSums(S) > 1 + tol)) {
      stop("A sub-stochastic matrix must have entries in [0, 1] and rows summing to at most 1")
    }
    exit <- pmax(1 - rowSums(S), 0)
  }
  names(exit) <- phases
  .phCheckAbsorption(S, exit, phases)

  # the initial distribution: a state name, or a probability vector over all states or over phases
  if (is.character(initial)) {
    if (length(initial) != 1L) stop("A starting state must be a single name")
    known <- if (is.null(allStates)) phases else allStates
    if (!initial %in% known) stop("Unknown starting state: ", initial)
    alpha <- stats::setNames(as.numeric(phases == initial), phases)
  } else {
    if (!is.numeric(initial) || anyNA(initial) || any(initial < 0)) {
      stop("'initial' must be a non-negative probability vector or a state name")
    }
    if (sum(initial) > 1 + 1e-8) stop("'initial' must sum to at most 1")
    if (!is.null(names(initial))) {
      known <- if (is.null(allStates)) phases else allStates
      if (!all(names(initial) %in% known) || anyDuplicated(names(initial))) {
        stop("The names of 'initial' must be states")
      }
      alpha <- stats::setNames(numeric(length(phases)), phases)
      common <- intersect(names(initial), phases)
      alpha[common] <- initial[common]
    } else if (!is.null(allStates) && length(initial) == length(allStates)) {
      alpha <- stats::setNames(as.numeric(initial[match(phases, allStates)]), phases)
    } else if (length(initial) == length(phases)) {
      alpha <- stats::setNames(as.numeric(initial), phases)
    } else {
      stop("'initial' must have one element per state or one per phase")
    }
    if (!is.null(allStates) && is.null(names(initial)) && length(initial) == length(allStates) &&
        abs(sum(initial) - 1) > 1e-8) {
      stop("An initial distribution over the states must sum to 1")
    }
  }
  base::structure(list(alpha = alpha, S = S, exit = exit, atom = max(0, 1 - sum(alpha)),
                       type = type), class = "phaseType")
}

.checkPhaseType <- function(ph) {
  if (!inherits(ph, "phaseType")) stop("'ph' must be a phaseType object, see ?phaseType")
}

# Evaluate each requested time once. Consecutive powers need only
# a vector-matrix product. Restart at gaps to avoid traversing sparse grids.
.phPowers <- function(alpha, M, m) {
  times <- sort(unique(m))
  out <- matrix(0, length(times), length(alpha))
  for (i in seq_along(times)) {
    v <- times[i]
    out[i, ] <- if (v == 0) {
      alpha
    } else if (i > 1L && v - times[i - 1L] == 1) {
      out[i - 1L, ] %*% M
    } else {
      alpha %*% expm::`%^%`(M, v)
    }
  }
  out[match(m, times), , drop = FALSE]
}

# alpha exp(S x) for x >= 0, one row per x.
.phExp <- function(alpha, S, x) {
  times <- unique(x)
  out <- matrix(0, length(times), length(alpha))
  for (i in seq_along(times)) {
    out[i, ] <- if (times[i] == 0) alpha else alpha %*% expm::expm(S * times[i])
  }
  out[match(x, times), , drop = FALSE]
}

#' @rdname phaseType
#' @export
dphasetype <- function(x, ph, log = FALSE) {
  .checkPhaseType(ph)
  d <- rep(NA_real_, length(x))
  ok <- !is.na(x)
  if (ph$type == "continuous") {
    pos <- ok & x >= 0 & is.finite(x)
    d[ok & !pos] <- 0
    if (any(pos)) d[pos] <- as.numeric(.phExp(ph$alpha, ph$S, x[pos]) %*% ph$exit)
  } else {
    int <- ok & is.finite(x) & x == round(x) & x >= 0
    d[ok & !int] <- 0
    d[int & x == 0] <- ph$atom
    pos <- int & x >= 1
    if (any(pos)) d[pos] <- as.numeric(.phPowers(ph$alpha, ph$S, x[pos] - 1) %*% ph$exit)
  }
  d <- pmax(d, 0)
  if (log) log(d) else d
}

#' @rdname phaseType
#' @export
pphasetype <- function(q, ph, lower.tail = TRUE, log.p = FALSE) {
  .checkPhaseType(ph)
  surv <- rep(NA_real_, length(q))
  ok <- !is.na(q)
  surv[ok & q < 0] <- 1
  surv[ok & q == Inf] <- 0
  pos <- ok & q >= 0 & is.finite(q)
  if (any(pos)) {
    rows <- if (ph$type == "continuous") {
      .phExp(ph$alpha, ph$S, q[pos])
    } else {
      .phPowers(ph$alpha, ph$S, floor(q[pos]))
    }
    surv[pos] <- pmin(pmax(rowSums(rows), 0), 1)
  }
  out <- if (lower.tail) 1 - surv else surv
  if (log.p) log(out) else out
}

#' @rdname phaseType
#' @export
qphasetype <- function(p, ph, lower.tail = TRUE) {
  .checkPhaseType(ph)
  if (!lower.tail) p <- 1 - p
  out <- rep(NA_real_, length(p))
  ok <- !is.na(p) & p >= 0 & p <= 1
  if (any(!is.na(p) & (p < 0 | p > 1))) warning("NaNs produced")
  out[!is.na(p) & (p < 0 | p > 1)] <- NaN
  out[ok & p == 1] <- Inf
  out[ok & p <= ph$atom] <- 0
  todo <- which(ok & p > ph$atom & p < 1)
  if (!length(todo)) return(out)
  if (ph$type == "continuous") {
    m <- phaseTypeMoments(ph, 1)
    for (i in todo) {
      f <- function(x) pphasetype(x, ph) - p[i]
      upper <- max(m, .Machine$double.eps)
      while (f(upper) < 0) upper <- 2 * upper
      out[i] <- stats::uniroot(f, c(0, upper), tol = 1e-10 * upper)$root
    }
  } else {
    # accumulate P(X <= k) step by step until every requested probability is reached
    v <- ph$alpha
    k <- 0
    cdf <- ph$atom
    left <- todo
    while (length(left)) {
      k <- k + 1
      cdf <- 1 - sum(v %*% ph$S)
      v <- as.numeric(v %*% ph$S)
      done <- left[p[left] <= cdf + 1e-12]
      out[done] <- k
      left <- setdiff(left, done)
    }
  }
  out
}

#' @rdname phaseType
#' @export
rphasetype <- function(n, ph, seed = NULL) {
  .checkPhaseType(ph)
  if (length(n) != 1L || !is.numeric(n) || is.na(n) || n < 0 || n != round(n)) {
    stop("'n' must be a single non-negative whole number")
  }
  .withLocalSeed(seed, {
    p <- length(ph$alpha)
    out <- numeric(n)
    # phase of each draw, 0 when absorbed
    phase <- sample.int(p + 1L, n, replace = TRUE, prob = c(ph$alpha, ph$atom))
    phase[phase == p + 1L] <- 0L
    continuous <- ph$type == "continuous"
    # where each phase leads: to the other phases or to absorption (last column)
    if (continuous) {
      rate <- -diag(ph$S)
      jump <- cbind(ph$S, ph$exit)
      diag(jump) <- 0
      jump <- jump / rate
    } else {
      jump <- cbind(ph$S, ph$exit)
    }
    active <- which(phase > 0L)
    while (length(active)) {
      if (continuous) {
        out[active] <- out[active] + stats::rexp(length(active), rate[phase[active]])
      } else {
        out[active] <- out[active] + 1
      }
      for (i in unique(phase[active])) {
        who <- active[phase[active] == i]
        nxt <- sample.int(p + 1L, length(who), replace = TRUE, prob = jump[i, ])
        nxt[nxt == p + 1L] <- 0L
        phase[who] <- nxt
      }
      active <- active[phase[active] > 0L]
    }
    out
  })
}

#' @rdname phaseType
#' @export
phaseTypeMoments <- function(ph, k = 1:2) {
  .checkPhaseType(ph)
  if (!is.numeric(k) || any(is.na(k)) || any(k < 1) || any(k != round(k))) {
    stop("'k' must contain positive integers")
  }
  kmax <- max(k)
  p <- length(ph$alpha)
  if (ph$type == "continuous") {
    # E[X^j] = j! alpha U^j 1 with U = (-S)^{-1}
    U <- solve(-ph$S)
    v <- ph$alpha
    raw <- numeric(kmax)
    for (j in seq_len(kmax)) {
      v <- as.numeric(v %*% U)
      raw[j] <- factorial(j) * sum(v)
    }
  } else {
    # factorial moments F_j = j! alpha T^{j-1} (I - T)^{-j} 1, then E[X^m] = sum_j S2(m, j) F_j
    U <- solve(diag(p) - ph$S)
    fact <- numeric(kmax)
    v <- as.numeric(ph$alpha %*% U)
    for (j in seq_len(kmax)) {
      fact[j] <- factorial(j) * sum(v)
      v <- as.numeric(v %*% ph$S %*% U)
    }
    # Stirling numbers of the second kind S2(m, j)
    S2 <- matrix(0, kmax, kmax)
    for (m in seq_len(kmax)) {
      S2[m, 1] <- 1
      if (m > 1) for (j in 2:m) S2[m, j] <- j * S2[m - 1, j] + S2[m - 1, j - 1]
    }
    raw <- as.numeric(S2 %*% fact)
  }
  stats::setNames(raw[k], k)
}

#' @rdname phaseType
#' @param ... Not used.
#' @method mean phaseType
#' @export
mean.phaseType <- function(x, ...) {
  unname(phaseTypeMoments(x, 1))
}

#' @method print phaseType
#' @keywords internal
#' @noRd
#' @export
print.phaseType <- function(x, digits = 4, ...) {
  m <- phaseTypeMoments(x, 1:2)
  cat(sprintf("%s phase-type distribution with %d phase%s\n",
              if (x$type == "continuous") "Continuous" else "Discrete",
              length(x$alpha), if (length(x$alpha) == 1L) "" else "s"))
  cat("Initial probabilities:\n")
  print(signif(x$alpha, digits))
  if (x$atom > 0) cat(sprintf("Probability of starting absorbed (atom at 0): %s\n",
                              signif(x$atom, digits)))
  cat(if (x$type == "continuous") "Sub-generator:\n" else "Transitions between phases:\n")
  print(signif(x$S, digits))
  cat(sprintf("Mean %s, standard deviation %s\n", signif(m[1], digits),
              signif(sqrt(max(m[2] - m[1]^2, 0)), digits)))
  invisible(x)
}

#' Fit a continuous phase-type distribution by the EM algorithm
#'
#' @description Maximum likelihood estimation of a continuous phase-type
#'   distribution with a given number of phases from positive observations,
#'   some of which may be right-censored, by the EM algorithm of Asmussen,
#'   Nerman and Olsson (1996), with censoring as in Olsson (1996).
#'
#' @param x Positive observations (times); for `print()`, a `"phaseTypeFit"`
#'   object.
#' @param nPhases Number of phases, a positive integer.
#' @param structure `"general"` (any initial distribution and sub-generator)
#'   or `"coxian"` (start in the first phase, move only to the next phase
#'   or to absorption). Ignored when `init` is given.
#' @param censored Optional logical vector, `TRUE` for the right-censored
#'   observations (the time is only known to exceed `x`).
#' @param weights Optional non-negative weights (frequencies) of the
#'   observations.
#' @param init Optional starting `"phaseType"` object (continuous). Zeros in
#'   its initial distribution and sub-generator stay zero, so it fixes the
#'   structure of the fit.
#' @param maxIter Maximum number of EM iterations.
#' @param tol The iterations stop when the log-likelihood increases by less
#'   than `tol` times its absolute value.
#' @param seed Optional whole number for the random starting point.
#' @param object A `"phaseTypeFit"` object.
#' @param digits Significant digits to print.
#' @param ... Not used.
#'
#' @details Each iteration computes, for every distinct observation
#'   \eqn{y}, the expected number of starts in each phase, the expected time
#'   spent in each phase, the expected number of jumps between phases and of
#'   exits from each phase, given the observation (the E-step), and sets the
#'   parameters to the corresponding ratios (the M-step); the likelihood
#'   increases at every iteration. The conditional expectations need
#'   \eqn{e^{Sy}} and the integral \eqn{\int_0^y e^{S(y-u)} s \alpha e^{Su}
#'   du}, which are blocks of one matrix exponential of order \eqn{2p} (Van
#'   Loan 1978), computed in C++ with Armadillo. Repeated observations are
#'   grouped, so data with ties are faster.
#'
#'   Phase-type laws are not identifiable (different parameters give the
#'   same law) and the likelihood has local maxima: try several `seed`s and
#'   keep the fit of largest log-likelihood. The number of phases can be
#'   chosen with `AIC()` or `BIC()`, which use the `logLik()` method; the
#'   number of free parameters is \eqn{p^2 + p - 1} for a general structure
#'   and \eqn{2p - 1} for a Coxian one.
#'
#' @return An object of class `"phaseTypeFit"`: a list with `estimate` (the
#'   fitted `"phaseType"` object), `logLik`, `iterations`, `converged`,
#'   `df` (number of free parameters), `nobs` and `structure`.
#'
#' @references Asmussen, S., Nerman, O. and Olsson, M. (1996). Fitting
#'   phase-type distributions via the EM algorithm. \emph{Scandinavian
#'   Journal of Statistics}, 23(4), 419-441.
#'
#'   Olsson, M. (1996). Estimation of phase-type distributions from censored
#'   data. \emph{Scandinavian Journal of Statistics}, 23(4), 443-460.
#'
#'   Van Loan, C. F. (1978). Computing integrals involving the matrix
#'   exponential. \emph{IEEE Transactions on Automatic Control}, 23(3),
#'   395-404.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @seealso [phaseType()]
#' @examples
#' # lifetimes from an Erlang law with 3 phases of rate 2, some censored at 2
#' set.seed(1)
#' life <- rgamma(300, shape = 3, rate = 2)
#' observed <- pmin(life, 2)
#' fit <- fitPhaseType(observed, nPhases = 3, structure = "coxian",
#'                     censored = life > 2, seed = 1)
#' fit
#' mean(fit$estimate)   # the Erlang mean is 1.5
#' AIC(fit)
#' @export
fitPhaseType <- function(x, nPhases, structure = c("general", "coxian"), censored = NULL,
                         weights = NULL, init = NULL, maxIter = 1000L, tol = 1e-8, seed = NULL) {
  structure <- match.arg(structure)
  if (!is.numeric(x) || length(x) == 0L || anyNA(x) || any(!is.finite(x)) || any(x < 0)) {
    stop("'x' must be non-negative finite numbers")
  }
  if (is.null(censored)) censored <- rep(FALSE, length(x))
  if (!is.logical(censored) || length(censored) != length(x) || anyNA(censored)) {
    stop("'censored' must be a logical vector with one element per observation")
  }
  if (is.null(weights)) weights <- rep(1, length(x))
  if (!is.numeric(weights) || length(weights) != length(x) || anyNA(weights) ||
      any(weights < 0) || sum(weights) <= 0) {
    stop("'weights' must be non-negative numbers, one per observation, not all zero")
  }
  if (all(censored)) stop("At least one observation must be uncensored")

  # group repeated observations
  key <- paste(x, censored)
  first <- !duplicated(key)
  y <- x[first]
  cens <- censored[first]
  w <- as.numeric(tapply(weights, factor(key, levels = key[first]), sum))
  keep <- w > 0
  y <- y[keep]; cens <- cens[keep]; w <- w[keep]
  meanX <- sum(weights * x) / sum(weights)
  if (!(meanX > 0)) stop("The observations must not all be 0")

  if (!is.null(init)) {
    .checkPhaseType(init)
    if (init$type != "continuous") stop("'init' must be a continuous phase-type law")
    if (init$atom > 1e-8) stop("'init' must not have an atom at 0")
    alpha <- as.numeric(init$alpha)
    S <- unname(init$S)
    nPhases <- length(alpha)
    structure <- "given"
  } else {
    if (length(nPhases) != 1L || !is.numeric(nPhases) || is.na(nPhases) || nPhases < 1 ||
        nPhases != round(nPhases)) {
      stop("'nPhases' must be a positive integer")
    }
    nPhases <- as.integer(nPhases)
    start <- .withLocalSeed(seed, {
      if (structure == "general") {
        a <- stats::runif(nPhases)
        M <- matrix(stats::runif(nPhases^2), nPhases)
        diag(M) <- 0
        ex <- stats::runif(nPhases)
      } else {
        a <- c(1, rep(0, nPhases - 1L))
        M <- matrix(0, nPhases, nPhases)
        if (nPhases > 1L) M[cbind(1:(nPhases - 1L), 2:nPhases)] <- stats::runif(nPhases - 1L)
        ex <- c(stats::runif(nPhases - 1L) * 0.2, 1)
      }
      list(a = a / sum(a), M = M, ex = ex)
    })
    alpha <- start$a
    S <- start$M
    diag(S) <- -(rowSums(start$M) + start$ex)
    # scale the rates so that the starting mean is the sample mean
    S <- S * (sum(alpha %*% solve(-S)) / meanX)
  }
  zeroAlpha <- alpha == 0
  zeroS <- S == 0 & row(S) != col(S)
  zeroExit <- -rowSums(S) <= .phTol(S)

  logLik <- -Inf
  converged <- FALSE
  iter <- 0L
  repeat {
    e <- .phaseTypeEStepRcpp(matrix(alpha, nrow = 1), S, y, w, as.integer(cens))
    if (!is.finite(e$logLik)) {
      stop("The likelihood is 0 at some observation; try another starting point")
    }
    if (iter > 0L && abs(e$logLik - logLik) <= tol * abs(logLik)) {
      logLik <- e$logLik
      converged <- TRUE
      break
    }
    if (iter >= maxIter) {
      logLik <- e$logLik
      break
    }
    logLik <- e$logLik
    iter <- iter + 1L
    # M-step
    time <- pmax(as.numeric(e$time), .Machine$double.xmin)
    alpha <- as.numeric(e$starts) / sum(w)
    alpha[zeroAlpha] <- 0
    alpha <- alpha / sum(alpha)
    jumps <- e$jumps
    diag(jumps) <- 0
    jumps[zeroS] <- 0
    S <- jumps / time
    exitRate <- as.numeric(e$exits) / time
    exitRate[zeroExit] <- 0
    diag(S) <- -(rowSums(S) + exitRate)
  }
  if (!converged) warning("The EM algorithm did not converge in ", maxIter, " iterations")
  phases <- as.character(seq_len(nPhases))
  estimate <- phaseType(matrix(S, nPhases, dimnames = list(phases, phases)),
                        initial = alpha, type = "continuous")
  df <- if (structure == "coxian") {
    2L * nPhases - 1L
  } else if (structure == "general") {
    nPhases^2 + nPhases - 1L
  } else {
    # a given starting point: the free parameters are its non-zero ones
    (sum(!zeroAlpha) - 1L) + sum(!zeroS & row(S) != col(S)) + sum(!zeroExit)
  }
  base::structure(list(estimate = estimate, logLik = logLik, iterations = iter, converged = converged,
                 df = as.integer(df), nobs = sum(weights), structure = structure),
            class = "phaseTypeFit")
}

#' @rdname fitPhaseType
#' @method print phaseTypeFit
#' @export
print.phaseTypeFit <- function(x, digits = 4, ...) {
  cat(sprintf("Phase-type fit by EM (%s structure): log-likelihood %s, %d iterations%s\n\n",
              x$structure, signif(x$logLik, 8), x$iterations,
              if (x$converged) "" else " (not converged)"))
  print(x$estimate, digits = digits)
  invisible(x)
}

#' @rdname fitPhaseType
#' @method logLik phaseTypeFit
#' @export
logLik.phaseTypeFit <- function(object, ...) {
  base::structure(object$logLik, df = object$df, nobs = object$nobs, class = "logLik")
}
