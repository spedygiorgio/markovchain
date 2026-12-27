#' @include probabilistic.R ctmcClassesAndMethods.R zzz_reachability.R dynamics.R kemeny.R spectralDiagnostics.R
NULL

#' Structure, first passage times and spectrum of continuous time chains
#'
#' @description Methods of the generics of discrete time chains for
#'   [`ctmc`][ctmc-class] objects: the classification of states, hitting
#'   probabilities, mean first passage and recurrence times, Kemeny's constant
#'   and the spectral gap. They accept the generator in either orientation
#'   (`byrow`).
#'
#' @param object A [`ctmc`][ctmc-class] object.
#' @param destination (`meanFirstPassageTime()`) Optional character vector of
#'   states, the destination set. If missing, the matrix of the times between
#'   every pair of states is returned.
#' @param from,to (`is.accessible()`) State names.
#' @param targets,solver,tol,maxIter Arguments of [hittingProbabilities()]
#'   (`solver`, `tol` and `maxIter` are those of its `markovchain` method).
#'
#' @details
#' **Structure.** `communicatingClasses()`, `recurrentClasses()`,
#' `transientClasses()`, `transientStates()`, `absorbingStates()`,
#' `is.irreducible()`, `is.accessible()` and `hittingProbabilities()` depend
#' only on which jumps are possible, not on their rates, so they are those of
#' the embedded jump chain (see [generatorToTransitionMatrix()]), and the
#' methods call the ones of `markovchain` on it. A state is absorbing when its
#' exit rate is zero. The hitting probabilities of a set of states are the
#' same as those of the jump chain, since the chain visits the same states in
#' the same order.
#'
#' **Times.** The methods below need an irreducible chain. With the stationary
#' distribution \eqn{\pi} (\eqn{\pi Q = 0}) and
#' \eqn{H = (11'/n - Q)^{-1}},
#' * `meanFirstPassageTime()` returns the expected time to reach \eqn{j}
#'   starting from \eqn{i}, \eqn{m_{ij} = (H_{jj} - H_{ij}) / \pi_j} for
#'   \eqn{i \ne j} and 0 on the diagonal, in time units (not in steps, as for
#'   a `markovchain`). With a `destination` set it returns the expected time
#'   to reach any of its states from each of the other states, by solving
#'   \eqn{-Q_{TT} m = 1} on the remaining states \eqn{T}.
#' * `meanRecurrenceTime()` returns, for each recurrent state, the expected
#'   time between leaving it and returning to it, \eqn{1 / (\pi_i q_i)}, with
#'   \eqn{q_i} the exit rate and \eqn{\pi} the stationary distribution of its
#'   class; `Inf` for an absorbing state, which is never left. The names are
#'   the recurrent states in the order of the chain.
#' * `kemenyConstant()` is \eqn{\sum_j \pi_j m_{ij}}, which does not depend on
#'   \eqn{i}; it equals \eqn{\mathrm{tr}(H) - 1}, or the sum of
#'   \eqn{-1/\lambda_k} over the non-zero eigenvalues of the generator.
#' * `spectralGap()` is \eqn{-\mathrm{Re}\,\lambda_2}, with \eqn{\lambda_2}
#'   the eigenvalue of the generator with the largest real part after 0, and
#'   `relaxationTime()` is its inverse (`Inf` if the gap is numerically zero).
#'   The distance to stationarity of an ergodic chain decays like
#'   \eqn{e^{-\mathrm{gap}\,t}}.
#'
#' @return As for the `markovchain` methods of the same names, with times
#'   measured in the time unit of the generator.
#' @seealso [steadyStates()], [meanAbsorptionTime()] and
#'   [expectedAbsorptionReward()] for absorbing chains, [probabilityatT()].
#' @family continuous time Markov chains
#' @examples
#' # M/M/1/3 queue: arrival rate 1, service rate 2
#' Q <- matrix(c(-1, 1, 0, 0,
#'                2, -3, 1, 0,
#'                0, 2, -3, 1,
#'                0, 0, 2, -2), 4, byrow = TRUE,
#'             dimnames = list(0:3, 0:3))
#' queue <- new("ctmc", generator = Q, states = as.character(0:3), byrow = TRUE)
#' is.irreducible(queue)
#' meanFirstPassageTime(queue)         # e.g. time to fill an empty system
#' meanFirstPassageTime(queue, "0")    # time to empty it
#' meanRecurrenceTime(queue)
#' kemenyConstant(queue)
#' relaxationTime(queue)
#' @name ctmcAnalysis
NULL

# The generator by rows, with the states as dimnames.
.ctmcByRow <- function(object) {
  Q <- if (object@byrow) object@generator else t(object@generator)
  Q <- unname(Q)
  dimnames(Q) <- list(object@states, object@states)
  Q
}

# The embedded jump chain as a markovchain: positions of the possible jumps
# and absorbing states (zero exit rate) are the same as in the CTMC.
.ctmcJumpChain <- function(object) {
  new("markovchain", states = object@states, byrow = TRUE,
      transitionMatrix = generatorToTransitionMatrix(.ctmcByRow(object)),
      name = object@name)
}

#' @rdname ctmcAnalysis
setMethod("communicatingClasses", "ctmc", function(object) communicatingClasses(.ctmcJumpChain(object)))
#' @rdname ctmcAnalysis
setMethod("recurrentClasses", "ctmc", function(object) recurrentClasses(.ctmcJumpChain(object)))
#' @rdname ctmcAnalysis
setMethod("transientClasses", "ctmc", function(object) transientClasses(.ctmcJumpChain(object)))
#' @rdname ctmcAnalysis
setMethod("transientStates", "ctmc", function(object) transientStates(.ctmcJumpChain(object)))
#' @rdname ctmcAnalysis
setMethod("absorbingStates", "ctmc", function(object) absorbingStates(.ctmcJumpChain(object)))
#' @rdname ctmcAnalysis
setMethod("is.irreducible", "ctmc", function(object) is.irreducible(.ctmcJumpChain(object)))

#' @rdname ctmcAnalysis
setMethod("is.accessible", c("ctmc", "character", "character"),
          function(object, from, to) is.accessible(.ctmcJumpChain(object), from, to))
#' @rdname ctmcAnalysis
setMethod("is.accessible", c("ctmc", "missing", "missing"),
          function(object, from, to) is.accessible(.ctmcJumpChain(object)))

#' @rdname ctmcAnalysis
setMethod("hittingProbabilities", "ctmc",
          function(object, targets = NULL, solver = c("direct", "bicgstab", "doubling"),
                   tol = 1e-13, maxIter = 200) {
            hittingProbabilities(.ctmcJumpChain(object), targets = targets,
                                 solver = match.arg(solver), tol = tol, maxIter = maxIter)
          })

# The stationary distribution pi of an irreducible chain with generator Q (by
# rows) and H = (11'/n - Q)^{-1}, whose column means are pi: H is invertible
# exactly when the chain is irreducible (Q 1 = 0 and pi Q = 0 with pi 1 = 1,
# so (11'/n - Q) is non-singular iff the null space of Q is spanned by 1).
# Q is divided by its largest exit rate `scale` first: otherwise the times, of
# order 1 / rate, would be lost to rounding next to the entries of order 1 / n
# when the rates are large. Times computed from H must be divided by `scale`.
.ctmcFundamental <- function(object, what) {
  if (!is.irreducible(object)) {
    stop(what, " needs an irreducible continuous time chain.")
  }
  Q <- .ctmcByRow(object)
  n <- nrow(Q)
  if (n < 2L) stop(what, " needs at least two states.")
  scale <- max(-diag(Q))
  A <- matrix(1 / n, n, n) - Q / scale
  rc <- rcond(A)
  if (!is.finite(rc) || rc < .Machine$double.eps) {
    stop("the generator is numerically singular; ", what, " cannot be computed.")
  }
  H <- solve(A)
  dimnames(H) <- dimnames(Q)
  list(Q = Q, H = H, pi = colMeans(H), scale = scale)
}

#' @rdname ctmcAnalysis
setMethod("meanFirstPassageTime", signature("ctmc", "missing"), function(object, destination) {
  f <- .ctmcFundamental(object, "meanFirstPassageTime()")
  # m_ij = (H_jj - H_ij) / pi_j; the diagonal is 0 (the chain is already there)
  m <- sweep(sweep(-f$H, 2, diag(f$H), "+"), 2, f$pi, "/") / f$scale
  diag(m) <- 0
  m
})

#' @rdname ctmcAnalysis
setMethod("meanFirstPassageTime", signature("ctmc", "character"), function(object, destination) {
  states <- object@states
  unknown <- setdiff(destination, states)
  if (length(unknown) > 0) {
    stop("Some of the states you provided in destination do not match states of the ctmc")
  }
  f <- .ctmcFundamental(object, "meanFirstPassageTime()")
  rest <- setdiff(states, destination)
  if (!length(rest)) return(stats::setNames(numeric(0), character(0)))
  # time to reach the set from the other states: -Q_TT m = 1
  m <- solve(-f$Q[rest, rest, drop = FALSE], rep(1, length(rest)))
  stats::setNames(as.vector(m), rest)
})

#' @rdname ctmcAnalysis
setMethod("meanRecurrenceTime", "ctmc", function(object) {
  Q <- .ctmcByRow(object)
  out <- numeric(0)
  for (cl in recurrentClasses(object)) {
    sub <- new("ctmc", generator = Q[cl, cl, drop = FALSE], states = cl, byrow = TRUE)
    q <- -diag(Q[cl, cl, drop = FALSE])
    if (length(cl) == 1L) {
      out[cl] <- Inf                    # absorbing: never left
    } else {
      pi <- .ctmcFundamental(sub, "meanRecurrenceTime()")$pi
      out[cl] <- 1 / (pi * q)
    }
  }
  out[intersect(object@states, names(out))]
})

#' @rdname ctmcAnalysis
setMethod("kemenyConstant", "ctmc", function(object) {
  f <- .ctmcFundamental(object, "kemenyConstant()")
  (sum(diag(f$H)) - 1) / f$scale
})

# Eigenvalues of the generator, ordered by decreasing real part: the first is
# 0 and, for an irreducible chain, the others have negative real part.
.ctmcEigenvalues <- function(object, what) {
  if (!is.irreducible(object)) stop(what, " needs an irreducible continuous time chain.")
  Q <- .ctmcByRow(object)
  if (nrow(Q) < 2L) stop(what, " needs at least two states.")
  ev <- eigen(Q, only.values = TRUE)$values
  ev[order(Re(ev), decreasing = TRUE)]
}

#' @rdname ctmcAnalysis
setMethod("spectralGap", "ctmc", function(object) {
  ev <- .ctmcEigenvalues(object, "spectralGap()")
  as.numeric(-Re(ev[2L]))
})

#' @rdname ctmcAnalysis
setMethod("relaxationTime", "ctmc", function(object) {
  gap <- spectralGap(object)
  # relative to the fastest rate: a gap this small is rounding noise
  if (gap <= sqrt(.Machine$double.eps) * max(abs(diag(.ctmcByRow(object))))) {
    return(Inf)
  }
  as.numeric(1 / gap)
})

# show() and summary() for ctmc objects. Before they existed, printing a chain
# showed its four slots.

# Common code of show() and print(): name, dimension, states, orientation and
# the generator itself, as for markovchain objects.
.showCTMC <- function(object) {
  direction <- if (object@byrow) "(by rows)" else "(by cols)"
  cat(object@name, "\n A ", dim(object),
      "- dimensional continuous time Markov chain defined by the following states: \n",
      paste(states(object), collapse = ", "), "\n The generator matrix ",
      direction, " is defined as follows: \n")
  print(object@generator)
  cat("\n")
}

setMethod("show", "ctmc", function(object) .showCTMC(object))

# summary(): the structure of the chain, as summary() of a markovchain (the
# classes are those of the embedded jump chain), and, when they exist, the
# stationary distribution and the expected times to absorption. Prints and
# returns the pieces invisibly.
setMethod("summary", signature(object = "ctmc"), function(object, ...) {
  printClasses <- function(title, classes) {
    cat(title, "\n")
    if (length(classes)) {
      for (k in seq_along(classes)) {
        cat(" ", paste(classes[[k]], collapse = ", "), "\n")
      }
    } else {
      cat("  NONE", "\n")
    }
  }
  communicating <- communicatingClasses(object)
  recurrent <- recurrentClasses(object)
  transient <- transientClasses(object)
  absorbing <- absorbingStates(object)
  irreducible <- is.irreducible(object)
  cat(object@name, " continuous time Markov chain that is composed by:", "\n")
  printClasses("Recurrent classes:", recurrent)
  printClasses("Transient classes:", transient)
  cat(if (irreducible) "The chain is irreducible" else "The chain is not irreducible", "\n")
  cat("The absorbing states are:", if (length(absorbing)) absorbing else "NONE", "\n")
  out <- list(communicatingClasses = communicating, recurrentClasses = recurrent,
              transientClasses = transient, irreducible = irreducible,
              absorbingStates = absorbing)
  if (irreducible) {
    stationary <- tryCatch(steadyStates(object), error = function(e) NULL)
    if (!is.null(stationary) && nrow(stationary) == 1L) {
      cat("The stationary distribution is:", "\n")
      print(stationary)
      out$steadyStates <- stationary
    }
  } else if (length(absorbing)) {
    absorption <- tryCatch(meanAbsorptionTime(object), error = function(e) NULL)
    if (!is.null(absorption)) {
      cat("The expected times to absorption are:", "\n")
      print(absorption)
      out$meanAbsorptionTime <- absorption
    }
  }
  invisible(out)
})
