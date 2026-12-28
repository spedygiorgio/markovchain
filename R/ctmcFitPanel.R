#' Fit a continuous time Markov chain to panel data
#'
#' @description Maximum likelihood estimation of the generator of a
#'   continuous time Markov chain observed only at discrete, possibly
#'   irregular, times (panel data): each subject is seen in some state at a
#'   few times, and what happens between two observations is unknown. This is
#'   the usual design of studies on disease progression, credit ratings or
#'   the condition of equipment. [ctmcFit()] needs instead the exact times of
#'   every jump.
#'
#' @param data The observations, either a data frame with one row per
#'   observation and columns for the subject, the time and the state (named
#'   by `subject`, `time` and `state`), or a list with one element per
#'   subject, each a list of two vectors of equal length: the states observed
#'   and the times of the observations (the layout of the trajectories of
#'   [ctmcFit()], here read as snapshots and not as jumps).
#' @param subject,time,state Names of the columns of `data` (when it is a
#'   data frame) with the subject identifier, the observation time and the
#'   observed state.
#' @param states Optional character vector of the states of the chain, in the
#'   order wanted for the result. It must contain every observed state; states
#'   never observed may be added. Default: the observed states, sorted.
#' @param allowed Optional logical matrix, with one row and one column per
#'   state (in the order of `states`), `TRUE` for the instantaneous
#'   transitions \eqn{i \to j}{i -> j} that are possible. The diagonal is
#'   ignored. A row with no `TRUE` declares an absorbing state. Default: all
#'   transitions are possible, or those with a positive rate in `init` when
#'   it is given.
#' @param init Optional starting generator (a matrix by rows, with the states
#'   as names, or a [`ctmc`][ctmc-class] object). Default: a crude estimate
#'   that treats every observed change of state as a single jump.
#' @param maxIter Maximum number of iterations of the EM algorithm.
#' @param tol Convergence tolerance: the algorithm stops when the relative
#'   change of the log likelihood between two iterations is at most `tol`
#'   and no rate changes by more than `sqrt(tol)` times the largest exit
#'   rate.
#'   The default is small because the EM algorithm approaches the maximum
#'   slowly: a looser tolerance stops while the rates can still move in
#'   their fourth significant digit.
#' @param se Logical: compute standard errors of the rates (from a numerical
#'   Hessian of the log likelihood)?
#' @param name Optional name of the fitted chain.
#' @param deathExact Absorbing states whose time of entry is known exactly,
#'   typically death (the `deathexact` argument of \pkg{msm}): `NULL` or
#'   `FALSE` (the default: every observation is a panel snapshot), `TRUE`
#'   (all the absorbing states declared by `allowed`), or a character vector
#'   of states, each of which must be absorbing (a row of `allowed` with no
#'   `TRUE`). An observation in one of these states, following one in
#'   another state, is the time of the jump into it; see Details.
#'
#' @return An object of class `ctmcPanelFit`, a list with
#'   \describe{
#'     \item{`estimate`}{the fitted [`ctmc`][ctmc-class] object (generator by rows);}
#'     \item{`logLik`}{the maximized log likelihood;}
#'     \item{`iterations`, `converged`}{the number of EM iterations and
#'       whether the tolerance was reached;}
#'     \item{`se`}{the matrix of standard errors of the rates (`NA` for
#'       transitions that are not allowed, for estimates on the boundary,
#'       and when `se = FALSE`);}
#'     \item{`vcov`}{the covariance matrix of the free rates (named
#'       `"from->to"`), or `NULL` when `se = FALSE`;}
#'     \item{`allowed`}{the logical matrix of the transitions whose rates were estimated;}
#'     \item{`closed`}{the states that `allowed` lets the chain leave but whose
#'       rates were all estimated at zero, up to the tolerance of the
#'       algorithm (a character vector, usually empty): the expected number of
#'       exits is below 0.001 and the exit rate below `1e-4` times the
#'       largest one;}
#'     \item{`deathExact`}{the states whose entry times were treated as
#'       exact (a character vector, empty by default);}
#'     \item{`df`, `nobs`}{the number of free rates and of observed intervals;}
#'     \item{`intervals`}{the transition counts by interval length: a list with
#'       the distinct `lengths`, the array `counts` (from, to, length) of the
#'       panel intervals and the array `exact` of the same layout for the
#'       intervals that end with an exactly observed entry into a state of
#'       `deathExact` (all zero by default);}
#'     \item{`args`}{the names of the columns and the tolerances used, which
#'       [ctmcPanelProperties()] needs to refit the model.}
#'   }
#'   `logLik()`, `vcov()`, `coef()` (the free rates) and `print()` methods are
#'   available, so `AIC()` and `BIC()` work too.
#'
#' @details The likelihood is conditional on the first observation of each
#'   subject, as in the \pkg{msm} package: an interval of length \eqn{d}
#'   from state \eqn{a} to state \eqn{b} contributes \eqn{P(d)_{ab}}, with
#'   \eqn{P(d) = \exp(Qd)}. It is maximized by the EM algorithm of Bladt and
#'   Sorensen (2005). With complete paths the estimate would be
#'   \eqn{\hat q_{ij} = N_{ij} / T_i}, the number of jumps from \eqn{i} to
#'   \eqn{j} over the time spent in \eqn{i}; the E-step replaces \eqn{N_{ij}}
#'   and \eqn{T_i} by their expectations given the observations, and the
#'   M-step takes their ratio. For all the intervals of one length the
#'   expectations are a block of a single matrix exponential of order
#'   \eqn{2n} (Van Loan 1978), computed in C++ with Armadillo, so the cost of
#'   an iteration grows with the number of distinct interval lengths, not
#'   with the number of observations. Rates that start at zero stay at zero,
#'   which is how `allowed` is enforced. Each iteration increases the
#'   likelihood; the algorithm can be slow when some rate tends to zero.
#'
#'   The standard errors come from the numerical Hessian of the log
#'   likelihood with respect to the logarithms of the free rates (with
#'   [stats::optimHess()]), transformed to the rates by the delta method; they
#'   are `NA` for rates on the boundary, where the normal approximation fails:
#'   those below `1e-8` times the largest rate, or so small that the data say
#'   nothing about their logarithm beyond rounding error. The errors of the
#'   other rates are then those of the model with these rates held fixed. No
#'   standard errors are given, with a warning, when the algorithm has not
#'   converged or when the observed information of the other rates is not
#'   positive definite.
#'
#'   With `deathExact`, an interval of length \eqn{d} from state \eqn{a}
#'   that ends with the entry into an absorbing state \eqn{b} of
#'   `deathExact` contributes instead the density of the time of the jump:
#'   the chain is in some unknown state \eqn{k \neq b}{k != b} just before
#'   \eqn{d} and then jumps to \eqn{b}, so the contribution is
#'   \deqn{\sum_{k \neq b} P(d)_{ak} q_{kb} = (P(d) Q)_{ab},}{sum_{k != b}
#'   P(d)[a, k] q[k, b] = (P(d) Q)[a, b],} as for the observations of type 3
#'   (`deathexact`) of \pkg{msm}. In the EM algorithm the expectations over
#'   \eqn{[0, d)} keep the same form, with the column of \eqn{Q} into \eqn{b}
#'   in place of the indicator of the final state, and the final jump adds
#'   its expected origin to the jump counts. Intervals between two
#'   observations in the same absorbing state carry no information and are
#'   treated as usual. The likelihood, its maximum and `logLik` change with
#'   `deathExact`, so fits with and without it are not comparable by
#'   likelihood.
#'
#'   Censored states (an observation known only to be in one of several
#'   states), exact times of entry into non-absorbing states and covariates,
#'   which \pkg{msm} handles, are not supported.
#'
#' @references
#' Bladt, M. and Sorensen, M. (2005). Statistical inference for discretely
#' observed Markov jump processes. *Journal of the Royal Statistical Society:
#' Series B*, 67(3), 395-410.
#'
#' Kalbfleisch, J. D. and Lawless, J. F. (1985). The analysis of panel data
#' under a Markov assumption. *Journal of the American Statistical
#' Association*, 80(392), 863-871.
#'
#' Van Loan, C. F. (1978). Computing integrals involving the matrix
#' exponential. *IEEE Transactions on Automatic Control*, 23(3), 395-404.
#'
#' Jackson, C. H. (2011). Multi-state models for panel data: the msm package
#' for R. *Journal of Statistical Software*, 38(8), 1-29.
#'
#' @family continuous time Markov chains
#' @seealso [ctmcFit()] for exactly observed paths, [freq2Generator()] for a
#'   single matrix of transition frequencies over a fixed period.
#' @examples
#' # an illness-death model observed at irregular visits
#' Q <- matrix(c(-0.3, 0.2, 0.1,
#'                0.1, -0.4, 0.3,
#'                0,    0,   0), 3, byrow = TRUE,
#'             dimnames = list(c("healthy", "ill", "dead"), c("healthy", "ill", "dead")))
#' set.seed(1)
#' visits <- do.call(rbind, lapply(1:100, function(id) {
#'   times <- cumsum(c(0, runif(5, 0.5, 2)))
#'   state <- character(length(times))
#'   state[1] <- "healthy"
#'   for (k in seq_along(times)[-1]) {
#'     P <- expm::expm(Q * (times[k] - times[k - 1]))
#'     state[k] <- sample(colnames(Q), 1, prob = P[state[k - 1], ])
#'   }
#'   data.frame(subject = id, time = times, state = state)
#' }))
#' allowed <- Q > 0
#' fit <- ctmcFitPanel(visits, states = colnames(Q), allowed = allowed)
#' fit
#' fit$se
#'
#' # when the time of death is recorded exactly, the visit in "dead" is at
#' # that time (here, for illustration, moved back by a random amount)
#' deaths <- visits
#' set.seed(2)
#' firstDead <- deaths$state == "dead" & !duplicated(deaths[c("subject", "state")])
#' deaths$time[firstDead] <- deaths$time[firstDead] - runif(sum(firstDead), 0, 0.4)
#' fitExact <- ctmcFitPanel(deaths, states = colnames(Q), allowed = allowed,
#'                          deathExact = "dead")
#' fitExact
#' @export
ctmcFitPanel <- function(data, subject = "subject", time = "time", state = "state",
                         states = NULL, allowed = NULL, init = NULL, maxIter = 10000L,
                         tol = 1e-12, se = TRUE, name = "", deathExact = NULL) {
  # Step 1: the observations of each subject, as a list of list(states, times)
  # sorted by time.
  panels <- .panelSubjects(data, subject, time, state)

  # Step 2: the states and the pattern of allowed transitions.
  observed <- sort(unique(unlist(lapply(panels, `[[`, 1L))))
  if (is.null(states)) {
    states <- observed
  } else {
    states <- as.character(states)
    if (anyNA(states) || anyDuplicated(states) || !all(observed %in% states)) {
      stop("'states' must be distinct and contain every observed state.")
    }
  }
  n <- length(states)
  if (n < 2L) stop("at least two states are needed.")
  if (!is.null(init)) {
    if (is(init, "ctmc")) {
      init <- if (init@byrow) init@generator else t(init@generator)
    }
    init <- .alignedMatrix(init, states, "init")
    if (any(!is.finite(init)) || any(init[row(init) != col(init)] < 0) ||
        any(abs(rowSums(init)) > 1e-8 * pmax(1, rowSums(abs(init))))) {
      stop("'init' must be a generator: non-negative off-diagonal rates, rows summing to 0.")
    }
  }
  if (is.null(allowed)) {
    allowed <- if (is.null(init)) matrix(TRUE, n, n) else init > 0
  } else {
    if (!is.matrix(allowed) || !is.logical(allowed) || anyNA(allowed)) {
      stop("'allowed' must be a logical matrix without NA.")
    }
    allowed <- .alignedMatrix(allowed, states, "allowed")
  }
  diag(allowed) <- FALSE
  dimnames(allowed) <- list(states, states)
  deathExact <- .deathExactStates(deathExact, states, allowed)

  # Step 3: the observed intervals, grouped by length. counts[a, b, k] is the
  # number of intervals of length lengths[k] from state a to state b.
  from <- unlist(lapply(panels, function(p) match(p[[1]][-length(p[[1]])], states)))
  to <- unlist(lapply(panels, function(p) match(p[[1]][-1L], states)))
  len <- unlist(lapply(panels, function(p) diff(p[[2]])))
  if (!length(len)) stop("every subject has a single observation: no interval to fit.")
  lengths <- sort(unique(len))
  slot <- match(len, lengths)
  # intervals that end with the exactly observed entry into a state of
  # deathExact (from another state) go to `exact`, the others to `counts`
  isExact <- to %in% match(deathExact, states) & from != to
  cells <- from + n * (to - 1L) + n * n * (slot - 1L)
  nbins <- n * n * length(lengths)
  counts <- exact <- array(0, c(n, n, length(lengths)), dimnames = list(states, states, NULL))
  # cell index of (from, to, slot) in the array, counted by tabulate()
  counts[] <- tabulate(cells[!isExact], nbins = nbins)
  exact[] <- tabulate(cells[isExact], nbins = nbins)
  # an observed transition must be reachable through allowed jumps
  reach <- .reachable(allowed)
  impossible <- apply(counts + exact, c(1, 2), sum) > 0 & !reach
  if (any(impossible)) {
    k <- which(impossible, arr.ind = TRUE)[1, ]
    stop("the observed transition ", states[k[1]], " -> ", states[k[2]],
         " is impossible with the allowed transitions.")
  }

  # Step 4: the starting generator. The crude estimate counts each observed
  # change of state a -> b as one jump and divides by the time observed in a
  # (the total length of the intervals that start in a). Allowed rates get a
  # small positive start, since a rate that starts at zero stays at zero.
  if (is.null(init)) {
    exposure <- as.vector(tapply(len, factor(from, levels = seq_len(n)), sum))
    exposure[is.na(exposure) | exposure == 0] <- mean(len)
    changes <- apply(counts + exact, c(1, 2), sum)
    diag(changes) <- 0
    Q <- (changes + 0.5) / exposure
    Q[!allowed] <- 0
  } else {
    Q <- unname(init)
    Q[!allowed] <- 0
    diag(Q) <- 0
    if (any(allowed & Q <= 0)) {
      stop("'init' must have a positive rate for every allowed transition.")
    }
  }
  diag(Q) <- -rowSums(Q)

  # Step 5: EM iterations (E-step in C++, src/ctmcPanelEM.cpp).
  logLik <- -Inf
  converged <- FALSE
  iter <- 0L
  step <- Inf      # largest change of a rate in the last iteration
  repeat {
    e <- .ctmcPanelEStepRcpp(Q, lengths, counts, exact)
    if (!is.finite(e$logLik)) {
      stop("an observed transition has probability zero under the current rates; ",
           "check 'allowed' or supply 'init'.")
    }
    # stop when both the log likelihood and the rates have settled: the EM
    # algorithm converges linearly, and on a flat likelihood the rates can
    # still drift after the log likelihood has stopped changing
    if (iter > 0L && abs(e$logLik - logLik) <= tol * (abs(logLik) + tol) &&
        step <= sqrt(tol) * max(abs(diag(Q)))) {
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
    # M-step: rate = expected jumps / expected time; a state with no expected
    # time keeps its rates (it is never visited under the current estimate).
    times <- pmax(as.numeric(e$times), 0)
    newQ <- e$jumps / ifelse(times > 0, times, 1)
    keep <- times <= 0
    newQ[keep, ] <- Q[keep, ]
    newQ[!allowed] <- 0
    diag(newQ) <- 0
    diag(newQ) <- -rowSums(newQ)
    step <- max(abs(newQ - Q))
    Q <- newQ
  }
  if (!converged) warning("the EM algorithm did not converge in ", maxIter, " iterations.")
  dimnames(Q) <- list(states, states)
  # a state left without exits is absorbing in the estimate, which changes the
  # meaning of a time to absorption
  closed <- .closedByEstimate(Q, allowed, as.numeric(e$times))
  stuck <- closed[diag(Q)[closed] == 0]
  almost <- setdiff(closed, stuck)
  if (length(almost)) {
    warning("every rate of leaving ", paste(almost, collapse = ", "), " was estimated at zero up to ",
            "the tolerance of the algorithm, although the model lets the chain leave it. The value ",
            "left is arbitrary, and so is meanAbsorptionTime() of the estimate if it depends on it.")
  }
  if (length(stuck)) {
    warning("every rate of leaving ", paste(stuck, collapse = ", "), " was estimated at zero, so ",
            "it is absorbing in the estimate, although the model lets the chain leave it. ",
            "meanAbsorptionTime() of the estimate gives the time to any absorbing state, this one ",
            "included: the time to the others can be infinite.")
  }

  # Step 6: standard errors from the Hessian of the log likelihood in the
  # logarithms of the free rates, then the delta method for the rates.
  free <- which(allowed)
  labels <- paste(states[row(Q)[free]], states[col(Q)[free]], sep = "->")
  seMatrix <- matrix(NA_real_, n, n, dimnames = list(states, states))
  V <- NULL
  if (se && length(free)) {
    rates <- Q[free]
    interior <- rates > 1e-8 * max(rates)
    V <- matrix(NA_real_, length(free), length(free), dimnames = list(labels, labels))
    if (!converged) {
      warning("no standard errors: they need the maximum of the likelihood, which was not reached.")
    } else if (any(interior)) {
      idx <- free[interior]
      ll <- function(logRate) {
        G <- Q
        G[idx] <- exp(logRate)
        diag(G) <- 0
        diag(G) <- -rowSums(G)
        .ctmcPanelLogLikRcpp(unname(G), lengths, counts, exact)
      }
      h <- 1e-4
      H <- stats::optimHess(log(Q[idx]), ll, control = list(ndeps = rep(h, length(idx))))
      # rounding error of the second differences of the log likelihood
      noise <- .Machine$double.eps * max(1, abs(logLik)) / h^2
      # a rate on its way to zero, about whose logarithm the data say nothing,
      # is on the boundary too: it is left out and the others keep their errors
      informed <- is.finite(diag(H)) & abs(diag(H)) > noise * length(idx)
      if (any(!informed) && any(informed)) {
        idx <- idx[informed]
        interior[interior] <- informed
        H <- H[informed, informed, drop = FALSE]
      }
      inverse <- .inverseInformation(-H, noise)
      Vlog <- inverse$inverse
      if (!is.null(Vlog)) {
        Vrate <- Vlog * tcrossprod(Q[idx])    # delta method: d rate / d log rate = rate
        V[interior, interior] <- Vrate
        seMatrix[idx] <- sqrt(diag(Vrate))
      } else {
        warning("the observed information is ", inverse$problem, ": no standard errors.")
      }
    }
  }

  chain <- new("ctmc", generator = Q, states = states, byrow = TRUE, name = name)
  structure(list(estimate = chain, logLik = logLik, iterations = iter, converged = converged,
                 se = seMatrix, vcov = V, allowed = allowed, closed = closed, deathExact = deathExact,
                 df = length(free), nobs = length(len),
                 intervals = list(lengths = lengths, counts = counts, exact = exact),
                 args = list(subject = subject, time = time, state = state,
                             maxIter = maxIter, tol = tol)),
            class = "ctmcPanelFit")
}

# States that the model lets the chain leave but whose rates were all estimated at
# zero. `Q` is the estimate by rows and `times` the expected time spent in each
# state. The EM algorithm rarely reaches zero: it stops at some small rate that
# depends on its tolerance. An observed exit makes the expected number of exits,
# rate * time, of order 1, however slow the rate is, so a state is closed when
# that number is negligible. The rate must be small too: a state that the chain
# hardly visits has few exits with any rate.
.closedByEstimate <- function(Q, allowed, times) {
  rate <- pmax(-diag(Q), 0)
  rownames(Q)[rowSums(allowed) > 0 & (rate == 0 | (rate * times < 1e-3 & rate < 1e-4 * max(rate)))]
}

# Inverse of an observed information matrix, or the reason why it has no valid
# one. A covariance matrix must be positive definite: positive variances on the
# diagonal of the inverse are not enough. `noise` is the size of the rounding
# error in the entries of `info`; eigenvalues within it cannot be told from zero.
.inverseInformation <- function(info, noise = 0) {
  if (any(!is.finite(info))) return(list(inverse = NULL, problem = "not finite"))
  info <- (info + t(info)) / 2
  e <- eigen(info, symmetric = TRUE)
  floor <- max(noise * nrow(info), .Machine$double.eps * nrow(info) * max(abs(e$values)))
  smallest <- min(e$values)
  if (smallest < -floor) {
    return(list(inverse = NULL, problem = "not positive definite (the estimate is not a regular maximum)"))
  }
  if (smallest <= floor) return(list(inverse = NULL, problem = "singular to working precision"))
  inverse <- e$vectors %*% (t(e$vectors) / e$values)
  list(inverse = (inverse + t(inverse)) / 2, problem = NULL)
}

# The states of `deathExact` (see ctmcFitPanel()) as a character vector,
# checked to be absorbing under `allowed`.
.deathExactStates <- function(deathExact, states, allowed) {
  absorbing <- states[rowSums(allowed) == 0]
  if (is.null(deathExact) || identical(deathExact, FALSE)) return(character(0))
  if (identical(deathExact, TRUE)) {
    if (!length(absorbing)) {
      stop("'deathExact = TRUE' but no state is absorbing: declare the absorbing ",
           "states with 'allowed'.")
    }
    return(absorbing)
  }
  if (!is.character(deathExact) || anyNA(deathExact) || !length(deathExact)) {
    stop("'deathExact' must be NULL, TRUE, FALSE or a character vector of states.")
  }
  deathExact <- unique(deathExact)
  unknown <- setdiff(deathExact, states)
  if (length(unknown)) stop("'deathExact' names unknown state(s): ", paste(unknown, collapse = ", "), ".")
  transient <- setdiff(deathExact, absorbing)
  if (length(transient)) {
    stop("the states of 'deathExact' must be absorbing (a row of 'allowed' with no TRUE): ",
         paste(transient, collapse = ", "), ".")
  }
  states[states %in% deathExact]
}

# The observations of each subject as list(states, times), sorted by time,
# from a data frame or a list of list(states, times). Simultaneous
# observations are an error.
.panelSubjects <- function(data, subject, time, state) {
  if (is.data.frame(data)) {
    missingCols <- setdiff(c(subject, time, state), names(data))
    if (length(missingCols)) {
      stop("data has no column(s) ", paste(missingCols, collapse = ", "), ".")
    }
    if (anyNA(data[[subject]]) || anyNA(data[[time]]) || anyNA(data[[state]])) {
      stop("data must not contain NA subjects, times or states.")
    }
    panels <- lapply(split(seq_len(nrow(data)), data[[subject]], drop = TRUE), function(rows) {
      list(as.character(data[[state]][rows]), as.double(data[[time]][rows]))
    })
  } else if (is.list(data)) {
    ok <- vapply(data, function(p) {
      is.list(p) && length(p) == 2L && is.atomic(p[[1]]) && is.numeric(p[[2]]) &&
        length(p[[1]]) == length(p[[2]]) && length(p[[1]]) >= 1L
    }, logical(1))
    if (!length(data) || !all(ok)) {
      stop("data must be a data frame or a list of list(states, times), one per subject.")
    }
    panels <- lapply(data, function(p) list(as.character(p[[1]]), as.double(p[[2]])))
  } else {
    stop("data must be a data frame or a list of list(states, times), one per subject.")
  }
  lapply(panels, function(p) {
    if (anyNA(p[[1]]) || any(!is.finite(p[[2]]))) stop("states and times must not be NA or infinite.")
    o <- order(p[[2]])
    s <- p[[1]][o]
    t <- p[[2]][o]
    if (any(diff(t) == 0)) stop("a subject has two observations at the same time.")
    list(s, t)
  })
}

# A square matrix reordered to `states`: by its dimnames when it has them,
# otherwise it must already be in that order.
.alignedMatrix <- function(M, states, what) {
  n <- length(states)
  if (!is.matrix(M) || nrow(M) != n || ncol(M) != n) {
    stop("'", what, "' must be a ", n, " x ", n, " matrix (one row and column per state).")
  }
  if (!is.null(rownames(M)) && !is.null(colnames(M))) {
    if (!setequal(rownames(M), states) || !setequal(colnames(M), states)) {
      stop("the names of '", what, "' must be the states.")
    }
    M <- M[states, states, drop = FALSE]
  }
  M
}

# reach[i, j]: state j can be reached from state i through allowed jumps
# (or j = i).
.reachable <- function(allowed) {
  n <- nrow(allowed)
  reach <- allowed | diag(n) > 0
  repeat {
    nextReach <- reach | (reach %*% reach) > 0
    if (all(nextReach == reach)) return(reach)
    reach <- nextReach
  }
}

#' @method print ctmcPanelFit
#' @export
print.ctmcPanelFit <- function(x, digits = 4, ...) {
  cat(sprintf("Continuous time Markov chain fitted to panel data (%d intervals, %d free rates)\n",
              x$nobs, x$df))
  cat(sprintf("Log likelihood: %.*f (%s after %d EM iterations)\n", digits, x$logLik,
              if (x$converged) "converged" else "not converged", x$iterations))
  if (length(x$deathExact)) {
    cat("Exact times of entry into:", paste(x$deathExact, collapse = ", "), "\n")
  }
  cat("\n")
  cat("Generator:\n")
  print(round(x$estimate@generator, digits))
  invisible(x)
}

#' @method logLik ctmcPanelFit
#' @export
logLik.ctmcPanelFit <- function(object, ...) {
  structure(object$logLik, df = object$df, nobs = object$nobs, class = "logLik")
}

#' @method vcov ctmcPanelFit
#' @export
vcov.ctmcPanelFit <- function(object, ...) object$vcov

#' @method coef ctmcPanelFit
#' @export
coef.ctmcPanelFit <- function(object, ...) {
  Q <- object$estimate@generator
  free <- which(object$allowed)
  stats::setNames(Q[free], paste(rownames(Q)[row(Q)[free]], colnames(Q)[col(Q)[free]], sep = "->"))
}
