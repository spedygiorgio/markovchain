# Delta method standard errors and confidence intervals for properties of an estimated chain:
# the asymptotic counterpart of bootstrapProperties(), for discrete and continuous time chains.

# Built-in statistics of a continuous time chain.
.deltaBuiltinsCTMC <- function() {
  list(
    steadyStates = function(C) {
      ss <- steadyStates(C)
      if (is.null(ss) || nrow(ss) != 1L) stop("more than one stationary distribution")
      stats::setNames(as.numeric(ss), C@states)
    },
    meanAbsorptionTime = function(C) meanAbsorptionTime(C),
    absorptionProbabilities = function(C) .flattenMatrix(absorptionProbabilities(C))
  )
}

# Sufficient statistics of a continuous time chain (transition counts and total holding times) from
# list(transitions = , holdingTimes = ), from one trajectory list(states, times) as in ctmcFit(), or
# from a list of trajectories. The time of the last state of a trajectory is not observed.
.ctmcSufficient <- function(data, possibleStates) {
  if (!is.list(data)) {
    stop("for model = \"ctmc\", data must be a trajectory list(states, times), a list of ",
         "trajectories, or list(transitions = , holdingTimes = ).")
  }
  if (all(c("transitions", "holdingTimes") %in% names(data))) {
    N <- data$transitions
    Tt <- data$holdingTimes
    if (!is.matrix(N) || is.null(rownames(N)) || !identical(rownames(N), colnames(N)) ||
        any(!is.finite(N)) || any(N < 0)) {
      stop("'transitions' must be a square matrix of counts with the states as row and column names.")
    }
    if (!is.numeric(Tt) || is.null(names(Tt)) || !setequal(names(Tt), rownames(N)) ||
        any(!is.finite(Tt)) || any(Tt < 0)) {
      stop("'holdingTimes' must be non-negative times named by the states of 'transitions'.")
    }
    stateNames <- union(rownames(N), as.character(possibleStates))
    counts <- matrix(0, length(stateNames), length(stateNames),
                     dimnames = list(stateNames, stateNames))
    counts[rownames(N), colnames(N)] <- N
    diag(counts) <- 0
    times <- stats::setNames(numeric(length(stateNames)), stateNames)
    times[names(Tt)] <- Tt
    return(list(counts = counts, times = times))
  }
  isTrajectory <- function(x) {
    is.list(x) && length(x) == 2L && is.atomic(x[[1]]) && is.numeric(x[[2]]) &&
      length(x[[1]]) == length(x[[2]]) && length(x[[1]]) >= 2L
  }
  trajectories <- if (isTrajectory(data)) list(data) else data
  if (!length(trajectories) || !all(vapply(trajectories, isTrajectory, logical(1)))) {
    stop("for model = \"ctmc\", data must be a trajectory list(states, times) with at least two ",
         "states, a list of such trajectories, or list(transitions = , holdingTimes = ).")
  }
  for (tr in trajectories) {
    if (anyNA(tr[[1]]) || anyNA(tr[[2]]) || any(diff(tr[[2]]) < 0)) {
      stop("the times of a trajectory must be increasing and the states not missing.")
    }
  }
  stateNames <- sort(unique(c(unlist(lapply(trajectories, function(tr) as.character(tr[[1]]))),
                              as.character(possibleStates))))
  counts <- matrix(0, length(stateNames), length(stateNames),
                   dimnames = list(stateNames, stateNames))
  times <- stats::setNames(numeric(length(stateNames)), stateNames)
  for (tr in trajectories) {
    s <- as.character(tr[[1]])
    m <- length(s)
    hold <- diff(tr[[2]])
    for (k in seq_len(m - 1L)) {
      times[s[k]] <- times[s[k]] + hold[k]
      if (s[k] != s[k + 1L]) counts[s[k], s[k + 1L]] <- counts[s[k], s[k + 1L]] + 1
    }
  }
  list(counts = counts, times = times)
}

#' Delta method confidence intervals for properties of an estimated chain
#'
#' @description Estimates a discrete or continuous time Markov chain from
#'   data by maximum likelihood and gives asymptotic (delta method) standard
#'   errors, covariances and Wald confidence intervals for smooth functions
#'   of it: the stationary distribution, the mean absorption times, the
#'   absorption probabilities, Kemeny's constant, the entropy rate, or any
#'   function of the chain. It is the fast, asymptotic counterpart of
#'   [bootstrapProperties()], and also covers continuous time chains.
#'
#' @param data For `model = "dtmc"`: an observed sequence, a list of
#'   independent sequences, or a square matrix of transition counts with the
#'   states as row and column names. For `model = "ctmc"`: one trajectory as
#'   in [ctmcFit()], `list(states, times)` (the states visited and the times
#'   at which they were entered; the time spent in the last state is not
#'   observed), a list of such trajectories, or the sufficient statistics
#'   `list(transitions = , holdingTimes = )`: a matrix of the numbers of
#'   jumps between states and the total time spent in each state.
#' @param statistics Either a character vector of built-in statistics or a
#'   named list whose elements are such names or functions of the chain (a
#'   `markovchain` or a `ctmc` object) returning a numeric vector of fixed
#'   length. Built-in for `"dtmc"`: `"steadyStates"` (the default),
#'   `"meanAbsorptionTime"`, `"absorptionProbabilities"`, `"kemenyConstant"`,
#'   `"entropyRate"`, `"slem"`, `"spectralGap"`, `"relaxationTime"`; for
#'   `"ctmc"`: `"steadyStates"`, `"meanAbsorptionTime"`,
#'   `"absorptionProbabilities"`. Absorption probabilities are flattened and
#'   named `"from->to"`.
#' @param model `"dtmc"` (default) or `"ctmc"`.
#' @param level The confidence level.
#' @param possibleStates Optional states to include even if not observed.
#' @param jacobianMethod Auto uses analytical derivatives for steadyStates,
#'   meanAbsorptionTime, absorptionProbabilities, entropyRate and kemenyConstant
#'   where available, and central differences for other or custom statistics.
#'   Analytic rejects unsupported statistics. Numeric forces central differences.
#' @param absorbing Optional states known to be absorbing: their rows are
#'   fixed, not estimated, so data that stop at absorption can be used.
#'   They must not be left in the data. Every other state must be left at
#'   least once.
#'
#' @details In discrete time the estimate is \eqn{\hat P_{ij} = n_{ij} /
#'   n_i}; the rows are asymptotically independent and normal, row \eqn{i}
#'   with covariance \eqn{(\mathrm{diag}(p_i) - p_i p_i^\top) / n_i} (Anderson
#'   and Goodman 1957). In continuous time the estimate of a rate is
#'   \eqn{\hat q_{ij} = n_{ij} / T_i}, the number of jumps from \eqn{i} to
#'   \eqn{j} over the time spent in \eqn{i}; the rates are asymptotically
#'   independent and normal with variances \eqn{q_{ij} / E[T_i]}, estimated by
#'   \eqn{n_{ij} / T_i^2} (Albert 1962). For a statistic \eqn{g}, the delta
#'   method gives the covariance \eqn{J \Sigma J^\top}, where \eqn{\Sigma} is
#'   the covariance of the estimated parameters and \eqn{J} the Jacobian of
#'   \eqn{g} with respect to them, and the interval \eqn{\hat g \pm z
#'   \hat\sigma}.
#'
#'   The Jacobian uses positive entries in column-major order. Zero counts
#'   are held fixed, so uncertainty about unobserved edges is excluded.
#'   Discrete rows are normalized, giving direction e_j minus the fitted row.
#'   Numerical derivatives use a relative step of 0.000006.
#'
#'   The intervals are asymptotic: they assume many observed transitions out
#'   of every state, and a statistic that is a smooth function of the chain
#'   near the estimate (the second largest eigenvalue modulus, and so the
#'   spectral gap and the relaxation time, is not smooth where two
#'   eigenvalues share it). For positive quantities with skewed sampling
#'   distributions, such as mean absorption times from few observations, the
#'   bootstrap may be more accurate.
#'
#' @return An object of class `"markovchainDeltaMethod"`: a list with
#'   `estimate`, `se`, `ci` (a matrix of lower and upper limits), `vcov` (the
#'   estimated covariance matrix of the statistics), `jacobian`, `chain` (the
#'   estimated `markovchain` or `ctmc`), `counts` (and `holdingTimes` for a
#'   `ctmc`), `model` and `level`.
#'
#' @references Anderson, T. W. and Goodman, L. A. (1957). Statistical
#'   inference about Markov chains. \emph{The Annals of Mathematical
#'   Statistics}, 28(1), 89-110.
#'
#'   Albert, A. (1962). Estimating the infinitesimal generator of a
#'   continuous time, finite state Markov process. \emph{The Annals of
#'   Mathematical Statistics}, 33(2), 727-753.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @seealso [bootstrapProperties()], [steadyStates()],
#'   [meanAbsorptionTime()], [absorptionProbabilities()]
#' @examples
#' data(rain)
#' deltaMethodProperties(rain$rain)
#' deltaMethodProperties(rain$rain, statistics = c("steadyStates", "kemenyConstant"))
#'
#' # sequences that stop when a customer churns (absorbing state "churn")
#' set.seed(1)
#' P <- matrix(c(0.7, 0.2, 0.1,
#'               0.3, 0.6, 0.1,
#'               0, 0, 1), 3, byrow = TRUE,
#'             dimnames = list(c("basic", "premium", "churn"), c("basic", "premium", "churn")))
#' customers <- new("markovchain", transitionMatrix = P)
#' paths <- lapply(1:200, function(i) {
#'   s <- rmarkovchain(30, customers, t0 = "basic", include.t0 = TRUE)
#'   s[seq_len(match("churn", s, nomatch = length(s)))]
#' })
#' deltaMethodProperties(paths, statistics = "meanAbsorptionTime", absorbing = "churn")
#'
#' # continuous time: a trajectory as in ctmcFit()
#' traj <- list(c("a", "b", "c", "a", "b", "a", "c", "b", "c", "a"),
#'              c(0, 0.8, 2.1, 2.4, 4, 5, 5.9, 8.2, 9, 9.7))
#' deltaMethodProperties(traj, model = "ctmc")
#' @export
deltaMethodProperties <- function(data, statistics = "steadyStates", model = c("dtmc", "ctmc"),
                                  level = 0.95, possibleStates = character(),
                                  absorbing = character(),
                                  jacobianMethod = c("auto", "analytic", "numeric")) {
  jacobianMethod <- match.arg(jacobianMethod)
  model <- match.arg(model)
  if (length(level) != 1L || !is.numeric(level) || !is.finite(level) ||
      level <= 0 || level >= 1) {
    stop("level must be a single number strictly between 0 and 1.")
  }
  builtins <- if (model == "dtmc") {
    b <- .bootstrapBuiltins(epsilon = 0.25)
    b[setdiff(names(b), "mixingTime")]   # an integer: not differentiable
  } else {
    .deltaBuiltinsCTMC()
  }
  parsed <- .parseStatistics(statistics, builtins)
  statistics <- parsed$statistics
  analytic <- parsed$builtinName %in% c("steadyStates", "meanAbsorptionTime",
                                       "absorptionProbabilities", "entropyRate",
                                       "kemenyConstant")
  if (jacobianMethod == "analytic" && !all(analytic))
    stop("No analytical Jacobian for ", paste(names(statistics)[!analytic], collapse = ", "))
  if (jacobianMethod == "numeric") analytic[] <- FALSE
  absorbing <- as.character(absorbing)

  if (model == "dtmc") {
    counts <- .applyAbsorbing(.countsFromData(data, possibleStates)$counts, absorbing)
    stateNames <- rownames(counts)
    departures <- rowSums(counts)
    if (any(departures == 0)) {
      stop("the state(s) ", paste(stateNames[departures == 0], collapse = ", "),
           " are never left in the data, so their transitions cannot be estimated ",
           "(declare them in 'absorbing' if they are absorbing).")
    }
    P <- counts / departures
    # free parameters: the positive entries of the estimated rows
    free <- which(P > 0 & !(row(P) %in% match(absorbing, stateNames)))
    theta <- P[free]
    # covariance: block diagonal by rows, (diag(p) - p p') / n_i restricted to the free entries
    rowOf <- row(P)[free]
    Sigma <- outer(seq_along(free), seq_along(free), function(a, b) {
      same <- rowOf[a] == rowOf[b]
      ifelse(same, (ifelse(a == b, theta[a], 0) - theta[a] * theta[b]) / departures[rowOf[a]], 0)
    })
    makeChain <- function(th) {
      Pt <- P
      Pt[free] <- th
      new("markovchain", states = stateNames, byrow = TRUE,
          transitionMatrix = Pt / rowSums(Pt), name = "Estimate")
    }
    extra <- list(counts = counts)
  } else {
    suff <- .ctmcSufficient(data, possibleStates)
    counts <- suff$counts
    times <- suff$times
    stateNames <- rownames(counts)
    unknown <- setdiff(absorbing, stateNames)
    if (length(unknown)) {
      stop("the absorbing state(s) ", paste(unknown, collapse = ", "), " are not states of the data.")
    }
    departures <- rowSums(counts)
    if (any(departures[absorbing] > 0)) {
      stop("the state(s) ", paste(absorbing[departures[absorbing] > 0], collapse = ", "),
           " are declared absorbing but are left in the data.")
    }
    neverLeft <- setdiff(stateNames[departures == 0], absorbing)
    if (length(neverLeft)) {
      stop("the state(s) ", paste(neverLeft, collapse = ", "),
           " are never left in the data, so their rates cannot be estimated ",
           "(declare them in 'absorbing' if they are absorbing).")
    }
    if (any(times[departures > 0] <= 0)) {
      stop("every state that is left must have a positive holding time.")
    }
    Q <- counts
    Q[departures > 0, ] <- counts[departures > 0, , drop = FALSE] / times[departures > 0]
    free <- which(Q > 0)
    theta <- Q[free]
    # independent rates with variances n_ij / T_i^2
    Sigma <- diag(counts[free] / times[row(Q)[free]]^2, nrow = length(free))
    makeChain <- function(th) {
      Qt <- Q
      Qt[free] <- th
      diag(Qt) <- -rowSums(Qt)
      new("ctmc", states = stateNames, byrow = TRUE, generator = Qt, name = "Estimate")
    }
    extra <- list(counts = counts, holdingTimes = times)
  }

  chain <- makeChain(theta)
  evaluated <- .estimateStatistics(chain, statistics)
  estimate <- evaluated$estimate
  widths <- evaluated$widths
  labels <- evaluated$labels
  J <- matrix(0, length(estimate), length(theta), dimnames = list(labels, NULL))
  group <- rep(seq_along(statistics), widths)
  for (m in which(analytic)) {
    result <- markovSensitivity(chain, parsed$builtinName[m])
    D <- result$jacobian
    # Match the built-in's output order even if it sorts transient states.
    own <- names(statistics[[m]](chain))
    if (!is.null(own) && length(own) > 1L) D <- D[own, , drop = FALSE]
    if (model == "dtmc") {
      # Pull back through row normalization. Column j moves along e_j - p_i.
      G <- matrix(0, nrow(D), length(free))
      par <- result$parameters
      index <- match(par$from, stateNames) + nrow(P) * (match(par$to, stateNames) - 1L)
      G[, match(index, free)] <- D
      for (idx in split(seq_along(free), rowOf)) {
        offset <- G[, idx, drop = FALSE] %*% theta[idx]
        G[, idx] <- G[, idx, drop = FALSE] - as.vector(offset)
      }
      D <- G
    }
    J[group == m, ] <- D
  }
  if (any(!analytic)) {
    evaluateAt <- function(th)
      .evaluateStatistics(makeChain(th), statistics[!analytic], widths[!analytic])
    for (k in seq_along(theta)) {
      h <- 6e-6 * theta[k]
      up <- down <- theta
      up[k] <- theta[k] + h
      down[k] <- theta[k] - h
      gUp <- evaluateAt(up)
      gDown <- evaluateAt(down)
      if (any(!is.finite(c(gUp, gDown))))
        stop("a statistic cannot be computed near the estimate, so it cannot be differentiated.")
      J[!analytic[group], k] <- (gUp - gDown) / (2 * h)
    }
  }
  V <- J %*% Sigma %*% t(J)
  dimnames(V) <- list(labels, labels)
  se <- sqrt(pmax(diag(V), 0))
  z <- stats::qnorm((1 + level) / 2)
  ci <- cbind(estimate - z * se, estimate + z * se)
  alpha <- 1 - level
  dimnames(ci) <- list(labels, c(sprintf("%g%%", 100 * alpha / 2),
                                 sprintf("%g%%", 100 * (1 - alpha / 2))))
  structure(c(list(estimate = estimate, se = stats::setNames(se, labels), ci = ci, vcov = V,
                   jacobian = J, chain = chain),
              extra, list(model = model, level = level)),
            class = "markovchainDeltaMethod")
}

#' Print delta method intervals for a Markov chain
#'
#' @param x A \code{"markovchainDeltaMethod"} object returned by
#'   \code{\link{deltaMethodProperties}}.
#' @param digits Number of significant digits.
#' @param ... Passed to \code{print}.
#' @return \code{x}, invisibly.
#' @method print markovchainDeltaMethod
#' @keywords internal
#' @export
print.markovchainDeltaMethod <- function(x, digits = 4, ...) {
  cat(sprintf("Delta method for a %s on %d states\n\n",
              if (x$model == "dtmc") "discrete time Markov chain" else
                "continuous time Markov chain", length(x$chain@states)))
  print(signif(cbind(estimate = x$estimate, se = x$se, x$ci), digits), ...)
  cat(sprintf("\nWald %g%% intervals.\n", 100 * x$level))
  invisible(x)
}
