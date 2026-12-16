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
  if (is.data.frame(data)) stop("exact trajectories required, not panel observations")
  if (!is.list(data)) {
    stop("for model = \"ctmc\", data must be a trajectory list(states, times), a list of ",
         "trajectories, or list(transitions = , holdingTimes = ).")
  }
  if (all(c("transitions", "holdingTimes") %in% names(data))) {
    if (anyDuplicated(names(data))) stop("duplicate CTMC sufficient statistics.")
    N <- data$transitions
    Tt <- data$holdingTimes
    .validateCounts(N)
    if (any(diag(N) != 0)) stop("CTMC jump counts must have zero diagonal.")
    if (!is.numeric(Tt) || !is.null(dim(Tt)) || is.null(names(Tt)) ||
        anyDuplicated(names(Tt)) || !setequal(names(Tt), rownames(N)) ||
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
    is.list(x) && !is.data.frame(x) && (length(x) == 2L ||
      (length(x) == 3L && identical(names(x)[3], "endTime"))) && is.atomic(x[[1]]) &&
      is.null(dim(x[[1]])) && is.numeric(x[[2]]) && is.null(dim(x[[2]])) &&
      length(x[[1]]) == length(x[[2]]) && length(x[[1]]) >= (if (length(x) == 3L) 1L else 2L)
  }
  trajectories <- if (isTrajectory(data)) list(data) else data
  if (!length(trajectories) || !all(vapply(trajectories, isTrajectory, logical(1)))) {
    stop("for model = \"ctmc\", data must be a trajectory list(states, times) with at least two ",
         "states, a list of such trajectories, or list(transitions = , holdingTimes = ).")
  }
  for (tr in trajectories) {
    states <- .stateLabels(tr[[1]], distinct = FALSE)
    if (any(!is.finite(tr[[2]]))) stop("trajectory times must be finite.")
    if (length(tr) == 3L) {
      end <- tr[[3]]
      if (!is.numeric(end) || length(end) != 1L || !is.finite(end) ||
          end < tr[[2]][length(states)] || anyDuplicated(names(tr)[nzchar(names(tr))]))
        stop("endTime must be finite and at least the last entry time.")
    }
    dt <- diff(as.double(tr[[2]]))
    if (any(!is.finite(dt)) || any(dt < 0)) stop("invalid trajectory time increments.")
    if (any(dt == 0 & states[-1L] != states[-length(states)])) {
      stop("simultaneous jumps are invalid under exact observation.")
    }
  }
  stateNames <- sort(unique(c(unlist(lapply(trajectories, function(tr) as.character(tr[[1]]))),
                              as.character(possibleStates))))
  counts <- matrix(0, length(stateNames), length(stateNames),
                   dimnames = list(stateNames, stateNames))
  times <- stats::setNames(numeric(length(stateNames)), stateNames)
  # Sufficient statistics of all the trajectories, without a loop over the
  # jumps (formerly an R loop that updated counts[s[k], s[k + 1]] and
  # times[s[k]] one jump at a time, by name).
  #
  # times: total time spent in each state. Every trajectory contributes,
  # in this order, its censored last holding time endTime - t_m (when it has
  # an endTime) and then its holding times t_{k+1} - t_k, each to the state
  # occupied. The contributions are listed in exactly the order in which
  # the former loop added them, and rowsum() adds them up sequentially in
  # double precision starting from 0 (src/main/unique.c), so the totals are
  # identical to the former ones bit for bit, not only up to rounding.
  code <- lapply(trajectories, function(tr) match(as.character(tr[[1]]), stateNames))
  value <- unlist(lapply(trajectories, function(tr) {
    m <- length(tr[[1]])
    c(if (length(tr) == 3L) as.double(tr[[3]] - tr[[2]][m]), diff(as.double(tr[[2]])))
  }))
  group <- unlist(Map(function(tr, x) {
    m <- length(x)
    c(if (length(tr) == 3L) x[m], x[-m])
  }, trajectories, code))
  if (length(value)) {
    total <- rowsum(value, group, reorder = FALSE)
    times[as.integer(rownames(total))] <- total[, 1L]
  }
  # counts: number of jumps i -> j (a repeated state is not a jump). Each
  # pair (from, to) gets the cell index from + n * (to - 1) of the n x n
  # matrix, and tabulate() counts the cells.
  from <- unlist(lapply(code, function(x) x[-length(x)]))
  to <- unlist(lapply(code, function(x) x[-1L]))
  jump <- from != to
  nS <- length(stateNames)
  counts[] <- tabulate(from[jump] + nS * (to[jump] - 1L), nbins = nS * nS)
  if (any(!is.finite(times))) stop("non-finite total holding time.")
  list(counts = counts, times = times, paths = trajectories)
}

.deltaZeros <- function(counts, absorbing, model, mask) {
  states <- rownames(counts)
  fixed <- row(counts) %in% match(absorbing, states)
  fixed <- matrix(fixed, nrow(counts), dimnames = dimnames(counts))
  if (model == "ctmc") diag(fixed) <- TRUE
  if (!is.null(mask)) {
    if (!is.matrix(mask) || !is.logical(mask) || anyNA(mask) ||
        !identical(dim(mask), dim(counts)) || !setequal(rownames(mask), states) ||
        !setequal(colnames(mask), states)) {
      stop("structuralZeros must be a logical matrix named by all states without NA.")
    }
    mask <- mask[states, states, drop = FALSE]
    if (any(mask & counts > 0) || (model == "dtmc" && any(diag(mask)[absorbing]))) {
      stop("structuralZeros conflicts with observed counts or absorbing self-loops.")
    }
    fixed <- fixed | mask
  }
  sampling <- counts == 0 & !fixed
  if (any(sampling)) {
    message(sum(sampling), " sampling zero(s) on the boundary. Wald inference may be unreliable.")
  }
  sampling
}

.checkSpectrum <- function(P) {
  mod <- sort(Mod(eigen(P, only.values = TRUE)$values), decreasing = TRUE)
  tol <- sqrt(.Machine$double.eps)
  if (length(mod) < 2L || mod[2] <= tol || sum(abs(mod - mod[2]) <= tol) > 1L) {
    warning("SLEM is near zero or has nearly tied eigenvalue moduli. Spectral statistics ",
            "may be non-differentiable and Wald inference unreliable.", call. = FALSE)
  }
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
#' @param transform Use identity, log (positive), or logit (interior probability),
#'   once or per output in order. Invalid domains warn and return missing limits.
#'   For exact CTMC paths a named third element endTime includes final exposure.
#' @param data For `model = "dtmc"`: an observed sequence, a list of
#'   independent sequences, or a square matrix of transition counts with the
#'   states as row and column names. For `model = "ctmc"`: one trajectory as
#'   in [ctmcFit()], `list(states, times)` (the states visited and the times
#'   at which they were entered; without endTime the last sojourn is not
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
#'   They must not be left in the data. Other states need outgoing DTMC counts
#'   or positive CTMC exposure.
#' @param structuralZeros Optional logical matrix with rows and columns named
#'   by all states in any order. TRUE marks transitions known to be impossible
#'   before observing the data. The default imposes only the absorbing rows
#'   and CTMC diagonal constraints.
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
#'   For the fitted chain, logLik gives the conditional path log likelihood
#'   given starting states, without count combinatorial factors. Degrees of
#'   freedom count allowed rates or row probabilities minus one per free
#'   DTMC row, retaining sampling zeros. AIC and BIC use these nominal
#'   counts. BIC uses DTMC transitions or independent CTMC paths. It is
#'   unavailable for aggregated CTMC data and uninformative for one path.
#'   Use comparable designs and regular models only. The vcov and confint
#'   methods concern the requested statistics on their original scale.
#'   By default confint uses the fitted confidence level.
#'   Supply transform to confint for all components before selecting parm.
#'
#'   The diagnostics list flags rare positive counts below five, fewer than
#'   five departures, and exit probabilities or rates at most 0.01 per
#'   chosen time unit. These thresholds are descriptive. A Jacobian singular
#'   value ratio above 1e8 can reflect redundant outputs or scaling. Inspect
#'   zero standard errors and boundary warnings before interpreting intervals.
#'   Neither transformations nor resampling guarantee valid boundary inference.
#'
#'   Counts must be finite non-negative integers with matching, unique,
#'   non-empty state names. CTMC jump counts exclude self-transitions.
#'   Use finite non-negative exposures named once per state, positive for
#'   each origin with jumps. Trajectories represent exact jump times,
#'   not panel observations. Times must be finite and nondecreasing.
#'   A state change requires positive elapsed time. Repeated observations
#'   of the same state add exposure without a jump.
#'
#'   A zero count on an allowed transition puts the estimate on the
#'   boundary. The plug-in variance there is zero and can understate
#'   uncertainty. Adding zero parameters to the Jacobian cannot restore
#'   regular Wald inference. Rare transitions can also give poor coverage.
#'   For built-in spectral statistics a warning flags near-zero SLEM
#'   or tied moduli within the square root of machine precision. This
#'   conservative diagnostic includes conjugate pairs and cannot establish
#'   differentiability. Check custom statistics separately.
#'
#'   Numerical Jacobian entries use central differences with relative steps of
#'   about \eqn{6 \times 10^{-6}} on positive estimated parameters only. A perturbed transition matrix
#'   is normalized by rows, which does not change the result because the
#'   covariance of a row is orthogonal to the vector of ones.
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
#'   The observedCounts matrix preserves raw data. For compatibility,
#'   counts includes the unit self-count used to fix each DTMC absorbing
#'   row. The samplingZeros matrix flags allowed but unobserved transitions.
#'   Jacobian columns identify positive fitted parameters by origin and
#'   destination (P for probabilities and Q for rates).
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
                                  absorbing = character(), structuralZeros = NULL,
                                  jacobianMethod = c("auto", "analytic", "numeric"),
                                  transform = "identity") {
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
  absorbing <- .stateLabels(absorbing)
  possibleStates <- .stateLabels(possibleStates)

  if (model == "dtmc") {
    observed <- .countsFromData(data, possibleStates)$counts
    counts <- .applyAbsorbing(observed, absorbing)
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
    rowOf <- row(P)[free]
    makeChain <- function(th) {
      Pt <- P
      Pt[free] <- th
      new("markovchain", states = stateNames, byrow = TRUE,
          transitionMatrix = Pt / rowSums(Pt), name = "Estimate")
    }
    extra <- list(counts = counts)
  } else {
    suff <- .ctmcSufficient(data, possibleStates)
    observed <- counts <- suff$counts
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
    neverLeft <- setdiff(stateNames[times == 0 & departures == 0], absorbing)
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
    if (any(!is.finite(rowSums(Q)))) stop("non-finite estimated rates.")
    free <- which(Q > 0)
    theta <- Q[free]
    makeChain <- function(th) {
      Qt <- Q
      Qt[free] <- th
      diag(Qt) <- -rowSums(Qt)
      new("ctmc", states = stateNames, byrow = TRUE, generator = Qt, name = "Estimate")
    }
    extra <- list(counts = counts, holdingTimes = times)
  }

  sampling <- .deltaZeros(observed, absorbing, model, structuralZeros)
  chain <- makeChain(theta)
  if (any(parsed$builtinName %in% c("slem", "spectralGap", "relaxationTime"))) {
    .checkSpectrum(P)
  }
  evaluated <- .estimateStatistics(chain, statistics)
  estimate <- evaluated$estimate
  if (any(!is.finite(estimate))) stop("non-finite statistic at the estimate.")
  widths <- evaluated$widths
  labels <- evaluated$labels
  parameters <- if (!length(free)) character() else make.unique(paste0(if (model == "dtmc") "P[" else "Q[",
                                  stateNames[row(counts)[free]], ",",
                                  stateNames[col(counts)[free]], "]"))
  J <- matrix(0, length(estimate), length(theta), dimnames = list(labels, parameters))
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
      if (h == 0) stop("Jacobian step underflow for ", parameters[k])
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
  if (any(!is.finite(J))) stop("non-finite Jacobian.")
  # Apply a square root of the parameter covariance before taking the
  # cross-product. This avoids squaring large exposures and subtracting
  # nearly equal terms for almost deterministic multinomial rows.
  scaled <- J
  if (model == "dtmc") {
    for (i in unique(rowOf)) {
      idx <- which(rowOf == i)
      block <- J[, idx, drop = FALSE]
      centered <- block - as.vector(block %*% theta[idx])
      scaled[, idx] <- sweep(centered, 2, sqrt(theta[idx]) / sqrt(departures[i]), "*")
    }
  } else if (length(free)) {
    scaled <- sweep(J, 2, theta / sqrt(counts[free]), "*")
  }
  V <- tcrossprod(scaled)
  if (any(!is.finite(V))) stop("non-finite statistic covariance.")
  dimnames(V) <- list(labels, labels)
  se <- sqrt(pmax(diag(V), 0))
  if (any(!is.finite(se))) stop("non-finite standard errors.")
  ci <- .wald(estimate, se, level, transform, labels)
  active <- setdiff(stateNames, absorbing)
  exits <- if (model == "dtmc") 1 - diag(P) else -diag(chain@generator)
  singular <- if (length(J)) svd(J, nu = 0, nv = 0)$d else numeric()
  condition <- if (!length(singular) || min(singular) == 0) Inf else max(singular) / min(singular)
  rare <- observed > 0 & observed < 5
  rare[absorbing, ] <- FALSE
  diagnostics <- list(rare = rare,
                      lowDepartures = active[departures[active] < 5],
                      nearAbsorbing = active[exits[active] <= 0.01],
                      condition = condition, illConditioned = condition > 1e8,
                      zeroSE = labels[se == 0], boundary = labels[is.na(ci[, 1])])
  # Conditional path likelihood, excluding the initial distribution.
  allowed <- sum(observed > 0 | sampling) - sum(diag(observed)[absorbing] > 0)
  ll <- sum(observed[free] * log(theta))
  if (model == "ctmc") ll <- ll - sum(observed)
  likelihood <- structure(ll, class = "logLik",
    df = if (model == "dtmc") allowed - length(active) else allowed,
    nobs = if (model == "dtmc") sum(observed) else if (is.null(suff$paths)) NA_integer_ else length(suff$paths))
  structure(c(list(estimate = estimate, se = stats::setNames(se, labels), ci = ci, vcov = V,
                   jacobian = J, chain = chain),
              extra, list(model = model, level = level, observedCounts = observed,
                          samplingZeros = sampling, diagnostics = diagnostics,
                          transform = transform, logLik = likelihood)),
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

.wald <- function(x, se, level, transform, labels) {
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("invalid level")
  if (!is.character(transform) || !length(transform) || !length(transform) %in% c(1L, length(x)) ||
      !all(transform %in% c("identity", "log", "logit")))
    stop("transform must be identity, log or logit, once or per component")
  scale <- rep_len(transform, length(x))
  bad <- (scale != "identity" & x <= 0) | (scale == "logit" & x >= 1)
  if (any(bad)) warning("boundary or outside transform domain: ", paste(labels[bad], collapse = ", "))
  alpha <- (1 - level) / 2
  z <- stats::qnorm(alpha, lower.tail = FALSE)
  limits <- function(sign) {
    y <- x + sign * z * se
    i <- scale == "log" & !bad
    y[i] <- exp(log(x[i]) + sign * z * se[i] / x[i])
    i <- scale == "logit" & !bad
    y[i] <- stats::plogis(stats::qlogis(x[i]) + sign * z * se[i] / (x[i] * (1 - x[i])))
    y[bad] <- NA_real_
    if (any(!is.finite(y[!bad]))) stop("non-finite confidence limits.")
    y
  }
  ci <- cbind(limits(-1), limits(1))
  dimnames(ci) <- list(labels, sprintf("%g%%", 100 * c(alpha, 1 - alpha)))
  ci
}

#' @importFrom stats confint vcov logLik
#' @export
vcov.markovchainDeltaMethod <- function(object, ...) object$vcov

#' @export
logLik.markovchainDeltaMethod <- function(object, ...) {
  if (is.null(object$logLik)) stop("refit to obtain the likelihood")
  object$logLik
}

#' @export
confint.markovchainDeltaMethod <- function(object, parm, level = object$level, ...,
                                           transform = object$transform) {
  if (is.null(transform)) transform <- "identity"
  ci <- .wald(object$estimate, object$se, level, transform, names(object$se))
  if (missing(parm)) ci else ci[parm, , drop = FALSE]
}
