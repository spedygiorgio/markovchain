#' Confidence intervals for properties of a continuous time chain fitted to panel data
#'
#' Gives standard errors and confidence intervals for functions of the
#' generator estimated by [ctmcFitPanel()], such as the mean time to
#' absorption, the stationary distribution or the absorption probabilities,
#' by the delta method or by a bootstrap over subjects.
#'
#' @param fit An object returned by [ctmcFitPanel()].
#' @param statistics Either a character vector of built-in statistics, among
#'   `"steadyStates"`, `"meanAbsorptionTime"` and `"absorptionProbabilities"`
#'   (the default is `"meanAbsorptionTime"`), or a named list mixing those
#'   names and functions that take a `ctmc` object and return numbers, as in
#'   [deltaMethodProperties()].
#' @param method `"delta"` (the default) or `"bootstrap"`.
#' @param level The confidence level.
#' @param data For `method = "bootstrap"`, the observations the chain was
#'   fitted to, in the form given to [ctmcFitPanel()].
#' @param nboot Number of bootstrap replicates (at least 2).
#' @param seed An optional whole number. When given, the replicates are drawn
#'   after `set.seed(seed)` and the caller's random number stream is left
#'   untouched.
#' @param transform `"identity"`, `"log"` or `"logit"`, once or for each
#'   component, applied to the Wald intervals of `method = "delta"` as in
#'   [deltaMethodProperties()]. The bootstrap intervals are percentile
#'   intervals and ignore it.
#'
#' @return An object of class `ctmcPanelProperties`, a list with the
#'   `estimate` of every statistic, its standard error `se` and the matrix of
#'   confidence limits `ci`, the `method` and `level`, and the fitted `chain`.
#'   With `method = "delta"` it also has the covariance matrix `vcov` of the
#'   statistics and their `jacobian` with respect to the free rates (named
#'   `"from->to"`). With `method = "bootstrap"` it has the matrix of
#'   `replicates` (one row per replicate, `NA` when omitted), the number of replicates `failures`
#'   in which each statistic could not be computed and the number `unconverged`
#'   of refits whose EM algorithm stopped before converging, which are omitted.
#'
#' @details `method = "delta"` propagates the covariance matrix of the rates
#'   returned by [ctmcFitPanel()] (`fit$vcov`, from the Hessian of the log
#'   likelihood) to the statistics through their Jacobian, computed with the
#'   closed formulas of [markovSensitivity()] for the built-in statistics and
#'   by central differences for functions. It is fast and deterministic, but
#'   it is a large sample approximation. The normal approximation
#'   fails for a rate on the boundary of the parameter space (see
#'   [ctmcFitPanel()]). A transition that is allowed but was estimated at zero
#'   is not known to be impossible: such rates are held fixed at their
#'   estimates, with a warning, so the intervals ignore their uncertainty and
#'   can be too narrow.
#'
#'   `method = "bootstrap"` resamples the subjects with replacement, refits
#'   the model of `fit` (same states, allowed transitions and `deathExact`)
#'   to each sample, starting the EM algorithm from the estimate with
#'   tolerance `max(tol, 1e-8)`, and takes the standard deviation and the
#'   percentiles of the statistics over the replicates. A refit that fails
#'   or does not converge is omitted and counted, with a warning when they are
#'   more than 5%. It needs a few seconds per hundred
#'   replicates for a few hundred subjects, but it does not rely on the normal
#'   approximation. The intervals of the two methods should be close when the
#'   sample is large. When they are not, neither is safe: the sample is small
#'   for the model or a rate is close to zero, where the bootstrap can fail too.
#'
#' @seealso [ctmcFitPanel()], [deltaMethodProperties()] and
#'   [bootstrapProperties()] for exactly observed paths, [markovSensitivity()].
#' @family continuous time Markov chains
#' @examples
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
#' fit <- ctmcFitPanel(visits, states = colnames(Q), allowed = Q > 0)
#' ctmcPanelProperties(fit)
#' ctmcPanelProperties(fit, "meanAbsorptionTime", method = "bootstrap",
#'                     data = visits, nboot = 20, seed = 1)
#' @export
ctmcPanelProperties <- function(fit, statistics = "meanAbsorptionTime",
                                method = c("delta", "bootstrap"), level = 0.95,
                                data = NULL, nboot = 200L, seed = NULL,
                                transform = "identity") {
  if (!inherits(fit, "ctmcPanelFit")) stop("'fit' must be the result of ctmcFitPanel().")
  method <- match.arg(method)
  if (length(level) != 1L || !is.numeric(level) || !is.finite(level) ||
      level <= 0 || level >= 1) {
    stop("level must be a single number strictly between 0 and 1.")
  }
  chain <- fit$estimate
  parsed <- .parseStatistics(statistics, .deltaBuiltinsCTMC())
  statistics <- parsed$statistics
  evaluated <- .estimateStatistics(chain, statistics)
  estimate <- evaluated$estimate
  if (any(!is.finite(estimate))) stop("non-finite statistic at the estimate.")
  widths <- evaluated$widths
  labels <- evaluated$labels
  res <- if (method == "delta") {
    .panelDelta(fit, chain, statistics, parsed$builtinName, widths, labels, estimate,
                level, transform)
  } else {
    .panelBootstrap(fit, chain, statistics, widths, labels, estimate, level, data,
                    nboot, seed)
  }
  structure(c(list(estimate = estimate), res, list(method = method, level = level, chain = chain)),
            class = "ctmcPanelProperties")
}

# Delta method: the covariance matrix of the free rates of the fit, taken to the
# statistics through their Jacobian.
.panelDelta <- function(fit, chain, statistics, builtinName, widths, labels, estimate,
                        level, transform) {
  V <- fit$vcov
  if (is.null(V)) stop("the fit has no covariance matrix of the rates: refit with se = TRUE.")
  free <- which(fit$allowed)
  rateNames <- colnames(V)
  usable <- !is.na(diag(V))
  if (!any(usable)) stop("the covariance matrix of the rates is not available.")
  if (any(!usable)) {
    warning("the rate(s) ", paste(rateNames[!usable], collapse = ", "),
            " are on the boundary of the parameter space, where the normal approximation ",
            "fails. They are held fixed at their estimates: the intervals ignore their ",
            "uncertainty and can be too narrow.")
  }
  group <- rep(seq_along(statistics), widths)
  analytic <- builtinName %in% c("steadyStates", "meanAbsorptionTime", "absorptionProbabilities")
  J <- matrix(0, length(estimate), length(rateNames), dimnames = list(labels, rateNames))
  for (m in which(analytic)) {
    D <- markovSensitivity(chain, builtinName[m])$jacobian
    own <- names(statistics[[m]](chain))
    if (!is.null(own) && length(own) > 1L) D <- D[own, , drop = FALSE]
    J[group == m, colnames(D)] <- D
  }
  if (any(!analytic)) {
    Q <- chain@generator
    makeChain <- function(G) {
      diag(G) <- 0
      diag(G) <- -rowSums(G)
      new("ctmc", states = chain@states, byrow = TRUE, generator = G, name = "Estimate")
    }
    for (k in which(usable)) {
      h <- 6e-6 * Q[free[k]]
      up <- down <- Q
      up[free[k]] <- Q[free[k]] + h
      down[free[k]] <- Q[free[k]] - h
      gUp <- .evaluateStatistics(makeChain(up), statistics[!analytic], widths[!analytic])
      gDown <- .evaluateStatistics(makeChain(down), statistics[!analytic], widths[!analytic])
      if (any(!is.finite(c(gUp, gDown)))) {
        stop("a statistic cannot be computed near the estimate, so it cannot be differentiated.")
      }
      J[!analytic[group], k] <- (gUp - gDown) / (2 * h)
    }
  }
  if (any(!is.finite(J))) stop("non-finite Jacobian.")
  Ju <- J[, usable, drop = FALSE]
  S <- Ju %*% V[usable, usable, drop = FALSE] %*% t(Ju)
  dimnames(S) <- list(labels, labels)
  se <- sqrt(pmax(diag(S), 0))
  list(se = stats::setNames(se, labels), ci = .wald(estimate, se, level, transform, labels),
       vcov = S, jacobian = J)
}

# Bootstrap over subjects: refit the model to resampled subjects.
.panelBootstrap <- function(fit, chain, statistics, widths, labels, estimate, level, data,
                            nboot, seed) {
  if (is.null(data)) {
    stop("method = \"bootstrap\" needs the observations: pass the 'data' the chain was fitted to.")
  }
  if (length(nboot) != 1L || !is.numeric(nboot) || !is.finite(nboot) || nboot < 2 ||
      nboot != round(nboot)) {
    stop("nboot must be a whole number of at least 2.")
  }
  a <- fit$args
  panels <- .panelSubjects(data, a$subject, a$time, a$state)
  N <- length(panels)
  states <- chain@states
  deathExact <- if (length(fit$deathExact)) fit$deathExact else NULL
  refit <- function(sample, init) {
    suppressWarnings(ctmcFitPanel(sample, states = states, allowed = fit$allowed, init = init,
                                  maxIter = a$maxIter, tol = max(a$tol, 1e-8), se = FALSE,
                                  deathExact = deathExact))
  }
  one <- function() {
    sample <- panels[sample.int(N, N, replace = TRUE)]
    f <- tryCatch(refit(sample, chain), error = function(e) {
      tryCatch(refit(sample, NULL), error = function(e2) NULL)
    })
    if (is.null(f)) return(c(rep(NA_real_, length(estimate)), NA_real_))
    c(.evaluateStatistics(f$estimate, statistics, widths), as.numeric(!f$converged))
  }
  draws <- .withLocalSeed(seed, do.call(rbind, lapply(seq_len(as.integer(nboot)), function(b) one())))
  notConverged <- draws[, ncol(draws)] %in% 1
  unconverged <- sum(notConverged)
  reps <- draws[, -ncol(draws), drop = FALSE]
  dimnames(reps) <- list(NULL, labels)
  failures <- stats::setNames(colSums(!is.finite(reps)), labels)
  # a refit that stopped early is not an estimate: it does not enter the results
  reps[notConverged, ] <- NA_real_
  omitted <- colSums(!is.finite(reps))
  if (any(nrow(reps) - omitted < 2)) {
    stop("fewer than two bootstrap replicates are usable: ", unconverged,
         " of ", nrow(reps), " refits did not converge.")
  }
  if (any(omitted > 0.05 * nrow(reps))) {
    warning("more than 5% of the bootstrap replicates failed or did not converge for: ",
            paste(labels[omitted > 0.05 * nrow(reps)], collapse = ", "),
            ". The intervals describe only the others.")
  }
  alpha <- (1 - level) / 2
  ok <- function(x) x[is.finite(x)]
  se <- vapply(seq_along(labels), function(j) stats::sd(ok(reps[, j])), numeric(1))
  ci <- t(vapply(seq_along(labels), function(j) {
    stats::quantile(ok(reps[, j]), c(alpha, 1 - alpha), names = FALSE, type = 7)
  }, numeric(2)))
  dimnames(ci) <- list(labels, sprintf("%g%%", 100 * c(alpha, 1 - alpha)))
  list(se = stats::setNames(se, labels), ci = ci, replicates = reps, failures = failures,
       unconverged = unconverged)
}

#' @method print ctmcPanelProperties
#' @export
print.ctmcPanelProperties <- function(x, digits = 4, ...) {
  cat(sprintf("%s intervals for a continuous time Markov chain fitted to panel data (%d states)\n\n",
              if (x$method == "delta") "Delta method" else "Bootstrap (subjects)",
              length(x$chain@states)))
  print(signif(cbind(estimate = x$estimate, se = x$se, x$ci), digits), ...)
  cat(sprintf("\n%s %g%% intervals.\n",
              if (x$method == "delta") "Wald" else "Percentile", 100 * x$level))
  invisible(x)
}
