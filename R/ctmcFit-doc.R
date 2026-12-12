#' Fit a continuous time Markov chain
#'
#' Maximum likelihood estimation of a continuous time Markov
#' chain from one observed trajectory: the sequence of states visited and
#' the times at which they were entered.
#'
#' @param endTime Optional finite observation end at or after the last entry.
#'   Supply once, here or as named third trajectory element. Use exact jumps only,
#'   never panel visits. Censored fits include counts and holdingTimes. Exit intervals
#'   are unavailable without departures.
#' @param data A list of two vectors of equal length: the states visited
#'   (character) and the times at which they were entered (numeric,
#'   increasing, the first equal to 0).
#' @param byrow Logical: return the generator, and the transition matrix of
#'   the embedded jump chain in the confidence intervals, with the rates out
#'   of each state in its row (default) or in its column?
#' @param name Optional name of the fitted chain.
#' @param confidencelevel Confidence level of the intervals (default 0.95).
#' @return A list containing estimate and errors. Censored fits also return the jump counts (counts) and exposure by state (holdingTimes).
#'   \describe{
#'     \item{\code{estimate}}{the fitted \code{\link[=ctmc-class]{ctmc}} object;}
#'     \item{\code{errors}}{a list with \code{dtmcConfidenceInterval}, the confidence
#'       level and the lower and upper endpoint matrices of the transition
#'       probabilities of the embedded jump chain (as in \code{\link[=markovchainFit]{markovchainFit()}}),
#'       and \code{lambdaConfidenceInterval}, the lower and upper endpoints of the
#'       exit rate of each state.}
#'   }
#' @details The exit rate of state \eqn{i} is estimated as the number of
#'   departures from \eqn{i} divided by the total time spent in \eqn{i}, and
#'   the jump probabilities by the transition frequencies of the sequence of
#'   states; the generator is their product. The interval for each rate is the
#'   normal approximation \eqn{\hat\lambda_i (1 \pm z / \sqrt{n_i})},
#'   with \eqn{n_i} the number of departures from \eqn{i}, truncated at 0.
#' @references Yalamanchi, S. B. and Spedicato, G. A. (2015). Continuous time
#'   Markov chains. Vignette of the markovchain package.
#' @author Sai Bhargav Yalamanchi
#' @family continuous time Markov chains
#' @examples
#' data <- list(c("a", "b", "c", "a", "b", "a", "c", "b", "c"),
#'              c(0, 0.8, 2.1, 2.4, 4, 5, 5.9, 8.2, 9))
#' fit <- ctmcFit(data)
#' fit$estimate
#' fit$errors$lambdaConfidenceInterval
#' @export
ctmcFit <- function(data, byrow = TRUE, name = "", confidencelevel = 0.95,
                    endTime = NULL) {
  if (is.data.frame(data)) stop("exact jump times required, not panel observations")
  if (is.null(endTime) && length(data) <= 2L)
    return(.Call(`_markovchain_ctmcFit`, data, byrow, name, confidencelevel))
  if (!is.null(endTime)) {
    if (length(data) != 2L) stop("supply endTime once")
    data$endTime <- endTime
  }
  if (length(data) != 3L || !identical(names(data)[3], "endTime"))
    stop("expected a single trajectory with named endTime")
  s <- .ctmcSufficient(data, character())
  if (is.null(s$paths) || length(s$paths) != 1L) stop("expected one exact trajectory")
  if (!is.numeric(confidencelevel) || length(confidencelevel) != 1L ||
      !is.finite(confidencelevel) || confidencelevel <= 0 || confidencelevel >= 1)
    stop("invalid confidencelevel")
  N <- s$counts
  n <- rowSums(N)
  if (any(s$times == 0)) warning("zero exposure: unestimated rows set to zero")
  Q <- N / ifelse(s$times > 0, s$times, 1)
  rate <- rowSums(Q)
  diag(Q) <- -rate
  orient <- function(x) if (byrow) x else t(x)
  chain <- new("ctmc", generator = orient(Q), states = rownames(N), byrow = byrow, name = name)
  z <- stats::qnorm((1 - confidencelevel) / 2, lower.tail = FALSE)
  margin <- z * rate / sqrt(n)
  margin[n == 0] <- NA_real_
  p <- N / n
  delta <- z * sqrt(p * (1 - p) / n)
  list(estimate = chain, errors = list(
    dtmcConfidenceInterval = list(confidenceLevel = confidencelevel,
      lowerEndpointMatrix = orient(pmax(p - delta, 0)),
      upperEndpointMatrix = orient(pmin(p + delta, 1))),
    lambdaConfidenceInterval = list(lowerEndpointVector = pmax(rate - margin, 0),
                                    upperEndpointVector = rate + margin)),
    holdingTimes = s$times, counts = N)
}
