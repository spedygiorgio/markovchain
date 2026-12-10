# Quasi-stationary distributions: the behaviour of a chain conditioned on not having been absorbed.

#' Quasi-stationary distribution of an absorbing Markov chain
#'
#' @description For a discrete or continuous time Markov chain that is
#'   eventually absorbed, the quasi-stationary distribution is the
#'   distribution over the transient states that is preserved while the
#'   chain survives: started from it, the chain is in it at every later time,
#'   given that it has not been absorbed. It is also the limit of the
#'   distribution of the chain conditioned on not being absorbed yet
#'   (Darroch and Seneta 1965, 1967), the "long run" behaviour of a
#'   population that goes extinct, an epidemic that dies out, or a system
#'   that eventually fails.
#'
#' @param object A [`markovchain`][markovchain-class] or a
#'   [`ctmc`][ctmc-class] object with transient states.
#'
#' @details Let \eqn{M} be the block of the transition matrix (discrete time)
#'   or of the generator (continuous time) between the transient states,
#'   which must form a single communicating class. By the Perron-Frobenius
#'   theorem, its eigenvalue \eqn{\rho} of largest real part is real, with
#'   positive left and right eigenvectors \eqn{u} and \eqn{v}. The
#'   quasi-stationary distribution is \eqn{u} normalized to sum 1.
#'
#'   In discrete time, \eqn{\rho < 1} is the probability of surviving one
#'   more step from the quasi-stationary distribution, so the time to
#'   absorption from it is geometric with mean \eqn{1/(1 - \rho)}; if the
#'   transient class is aperiodic, \eqn{P(X_n = j \mid T > n) \to u_j} from
#'   any transient initial state. In continuous time \eqn{\rho = -\theta < 0},
#'   the time to absorption from it is exponential with rate \eqn{\theta} (the
#'   decay parameter) and mean \eqn{1/\theta}, and \eqn{P(X_t = j \mid T > t)
#'   \to u_j}.
#'
#'   The distribution of the chain conditioned on never being absorbed (the
#'   \eqn{Q}-process, Darroch and Seneta's doubly limiting conditional
#'   distribution, the limit of \eqn{P(X_t = j \mid T > t + s)} as \eqn{s}
#'   and then \eqn{t} grow) is stationary with probabilities proportional to
#'   \eqn{u_j v_j}.
#'
#'   The transient states are those of [transientStates()] for a
#'   `markovchain`; for a `ctmc`, those whose communicating class can be
#'   left. The eigenvectors are computed with `eigen()`.
#'
#' @return A list with:
#'   \describe{
#'     \item{`distribution`}{The quasi-stationary distribution, named by
#'       the transient states.}
#'     \item{`qProcess`}{The stationary distribution of the chain
#'       conditioned on never being absorbed.}
#'     \item{`survival`}{Discrete time only: \eqn{\rho}, the probability of
#'       not being absorbed in one step from the quasi-stationary
#'       distribution.}
#'     \item{`decayRate`}{Continuous time only: \eqn{\theta}, the rate of
#'       absorption from the quasi-stationary distribution.}
#'     \item{`meanAbsorptionTime`}{The expected time to absorption from the
#'       quasi-stationary distribution.}
#'     \item{`absorption`}{The probabilities of being absorbed in each of
#'       the other states, starting from the quasi-stationary distribution.}
#'   }
#'
#' @references Darroch, J. N. and Seneta, E. (1965). On quasi-stationary
#'   distributions in absorbing discrete-time finite Markov chains.
#'   \emph{Journal of Applied Probability}, 2(1), 88-100.
#'
#'   Darroch, J. N. and Seneta, E. (1967). On quasi-stationary distributions
#'   in absorbing continuous-time finite Markov chains. \emph{Journal of
#'   Applied Probability}, 4(1), 192-196.
#'
#'   van Doorn, E. A. and Pollett, P. K. (2013). Quasi-stationary
#'   distributions for discrete-state models. \emph{European Journal of
#'   Operational Research}, 230(1), 1-14.
#'
#'   Nasell, I. (2011). Extinction and Quasi-stationarity in the Stochastic
#'   Logistic SIS Model. Lecture Notes in Mathematics 2022. Springer.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @seealso [phaseType()] (the time to absorption from the quasi-stationary
#'   distribution is a phase-type law with one effective phase),
#'   [meanAbsorptionTime()], [absorptionProbabilities()]
#' @examples
#' # stochastic logistic SIS epidemic in a population of 20: infection rate
#' # 2 * k * (20 - k) / 20, recovery rate k, extinction at 0 infected
#' N <- 20
#' k <- 0:(N - 1)
#' sis <- birthDeathCTMC(lambda = 2 * k * (N - k) / N, mu = 1:N)
#' q <- quasiStationary(sis)
#' round(q$distribution, 4)
#' q$meanAbsorptionTime   # expected time to extinction from quasi-stationarity
#'
#' # discrete time: a gambler's fortune before ruin or success
#' quasiStationary(gamblersRuin(6, 0.45))
#' @export
quasiStationary <- function(object) {
  continuous <- is(object, "ctmc")
  if (continuous) {
    M <- as.matrix(object@generator)
    if (!object@byrow) M <- t(M)
    # pattern chain with the same communication structure, to find the transient states
    pattern <- (M > 0) & !diag(nrow(M))
    pattern <- pattern * 1
    pattern[rowSums(pattern) == 0, ] <- diag(nrow(M))[rowSums(pattern) == 0, ]
    pattern <- pattern / rowSums(pattern)
    transient <- transientStates(new("markovchain", states = object@states,
                                     transitionMatrix = pattern))
  } else if (is(object, "markovchain")) {
    M <- object@transitionMatrix
    if (!object@byrow) M <- t(M)
    transient <- transientStates(object)
  } else {
    stop("'object' must be a markovchain or a ctmc object")
  }
  dimnames(M) <- list(object@states, object@states)
  if (length(transient) == 0L) {
    stop("The chain has no transient states: it is never absorbed")
  }
  other <- setdiff(object@states, transient)
  MT <- M[transient, transient, drop = FALSE]

  # the transient states must form one communicating class
  if (length(transient) > 1L) {
    adj <- (MT > 0) * 1
    diag(adj) <- 0
    g <- igraph::graph_from_adjacency_matrix(adj, mode = "directed")
    if (igraph::components(g, mode = "strong")$no != 1L) {
      stop("The transient states do not form a single communicating class, so the ",
           "quasi-stationary distribution depends on the initial state; restrict the ",
           "chain to one transient class first")
    }
  }

  # left and right Perron eigenvectors of MT
  left <- eigen(t(MT))
  i <- which.max(Re(left$values))
  rho <- Re(left$values[i])
  u <- Re(left$vectors[, i])
  u <- u / sum(u)
  right <- eigen(MT)
  v <- Re(right$vectors[, which.max(Re(right$values))])
  v <- v / sum(v)
  tol <- sqrt(.Machine$double.eps)
  if (any(u < -tol) || any(v < -tol)) {
    stop("The Perron eigenvectors could not be computed accurately")
  }
  u <- stats::setNames(pmax(u, 0), transient)
  qp <- u * pmax(v, 0)
  qp <- qp / sum(qp)

  # where the chain is absorbed from the quasi-stationary distribution
  flow <- as.numeric(u %*% M[transient, other, drop = FALSE])
  absorption <- stats::setNames(flow / sum(flow), other)

  out <- list(distribution = u, qProcess = qp)
  if (continuous) {
    out$decayRate <- -rho
    out$meanAbsorptionTime <- 1 / (-rho)
  } else {
    out$survival <- rho
    out$meanAbsorptionTime <- 1 / (1 - rho)
  }
  out$absorption <- absorption
  out
}
