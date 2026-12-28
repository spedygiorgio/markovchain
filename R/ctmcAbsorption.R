# Absorption in continuous time Markov chains: times, probabilities and rewards until absorption.
# The @include below puts this file after ctmcClassesAndMethods.R (class ctmc) and probabilistic.R
# (generics meanAbsorptionTime() and absorptionProbabilities()) in the Collate order.

#' @include ctmcClassesAndMethods.R probabilistic.R
NULL

#' Absorption times, probabilities and rewards of a continuous time Markov chain
#'
#' @description For a continuous time Markov chain with absorbing states
#'   (states with exit rate 0), the expected time until absorption
#'   (`meanAbsorptionTime()`), the probability of being absorbed in each
#'   absorbing state (`absorptionProbabilities()`), and the expected reward
#'   accumulated until absorption when a reward is earned at a given rate in
#'   each state (`expectedAbsorptionReward()`), from each transient state.
#'
#' @param object,C A [`ctmc`][ctmc-class] object with at least one absorbing
#'   state, which can be reached from every other state.
#' @param rewards Reward rates: a numeric vector with one element per state
#'   (named by the states, or in the order of `states(C)`); the rates of the
#'   absorbing states are not used.
#'
#' @details Let \eqn{Q_T} be the generator restricted to the transient
#'   states \eqn{T} (the states that are not absorbing) and \eqn{R} its
#'   block of rates from \eqn{T} to the absorbing states. The matrix
#'   \eqn{N = -Q_T^{-1}} gives in entry \eqn{(i, j)} the expected total time
#'   spent in \eqn{j} before absorption when starting from \eqn{i}, so the
#'   mean absorption times are \eqn{N 1}, the absorption probabilities
#'   \eqn{N R}, and the expected rewards \eqn{N r_T}. The linear systems are
#'   solved directly, without inverting \eqn{Q_T}. It is first checked that
#'   every transient state can reach an absorbing state; otherwise
#'   \eqn{Q_T} is singular and an error is given.
#'
#'   Every state with exit rate 0 counts as absorbing. In a generator
#'   estimated from data this can include a state that the model lets the
#'   chain leave, if all its rates were estimated at zero. The time to
#'   absorption is then finite although the time to a given state, such as
#'   death, is infinite with positive probability; `absorptionProbabilities()`
#'   shows it, and [ctmcFitPanel()] and [ctmcPanelProperties()] warn.
#'
#' @return `meanAbsorptionTime()` and `expectedAbsorptionReward()`: a vector
#'   named by the transient states. `absorptionProbabilities()`: a matrix
#'   with one row per transient state and one column per absorbing state.
#'
#' @references Kulkarni, V. G. (2011). Introduction to Modeling and Analysis
#'   of Stochastic Systems, 2nd ed. Springer. Section 6.6.
#'
#'   Norris, J. R. (1997). Markov Chains. Cambridge University Press.
#'   Section 3.3.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @seealso [ExpectedTime()]; the methods for discrete time chains,
#'   [meanAbsorptionTime()] and [absorptionProbabilities()].
#' @name ctmcAbsorption
#' @usage
#' \S4method{meanAbsorptionTime}{ctmc}(object)
#'
#' \S4method{absorptionProbabilities}{ctmc}(object)
#' @aliases meanAbsorptionTime,ctmc-method absorptionProbabilities,ctmc-method
#' @examples
#' # A machine that works (W), is degraded (D), or failed by wear (F1) or
#' # by a shock (F2); rates per year
#' states <- c("W", "D", "F1", "F2")
#' gen <- matrix(c(-0.6, 0.5, 0, 0.1,
#'                 0.2, -1.5, 1, 0.3,
#'                 0, 0, 0, 0,
#'                 0, 0, 0, 0), nrow = 4, byrow = TRUE,
#'               dimnames = list(states, states))
#' machine <- new("ctmc", states = states, byrow = TRUE, generator = gen)
#' meanAbsorptionTime(machine)
#' absorptionProbabilities(machine)
#' # profit of 10 a year when working and 4 when degraded
#' expectedAbsorptionReward(machine, c(W = 10, D = 4, F1 = 0, F2 = 0))
NULL

# Absorbing and transient states of a ctmc (generator by rows), after checking that some state is
# absorbing and that every transient state reaches one: returns the blocks Q_T and R.
.ctmcAbsorptionBlocks <- function(C) {
  if (!is(C, "ctmc")) {
    stop("Provided object is not a ctmc object")
  }
  Q <- as.matrix(C@generator)
  if (!C@byrow) {
    Q <- t(Q)
  }
  # Reachability depends only on support, independently of the time unit.
  absorbing <- which(rowSums(Q > 0 & row(Q) != col(Q)) == 0)
  if (length(absorbing) == 0) {
    stop("The chain has no absorbing states (states with exit rate 0)")
  }
  transient <- setdiff(seq_len(nrow(Q)), absorbing)
  if (length(transient) == 0) {
    stop("The chain has no transient states")
  }
  # states that can reach an absorbing state: backwards search along positive rates
  reach <- logical(nrow(Q))
  reach[absorbing] <- TRUE
  repeat {
    new <- !reach & rowSums(Q[, reach, drop = FALSE] > 0) > 0
    if (!any(new)) break
    reach[new] <- TRUE
  }
  if (!all(reach)) {
    stop("States ", paste(C@states[!reach], collapse = ", "),
         " cannot reach any absorbing state")
  }
  list(QT = Q[transient, transient, drop = FALSE],
       R = Q[transient, absorbing, drop = FALSE],
       transient = C@states[transient], absorbing = C@states[absorbing])
}

# Mean absorption times of a ctmc: N 1 with N = -Q_T^{-1}, i.e. the solution of -Q_T m = 1.
# Equilibrate rows before solving when holding times span many orders of magnitude.
.solveAbsorption <- function(QT, rhs) {
  rates <- -diag(QT)
  solve(-QT / rates, rhs / rates)
}

setMethod("meanAbsorptionTime", "ctmc", function(object) {
  b <- .ctmcAbsorptionBlocks(object)
  m <- .solveAbsorption(b$QT, rep(1, length(b$transient)))
  stats::setNames(as.numeric(m), b$transient)
})

# Absorption probabilities of a ctmc: N R, i.e. the solution of -Q_T X = R.
setMethod("absorptionProbabilities", "ctmc", function(object) {
  b <- .ctmcAbsorptionBlocks(object)
  X <- .solveAbsorption(b$QT, b$R)
  matrix(as.numeric(X), nrow = length(b$transient),
         dimnames = list(b$transient, b$absorbing))
})

#' @rdname ctmcAbsorption
#' @export
# Expected reward accumulated until absorption: N r_T, i.e. the solution of -Q_T v = r_T.
expectedAbsorptionReward <- function(C, rewards) {
  b <- .ctmcAbsorptionBlocks(C)
  n <- length(C@states)
  if (!is.numeric(rewards) || length(rewards) != n || anyNA(rewards) ||
      any(!is.finite(rewards))) {
    stop("'rewards' must be a finite numeric vector with one element per state")
  }
  if (!is.null(names(rewards))) {
    if (anyDuplicated(names(rewards)) || !setequal(names(rewards), C@states)) {
      stop("The names of 'rewards' must be the states: ", paste(C@states, collapse = ", "))
    }
  } else {
    names(rewards) <- C@states
  }
  v <- .solveAbsorption(b$QT, rewards[b$transient])
  stats::setNames(as.numeric(v), b$transient)
}
