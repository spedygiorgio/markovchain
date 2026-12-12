#' @include classesAndMethods.R
NULL

#' Finite horizon Markov decision processes by backward induction
#'
#' @description Solves a finite horizon Markov decision process (stochastic
#'   dynamic programming), possibly non-homogeneous: the transition
#'   probabilities and the rewards may change from one decision epoch to the
#'   next. The optimal values and an optimal policy are computed by backward
#'   induction on the Bellman equations
#'   \deqn{v_t(s) = \max_{a \in A(s)} \left\{ r_t(s, a) + \delta
#'     \sum_{s'} p_t(s' \mid s, a) \, v_{t+1}(s') \right\}, \quad
#'     t = T, \dots, 1,}{v_t(s) = max_a { r_t(s, a) + delta sum_s' p_t(s' | s, a) v_{t+1}(s') }, t = T, ..., 1,}
#'   with \eqn{v_{T+1}} the terminal value. With `criterion = "min"` the
#'   rewards are costs and the maximum is replaced by a minimum.
#'
#'   This function is experimental: its arguments and the structure of its
#'   result may change in future versions.
#'
#' @param transitions The transition probabilities, in one of three forms:
#'   \itemize{
#'     \item a named list with one square matrix per action, whose row `s`
#'       is the distribution of the next state when the action is taken in
#'       state `s` (a homogeneous process, the same at every epoch);
#'       [`markovchain`][markovchain-class] objects are accepted in place of
#'       the matrices;
#'     \item a list of `horizon` such lists, element `t` being used at epoch
#'       `t` (a non-homogeneous process);
#'     \item a function of the epoch `t` returning such a list.
#'   }
#'   All the matrices have the same states. Matrices with row and column
#'   names (such as `markovchain` objects) are matched by state name and
#'   reordered to the states of the first action of epoch 1, and it is an
#'   error if their names are not the same set of states; matrices without
#'   names are matched by position. The names of the actions are those of the
#'   list.
#' @param rewards The immediate rewards, in one of three forms: a matrix with
#'   one row per state and one column per action (columns matched to the
#'   actions by name, if named, otherwise by position; rows matched to the
#'   states by name when both have names, otherwise by position), a list of `horizon`
#'   such matrices, or a function of the epoch `t` returning one. A reward
#'   `NA`, or `-Inf` when maximizing (`Inf` when minimizing), means that the
#'   action is not allowed in that state at that epoch: its row of the
#'   transition matrix is then ignored, and may be zero.
#' @param horizon The number of decision epochs \eqn{T}. It can be omitted
#'   when `transitions` or `rewards` is a list of epochs, whose length is then
#'   used.
#' @param discount Discount factor \eqn{\delta}, a number in \eqn{(0, 1]}
#'   (default 1, no discounting).
#' @param terminalValue Value \eqn{v_{T+1}} of each state after the last
#'   epoch (salvage value): a single number or a vector with one element per
#'   state, matched to the states by name when both have names, otherwise by
#'   position. Default 0.
#' @param tol Tolerance for the rows of the transition matrices of allowed
#'   actions to sum to 1.
#' @param criterion `"max"` (default) to maximize expected total rewards, or
#'   `"min"` to minimize expected total costs, `rewards` and `terminalValue`
#'   being then costs.
#'
#' @details Every state must have at least one allowed action at every epoch.
#'   When several actions attain the optimum (up to rounding error,
#'   `sqrt(.Machine$double.eps)` relative), the first one, in the order of
#'   the actions, is returned in `policy`; all of them are optimal.
#'
#'   The cost of each epoch is one product of a transition matrix by the
#'   value vector per action, so sparse matrices (from the `Matrix` package)
#'   can be used for large state spaces.
#'
#' @return A list with elements
#'   \item{value}{A matrix with one row per state and `horizon + 1` columns:
#'     column `t` is the optimal expected total (discounted) reward, or cost
#'     with `criterion = "min"`, from epoch `t` to the end, \eqn{v_t}; column `horizon + 1` is `terminalValue`.}
#'   \item{policy}{A character matrix with one row per state and `horizon`
#'     columns: the optimal action in each state at each epoch.}
#'   \item{discount, horizon, criterion}{The arguments.}
#'
#' @references Puterman, M. L. (1994). Markov Decision Processes: Discrete
#'   Stochastic Dynamic Programming. Wiley. Chapter 4.
#'
#'   Bellman, R. (1957). Dynamic Programming. Princeton University Press.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @examples
#' # A machine is "good", "worn" or "broken". Each period it can be run
#' # ("run") or repaired ("repair"); running a broken machine is not allowed.
#' # Wear accelerates after epoch 3, so the process is non-homogeneous.
#' states <- c("good", "worn", "broken")
#' runEarly <- matrix(c(0.8, 0.2, 0,
#'                      0,   0.7, 0.3,
#'                      0,   0,   1), 3, byrow = TRUE,
#'                    dimnames = list(states, states))
#' runLate <- matrix(c(0.6, 0.3, 0.1,
#'                     0,   0.5, 0.5,
#'                     0,   0,   1), 3, byrow = TRUE,
#'                   dimnames = list(states, states))
#' repair <- matrix(c(1, 0, 0), 3, 3, byrow = TRUE,
#'                  dimnames = list(states, states))
#' transitions <- function(t) {
#'   list(run = if (t <= 3) runEarly else runLate, repair = repair)
#' }
#' rewards <- cbind(run = c(10, 6, NA), repair = c(-5, -5, -8))
#' sol <- finiteHorizonMDP(transitions, rewards, horizon = 6)
#' sol$policy
#' sol$value[, 1]
#' @export
finiteHorizonMDP <- function(transitions, rewards, horizon, discount = 1,
                             terminalValue = 0,
                             tol = sqrt(.Machine$double.eps),
                             criterion = c("max", "min")) {

  criterion <- match.arg(criterion)
  # Minimizing costs is maximizing their opposites: work with sign * rewards.
  sign <- if (criterion == "max") 1 else -1

  # A list of epochs is a list whose elements are themselves lists (of actions).
  isEpochList <- function(x) {
    is.list(x) && !is.function(x) && length(x) > 0 && is.list(x[[1]]) &&
      !is(x[[1]], "markovchain")
  }
  if (missing(horizon)) {
    if (isEpochList(transitions)) {
      horizon <- length(transitions)
    } else if (is.list(rewards) && !is.matrix(rewards)) {
      horizon <- length(rewards)
    } else {
      stop("'horizon' must be given when 'transitions' and 'rewards' do not depend on the epoch")
    }
  }
  if (!is.numeric(horizon) || length(horizon) != 1 || is.na(horizon) ||
      horizon < 1 || horizon != round(horizon)) {
    stop("'horizon' must be a positive integer")
  }
  if (!is.numeric(discount) || length(discount) != 1 || is.na(discount) ||
      discount <= 0 || discount > 1) {
    stop("'discount' must be a number in (0, 1]")
  }

  # Transitions and rewards at epoch t, whatever the form in which they are given.
  transitionsAt <- if (is.function(transitions)) {
    transitions
  } else if (isEpochList(transitions)) {
    if (length(transitions) != horizon) {
      stop("'transitions' must have one element per epoch (", horizon, ")")
    }
    function(t) transitions[[t]]
  } else {
    function(t) transitions
  }
  rewardsAt <- if (is.function(rewards)) {
    rewards
  } else if (is.list(rewards) && !is.matrix(rewards)) {
    if (length(rewards) != horizon) {
      stop("'rewards' must have one element per epoch (", horizon, ")")
    }
    function(t) rewards[[t]]
  } else {
    function(t) rewards
  }

  # Transition matrices of one epoch, as a named list of matrices. Matrices with
  # row or column names are matched to `states` by name (reordered to them);
  # matrices without names are taken in the order of `states`.
  getMatrices <- function(t, states = NULL) {
    P <- transitionsAt(t)
    if (!is.list(P) || length(P) == 0 || is.null(names(P)) || any(names(P) == "")) {
      stop("The transitions of epoch ", t, " must be a named list with one matrix per action")
    }
    P <- lapply(P, function(m) {
      if (is(m, "markovchain")) {
        m <- if (m@byrow) m@transitionMatrix else t(m@transitionMatrix)
      }
      if (!(is.matrix(m) || is(m, "Matrix")) || nrow(m) != ncol(m)) {
        stop("The transition matrices of epoch ", t, " must be square matrices")
      }
      m
    })
    if (is.null(states)) {
      return(P)
    }
    matchStates <- function(nm, a) {
      if (is.null(nm)) {
        return(seq_along(states))
      }
      if (anyDuplicated(nm) || length(nm) != length(states) || !setequal(nm, states)) {
        stop("At epoch ", t, " the states of the transition matrix of action '", a,
             "' are not those of the first action: ", paste(states, collapse = ", "))
      }
      match(states, nm)
    }
    for (a in names(P)) {
      m <- P[[a]]
      P[[a]] <- m[matchStates(rownames(m), a), matchStates(colnames(m), a), drop = FALSE]
    }
    P
  }

  P1 <- getMatrices(1)
  actions <- names(P1)
  n <- nrow(P1[[1]])
  # The states are named after the first matrix of epoch 1 with names, if any.
  named <- Filter(function(m) !is.null(rownames(m)) || !is.null(colnames(m)), P1)
  states <- if (length(named) > 0) {
    if (!is.null(rownames(named[[1]]))) rownames(named[[1]]) else colnames(named[[1]])
  } else {
    NULL
  }
  if (!is.null(states)) {
    if (anyDuplicated(states) || anyNA(states)) {
      stop("The states of the transition matrices must have unique names")
    }
    P1 <- getMatrices(1, states)
  }
  namedStates <- !is.null(states)
  if (!namedStates) {
    states <- as.character(seq_len(n))
  }
  if (length(terminalValue) == 1) {
    terminalValue <- rep(unname(terminalValue), n)
  }
  if (!is.numeric(terminalValue) || length(terminalValue) != n || anyNA(terminalValue)) {
    stop("'terminalValue' must be a number or a vector with one element per state")
  }
  if (namedStates && !is.null(names(terminalValue))) {
    if (anyDuplicated(names(terminalValue)) || !setequal(names(terminalValue), states)) {
      stop("The names of 'terminalValue' must be the states: ", paste(states, collapse = ", "))
    }
    terminalValue <- terminalValue[states]
  }
  terminalValue <- unname(terminalValue)

  value <- matrix(NA_real_, n, horizon + 1, dimnames = list(states, seq_len(horizon + 1)))
  policy <- matrix(NA_character_, n, horizon, dimnames = list(states, seq_len(horizon)))
  value[, horizon + 1] <- sign * terminalValue

  for (t in horizon:1) {
    P <- if (t == 1) P1 else getMatrices(t, if (namedStates) states)
    if (!identical(names(P), actions)) {
      stop("The actions of epoch ", t, " differ from those of epoch 1")
    }
    if (any(vapply(P, function(m) nrow(m) != n, logical(1)))) {
      stop("The transition matrices of epoch ", t, " must all have ", n, " states")
    }
    R <- rewardsAt(t)
    R <- as.matrix(R)
    if (nrow(R) != n || ncol(R) != length(actions)) {
      stop("The rewards of epoch ", t, " must be a ", n, " x ", length(actions), " matrix")
    }
    if (namedStates && !is.null(rownames(R))) {
      if (anyDuplicated(rownames(R)) || !setequal(rownames(R), states)) {
        stop("The rows of the rewards of epoch ", t, " must be the states: ",
             paste(states, collapse = ", "))
      }
      R <- R[states, , drop = FALSE]
    }
    if (!is.null(colnames(R))) {
      if (!setequal(colnames(R), actions)) {
        stop("The columns of the rewards of epoch ", t, " must be the actions: ",
             paste(actions, collapse = ", "))
      }
      R <- R[, actions, drop = FALSE]
    }
    R <- sign * R
    allowed <- !is.na(R) & R > -Inf
    if (any(rowSums(allowed) == 0)) {
      stop("At epoch ", t, " some states have no allowed action: ",
           paste(states[rowSums(allowed) == 0], collapse = ", "))
    }

    # Q[s, a] = r_t(s, a) + discount * sum_s' p_t(s' | s, a) v_{t+1}(s')
    Q <- matrix(-Inf, n, length(actions))
    for (k in seq_along(actions)) {
      m <- P[[k]]
      ok <- allowed[, k]
      rs <- as.numeric(rowSums(m))[ok]
      if (any(abs(rs - 1) > tol) || any(m[ok, , drop = FALSE] < 0)) {
        stop("At epoch ", t, " the transition matrix of action '", actions[k],
             "' has rows of allowed states that are not probability distributions")
      }
      Q[ok, k] <- R[ok, k] + discount * as.numeric(m %*% value[, t + 1])[ok]
    }

    best <- apply(Q, 1, max)
    # first action within rounding error of the maximum
    near <- Q >= best - sqrt(.Machine$double.eps) * pmax(1, abs(best))
    choice <- max.col(near, ties.method = "first")
    value[, t] <- best
    policy[, t] <- actions[choice]
  }

  list(value = sign * value, policy = policy, discount = discount,
       horizon = horizon, criterion = criterion)
}
