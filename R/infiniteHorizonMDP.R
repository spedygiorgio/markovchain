#' @include classesAndMethods.R
NULL

# Transition matrices of a Markov decision process, as a named list of dense matrices on the same
# states. Matrices with row or column names (markovchain objects, named matrices) are matched by
# name and reordered to the states of the first named action; matrices without names are taken in
# the order of those states. Returns the matrices and the state names (NULL if no matrix has names).
.mdpActionMatrices <- function(transitions) {
  if (!is.list(transitions) || is.function(transitions) || length(transitions) == 0 ||
      is.null(names(transitions)) || any(names(transitions) == "") ||
      anyDuplicated(names(transitions))) {
    stop("'transitions' must be a list with one matrix per action, named by the distinct actions")
  }
  P <- lapply(transitions, function(m) {
    if (is(m, "markovchain")) {
      m <- if (m@byrow) m@transitionMatrix else t(m@transitionMatrix)
    }
    if (!(is.matrix(m) || is(m, "Matrix")) || nrow(m) != ncol(m)) {
      stop("The transition matrices must be square matrices or markovchain objects")
    }
    m
  })
  n <- nrow(P[[1]])
  if (any(vapply(P, nrow, numeric(1)) != n)) {
    stop("The transition matrices must all have ", n, " states")
  }
  named <- Filter(function(m) !is.null(rownames(m)) || !is.null(colnames(m)), P)
  states <- if (length(named) > 0) {
    if (!is.null(rownames(named[[1]]))) rownames(named[[1]]) else colnames(named[[1]])
  } else {
    NULL
  }
  if (!is.null(states) && (anyDuplicated(states) || anyNA(states))) {
    stop("The states of the transition matrices must have unique names")
  }
  matchStates <- function(nm, a) {
    if (is.null(nm) || is.null(states)) {
      return(seq_len(n))
    }
    if (anyDuplicated(nm) || !setequal(nm, states)) {
      stop("The states of the transition matrix of action '", a,
           "' are not those of the other actions: ", paste(states, collapse = ", "))
    }
    match(states, nm)
  }
  for (a in names(P)) {
    m <- P[[a]]
    m <- m[matchStates(rownames(m), a), matchStates(colnames(m), a), drop = FALSE]
    P[[a]] <- matrix(as.numeric(as.matrix(m)), n, n)
  }
  list(P = P, states = states, n = n)
}

# Rewards of a Markov decision process as a states x actions matrix in the order of the states and
# the actions, multiplied by `sign` (so that the problem is a maximization); NA marks the actions
# that are not allowed (NA or -Inf after the sign change). Also checks that the allowed rows of the
# transition matrices are probability distributions and that every state has an allowed action.
.mdpRewards <- function(rewards, P, states, sign, tol) {
  actions <- names(P)
  n <- nrow(P[[1]])
  R <- as.matrix(rewards)
  if (!is.numeric(R) || nrow(R) != n || ncol(R) != length(actions)) {
    stop("'rewards' must be a ", n, " x ", length(actions), " matrix (states x actions)")
  }
  if (!is.null(colnames(R))) {
    if (anyDuplicated(colnames(R)) || !setequal(colnames(R), actions)) {
      stop("The columns of 'rewards' must be the actions: ", paste(actions, collapse = ", "))
    }
    R <- R[, actions, drop = FALSE]
  }
  if (!is.null(states) && !is.null(rownames(R))) {
    if (anyDuplicated(rownames(R)) || !setequal(rownames(R), states)) {
      stop("The rows of 'rewards' must be the states: ", paste(states, collapse = ", "))
    }
    R <- R[states, , drop = FALSE]
  }
  R <- sign * unname(R)
  R[!is.na(R) & R == -Inf] <- NA
  if (any(!is.na(R) & !is.finite(R))) {
    stop("The rewards of allowed actions must be finite")
  }
  allowed <- !is.na(R)
  if (any(rowSums(allowed) == 0)) {
    bad <- which(rowSums(allowed) == 0)
    stop("Some states have no allowed action: ",
         paste(if (is.null(states)) bad else states[bad], collapse = ", "))
  }
  for (k in seq_along(actions)) {
    ok <- allowed[, k]
    m <- P[[k]][ok, , drop = FALSE]
    if (any(m < 0) || any(abs(rowSums(m) - 1) > tol)) {
      stop("The transition matrix of action '", actions[k],
           "' has rows of allowed states that are not probability distributions")
    }
  }
  R
}

# Q[s, a] = r(s, a) + factor * sum_s' p(s' | s, a) v(s'), -Inf for actions not allowed.
.mdpQ <- function(R, P, v, factor) {
  Q <- matrix(-Inf, nrow(R), ncol(R))
  for (k in seq_len(ncol(R))) {
    ok <- !is.na(R[, k])
    Q[ok, k] <- R[ok, k] + factor * as.numeric(P[[k]] %*% v)[ok]
  }
  Q
}

# Greedy actions: the first maximizing action, or the current one if it is within rounding error
# of the maximum (which makes policy iteration stop instead of cycling among ties).
.mdpGreedy <- function(Q, current = NULL) {
  best <- apply(Q, 1, max)
  near <- Q >= best - sqrt(.Machine$double.eps) * pmax(1, abs(best))
  choice <- max.col(near, ties.method = "first")
  if (!is.null(current)) {
    keep <- near[cbind(seq_len(nrow(Q)), current)]
    choice[keep] <- current[keep]
  }
  choice
}

# Transition matrix and reward vector of a stationary deterministic policy.
.mdpPolicyChain <- function(R, P, policy) {
  n <- nrow(R)
  Ppi <- matrix(0, n, n)
  for (k in unique(policy)) {
    s <- which(policy == k)
    Ppi[s, ] <- P[[k]][s, , drop = FALSE]
  }
  list(P = Ppi, r = R[cbind(seq_len(n), policy)])
}

#' Infinite horizon Markov decision processes
#'
#' @description Solves a stationary Markov decision process over an infinite
#'   horizon, with the same input as [finiteHorizonMDP()]: the expected total
#'   discounted reward is maximized (`type = "discounted"`), solving the
#'   Bellman equation
#'   \deqn{v(s) = \max_{a \in A(s)} \left\{ r(s, a) + \delta \sum_{s'}
#'     p(s' \mid s, a) \, v(s') \right\},}{v(s) = max_a { r(s, a) + delta sum_s' p(s' | s, a) v(s') },}
#'   or the long run average reward per period (`type = "average"`), solving
#'   \deqn{g + h(s) = \max_{a \in A(s)} \left\{ r(s, a) + \sum_{s'}
#'     p(s' \mid s, a) \, h(s') \right\}.}{g + h(s) = max_a { r(s, a) + sum_s' p(s' | s, a) h(s') }.}
#'   With `criterion = "min"` the rewards are costs and the maximum is
#'   replaced by a minimum.
#'
#'   This function is experimental: its arguments and the structure of its
#'   result may change in future versions.
#'
#' @param transitions A named list with one square matrix per action, whose
#'   row `s` is the distribution of the next state when the action is taken
#'   in state `s`; [`markovchain`][markovchain-class] objects and sparse
#'   matrices (from the `Matrix` package) are accepted. Matrices with row and
#'   column names are matched by state name, and it is an error if their
#'   names are not the same set of states; matrices without names are
#'   matched by position. The names of the actions are those of the list.
#' @param rewards The immediate rewards: a matrix with one row per state and
#'   one column per action, matched to the actions by name if it has column
#'   names and to the states by name if it and the matrices have row names,
#'   otherwise by position. A reward `NA`, or `-Inf` when maximizing (`Inf`
#'   when minimizing), means that the action is not allowed in that state:
#'   its row of the transition matrix is then ignored, and may be zero.
#' @param discount Discount factor \eqn{\delta} in \eqn{[0, 1)}, for
#'   `type = "discounted"`.
#' @param type `"discounted"` (default) for the expected total discounted
#'   reward, or `"average"` for the long run average reward per period.
#' @param method `"policy"` (default) for policy iteration, or `"value"` for
#'   value iteration (relative value iteration with `type = "average"`).
#' @param criterion `"max"` (default) to maximize rewards, or `"min"` to
#'   minimize costs.
#' @param tol For value iteration, the tolerance of the stopping rule (see
#'   Details). Also the tolerance for the rows of the transition matrices of
#'   allowed actions to sum to 1.
#' @param maxIter Maximum number of iterations.
#'
#' @details Policy iteration (Puterman 1994, Sections 6.4 and 8.6) evaluates
#'   the current policy exactly, solving \eqn{(I - \delta P_\pi) v = r_\pi},
#'   or, with `type = "average"`, \eqn{g 1 + (I - P_\pi) h = r_\pi} with
#'   \eqn{h} of the first state equal to 0, and improves it greedily, keeping
#'   the current action when it is still optimal; it ends in a finite number
#'   of iterations with an optimal policy and its exact value. The average
#'   reward case assumes a unichain model (every stationary policy has a
#'   single recurrent class); otherwise the evaluation system may be
#'   singular and an error is given.
#'
#'   Value iteration (Section 6.3) stops when
#'   \eqn{\max_s |v_{k+1}(s) - v_k(s)| < \epsilon (1 - \delta) / (2 \delta)},
#'   with \eqn{\epsilon} = `tol`, which guarantees that the returned policy
#'   is \eqn{\epsilon}-optimal and that the returned values are within
#'   \eqn{\epsilon / 2} of the optimal ones. Relative value iteration
#'   (Section 8.5.5) is applied to the aperiodic transformation
#'   \eqn{\tilde P = (P + I) / 2}, \eqn{\tilde r = r / 2}, which has the same
#'   optimal policies and half the gain, and stops when the span of
#'   \eqn{v_{k+1} - v_k} is less than `tol`.
#'
#'   The optimal policy can be turned into a Markov chain with
#'   [inducedChain()], to study it with the methods for
#'   [`markovchain`][markovchain-class] objects.
#'
#' @return A list with elements
#'   \item{value}{With `type = "discounted"`, the optimal expected total
#'     discounted reward (or cost) from each state, a named vector.}
#'   \item{gain, bias}{With `type = "average"`, the optimal average reward
#'     (or cost) per period and the bias (relative values) of each state,
#'     with the bias of the first state equal to 0.}
#'   \item{policy}{The optimal action in each state, a named character
#'     vector.}
#'   \item{iterations, converged}{The number of iterations and whether the
#'     stopping rule was met before `maxIter`.}
#'   \item{type, method, criterion, discount}{The arguments.}
#'
#' @references Puterman, M. L. (1994). Markov Decision Processes: Discrete
#'   Stochastic Dynamic Programming. Wiley. Chapters 6 and 8.
#'
#'   Howard, R. A. (1960). Dynamic Programming and Markov Processes. MIT
#'   Press.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @seealso [finiteHorizonMDP()] for a finite number of epochs, possibly
#'   non-homogeneous; [inducedChain()].
#' @examples
#' # Puterman (1994), Section 3.1: in state s1 action a1 earns 5 and moves to
#' # s1 or s2 with probability 1/2, action a2 earns 10 and moves to s2;
#' # s2 only allows a1, earns -1 and stays.
#' states <- c("s1", "s2")
#' a1 <- matrix(c(0.5, 0.5, 0, 1), 2, byrow = TRUE, dimnames = list(states, states))
#' a2 <- matrix(c(0, 1, 0, 0), 2, byrow = TRUE, dimnames = list(states, states))
#' rewards <- cbind(a1 = c(5, -1), a2 = c(10, NA))
#' infiniteHorizonMDP(list(a1 = a1, a2 = a2), rewards, discount = 0.95)
#' infiniteHorizonMDP(list(a1 = a1, a2 = a2), rewards, discount = 0.95,
#'                    method = "value")
#'
#' # Machine replacement, minimizing the average cost per period: a machine
#' # in condition 1 (new) to 4 (bad) is kept or replaced by a new one.
#' cond <- as.character(1:4)
#' keep <- matrix(c(0.5, 0.4, 0.1, 0,
#'                  0,   0.5, 0.4, 0.1,
#'                  0,   0,   0.6, 0.4,
#'                  0,   0,   0,   1), 4, byrow = TRUE, dimnames = list(cond, cond))
#' replace <- matrix(keep[1, ], 4, 4, byrow = TRUE, dimnames = list(cond, cond))
#' costs <- cbind(keep = c(0, 10, 30, 80), replace = 40)
#' sol <- infiniteHorizonMDP(list(keep = keep, replace = replace), costs,
#'                           type = "average", criterion = "min")
#' sol
#' steadyStates(inducedChain(list(keep = keep, replace = replace), sol))
#' @export
infiniteHorizonMDP <- function(transitions, rewards, discount,
                               type = c("discounted", "average"),
                               method = c("policy", "value"),
                               criterion = c("max", "min"),
                               tol = 1e-8, maxIter = 10000) {
  type <- match.arg(type)
  method <- match.arg(method)
  criterion <- match.arg(criterion)
  sign <- if (criterion == "max") 1 else -1
  if (type == "discounted") {
    if (missing(discount) || !is.numeric(discount) || length(discount) != 1 ||
        is.na(discount) || discount < 0 || discount >= 1) {
      stop("'discount' must be a number in [0, 1) with type = \"discounted\"")
    }
  } else {
    discount <- NULL
  }
  if (!is.numeric(tol) || length(tol) != 1 || is.na(tol) || tol <= 0) {
    stop("'tol' must be a positive number")
  }
  if (!is.numeric(maxIter) || length(maxIter) != 1 || is.na(maxIter) || maxIter < 1) {
    stop("'maxIter' must be a positive integer")
  }

  pm <- .mdpActionMatrices(transitions)
  P <- pm$P
  n <- pm$n
  states <- if (is.null(pm$states)) as.character(seq_len(n)) else pm$states
  actions <- names(P)
  R <- .mdpRewards(rewards, P, pm$states, sign, tol)
  Rq <- R
  Rq[is.na(Rq)] <- -Inf

  iterations <- 0
  converged <- FALSE
  out <- list()

  if (type == "discounted" && method == "policy") {
    policy <- .mdpGreedy(Rq)
    repeat {
      iterations <- iterations + 1
      pc <- .mdpPolicyChain(R, P, policy)
      v <- solve(diag(n) - discount * pc$P, pc$r)
      newPolicy <- .mdpGreedy(.mdpQ(R, P, v, discount), policy)
      if (all(newPolicy == policy)) {
        converged <- TRUE
        break
      }
      policy <- newPolicy
      if (iterations >= maxIter) break
    }
    out$value <- sign * v
  } else if (type == "discounted") {
    v <- numeric(n)
    threshold <- if (discount > 0) tol * (1 - discount) / (2 * discount) else Inf
    repeat {
      iterations <- iterations + 1
      Q <- .mdpQ(R, P, v, discount)
      vNew <- apply(Q, 1, max)
      done <- max(abs(vNew - v)) < threshold
      v <- vNew
      if (done) {
        converged <- TRUE
        break
      }
      if (iterations >= maxIter) break
    }
    policy <- .mdpGreedy(.mdpQ(R, P, v, discount))
    out$value <- sign * v
  } else if (method == "policy") {
    policy <- .mdpGreedy(Rq)
    repeat {
      iterations <- iterations + 1
      pc <- .mdpPolicyChain(R, P, policy)
      # unknowns (g, h_2, ..., h_n), with h_1 = 0:  g + h_s - sum_s' P[s, s'] h_s' = r_s
      A <- cbind(1, (diag(n) - pc$P)[, -1, drop = FALSE])
      x <- tryCatch(solve(A, pc$r), error = function(e) {
        stop("The evaluation of a policy is singular: the model may not be unichain")
      })
      g <- x[1]
      h <- c(0, x[-1])
      newPolicy <- .mdpGreedy(.mdpQ(R, P, h, 1), policy)
      if (all(newPolicy == policy)) {
        converged <- TRUE
        break
      }
      policy <- newPolicy
      if (iterations >= maxIter) break
    }
    out$gain <- sign * g
    out$bias <- stats::setNames(sign * h, states)
  } else {
    # relative value iteration on the aperiodic transformation (P + I) / 2, r / 2
    Pt <- lapply(P, function(m) (m + diag(n)) / 2)
    Rt <- R / 2
    w <- numeric(n)
    repeat {
      iterations <- iterations + 1
      vNew <- apply(.mdpQ(Rt, Pt, w, 1), 1, max)
      d <- vNew - w
      done <- max(d) - min(d) < tol
      w <- vNew - vNew[1]
      if (done) {
        converged <- TRUE
        break
      }
      if (iterations >= maxIter) break
    }
    g <- (max(d) + min(d))   # twice the gain of the transformed model
    policy <- .mdpGreedy(.mdpQ(R, P, w, 1))
    out$gain <- sign * g
    out$bias <- stats::setNames(sign * w, states)
  }

  if (!is.null(out$value)) {
    names(out$value) <- states
  }
  out$policy <- stats::setNames(actions[policy], states)
  out$iterations <- iterations
  out$converged <- converged
  if (!converged) {
    warning("The stopping rule was not met in ", maxIter, " iterations")
  }
  out$type <- type
  out$method <- method
  out$criterion <- criterion
  out$discount <- discount
  out
}

#' Markov chain induced by a policy of a Markov decision process
#'
#' @description Builds the [`markovchain`][markovchain-class] followed by a
#'   Markov decision process under a stationary deterministic policy: row
#'   `s` of its transition matrix is row `s` of the matrix of the action the
#'   policy takes in `s`. It lets an optimal policy, or a heuristic one such
#'   as an \eqn{(s, S)} inventory rule, be studied with [steadyStates()],
#'   [meanFirstPassageTime()] and the other methods for Markov chains.
#'
#' @param transitions A named list with one transition matrix per action, as
#'   in [infiniteHorizonMDP()].
#' @param policy The action taken in each state: a character vector of
#'   action names or an integer vector of action positions, with one element
#'   per state (matched to the states by name if it has names, otherwise by
#'   position), or the result of [infiniteHorizonMDP()].
#' @param states Optional names of the states, used when the matrices have
#'   no names. Defaults to the names of the matrices, or `1, ..., n`.
#' @param name Name of the chain.
#'
#' @return A row-stochastic [`markovchain`][markovchain-class] object.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @seealso [infiniteHorizonMDP()], [finiteHorizonMDP()]
#' @examples
#' cond <- as.character(1:4)
#' keep <- matrix(c(0.5, 0.4, 0.1, 0,
#'                  0,   0.5, 0.4, 0.1,
#'                  0,   0,   0.6, 0.4,
#'                  0,   0,   0,   1), 4, byrow = TRUE, dimnames = list(cond, cond))
#' replace <- matrix(keep[1, ], 4, 4, byrow = TRUE, dimnames = list(cond, cond))
#' # replace only when the machine is in condition 4
#' rule <- inducedChain(list(keep = keep, replace = replace),
#'                      c("keep", "keep", "keep", "replace"))
#' rule
#' steadyStates(rule)
#' @export
inducedChain <- function(transitions, policy, states = NULL, name = "Induced MDP chain") {
  pm <- .mdpActionMatrices(transitions)
  P <- pm$P
  n <- pm$n
  actions <- names(P)
  if (is.null(pm$states)) {
    if (is.null(states)) {
      states <- as.character(seq_len(n))
    } else if (!is.character(states) || length(states) != n || anyNA(states) ||
               anyDuplicated(states)) {
      stop("'states', if supplied, must be ", n, " unique, non-missing names")
    }
  } else {
    if (!is.null(states) && !identical(as.character(states), pm$states)) {
      stop("'states' must be the names of the states of the matrices, in their order")
    }
    states <- pm$states
  }
  if (is.list(policy) && !is.null(policy$policy)) {
    policy <- policy$policy
  }
  if (!(is.character(policy) || is.numeric(policy)) || length(policy) != n || anyNA(policy)) {
    stop("'policy' must give one action per state, by name or by position")
  }
  if (!is.null(names(policy)) && !is.null(pm$states)) {
    if (anyDuplicated(names(policy)) || !setequal(names(policy), states)) {
      stop("The names of 'policy' must be the states: ", paste(states, collapse = ", "))
    }
    policy <- policy[states]
  }
  k <- if (is.character(policy)) match(policy, actions) else {
    if (any(policy != round(policy))) NA else as.integer(policy)
  }
  if (anyNA(k) || any(k < 1 | k > length(actions))) {
    stop("'policy' must give actions among: ", paste(actions, collapse = ", "))
  }
  Ppi <- matrix(0, n, n, dimnames = list(states, states))
  for (s in seq_len(n)) {
    Ppi[s, ] <- P[[k[s]]][s, ]
  }
  if (any(Ppi < 0) || any(abs(rowSums(Ppi) - 1) > sqrt(.Machine$double.eps))) {
    bad <- states[abs(rowSums(Ppi) - 1) > sqrt(.Machine$double.eps) | rowSums(Ppi < 0) > 0]
    stop("The rows of the chosen actions are not probability distributions in states: ",
         paste(bad, collapse = ", "))
  }
  new("markovchain", states = states, byrow = TRUE, transitionMatrix = Ppi, name = name)
}
