# Chains built from events on a multidimensional state space: the common part of ctmcFromEvents() and
# dtmcFromEvents(). Every state of `space` gets a key (its values joined by sep). For each state and
# event with positive weight (a rate, or a probability per step) the destination is state + change,
# looked up among the keys; the weights of the events leading to each other state are added up.
# Returns the keys and the matrix of these weights, with a zero diagonal (events that leave the state
# unchanged are not recorded).
.chainFromEvents <- function(space, events, outside, sep, field = c("rate", "prob")) {
  field <- match.arg(field)
  what <- if (field == "rate") "rate" else "probability"
  if (!(is.data.frame(space) || is.matrix(space)) || nrow(space) < 1 || ncol(space) < 1) {
    stop("space must be a data frame or a matrix with one row per state.")
  }
  vars <- colnames(space)
  if (is.null(vars) || any(vars == "") || anyDuplicated(vars)) {
    stop("The columns of space must have distinct names.")
  }
  S <- as.matrix(as.data.frame(space))
  if (!is.numeric(S) || anyNA(S) || any(!is.finite(S))) {
    stop("The values of space must be finite numbers.")
  }
  dimnames(S) <- list(NULL, vars)
  if (!is.character(sep) || length(sep) != 1L || sep == "") {
    stop("sep must be a non-empty character string.")
  }
  keyOf <- function(v) paste(format(v, trim = TRUE, scientific = FALSE, digits = 15), collapse = sep)
  keys <- apply(S, 1, keyOf)
  if (anyDuplicated(keys)) {
    stop("space has repeated states: ", paste(unique(keys[duplicated(keys)]), collapse = "; "))
  }
  if (!is.list(events) || length(events) == 0 || is.null(names(events)) ||
      any(names(events) == "") || anyDuplicated(names(events))) {
    stop("events must be a list of events with distinct names.")
  }
  for (e in names(events)) {
    ev <- events[[e]]
    if (!is.list(ev) || is.null(ev$change) || is.null(ev[[field]])) {
      stop("Event '", e, "' must be a list with elements 'change' and '", field, "'.")
    }
  }

  # Change of an event as a vector in the order of the variables.
  asChange <- function(ch, e, state) {
    if (!is.numeric(ch) || length(ch) != length(vars) || anyNA(ch) || any(!is.finite(ch))) {
      stop("The change of event '", e, "' must be a numeric vector with one element per variable",
           if (!is.null(state)) paste0(" (state ", keyOf(state), ")"), ".")
    }
    if (!is.null(names(ch))) {
      if (!setequal(names(ch), vars)) {
        stop("The names of the change of event '", e, "' must be those of the variables: ",
             paste(vars, collapse = ", "))
      }
      ch <- ch[vars]
    }
    as.numeric(ch)
  }
  fixedChange <- lapply(names(events), function(e) {
    ch <- events[[e]]$change
    if (is.function(ch)) NULL else asChange(ch, e, NULL)
  })
  names(fixedChange) <- names(events)
  # bounds of each variable, for outside = "clamp"
  lower <- apply(S, 2, min)
  upper <- apply(S, 2, max)

  n <- nrow(S)
  W <- matrix(0, n, n, dimnames = list(keys, keys))
  for (i in seq_len(n)) {
    s <- S[i, ]
    for (e in names(events)) {
      ev <- events[[e]]
      w <- if (is.function(ev[[field]])) ev[[field]](s) else ev[[field]]
      if (!is.numeric(w) || length(w) != 1 || is.na(w) || !is.finite(w) || w < 0 ||
          (field == "prob" && w > 1)) {
        stop("The ", what, " of event '", e, "' in state ", keys[i], " must be a ",
             if (field == "prob") "number in [0, 1]." else "finite non-negative number.")
      }
      if (w == 0) next
      ch <- if (is.null(fixedChange[[e]])) asChange(ev$change(s), e, s) else fixedChange[[e]]
      dest <- s + ch
      if (outside == "clamp") {
        dest <- pmin(pmax(dest, lower), upper)
      }
      j <- match(keyOf(dest), keys)
      if (is.na(j)) {
        if (outside == "drop") next
        stop("Event '", e, "' leads from state ", keys[i], " to ", keyOf(dest),
             ", which is not in space; give it ", what, " 0 there or use outside = \"drop\"",
             if (field == "prob") " or \"clamp\"", ".")
      }
      if (j == i) next
      W[i, j] <- W[i, j] + w
    }
  }
  list(keys = keys, weights = W)
}

#' Build a discrete time Markov chain from events
#'
#' @description The discrete time counterpart of [ctmcFromEvents()]: builds
#'   the [`markovchain`][markovchain-class] of a system described by several
#'   variables from a list of events, each with the change it makes to the
#'   variables and its probability in one step, which may depend on the
#'   state. At most one event occurs in each step; with the remaining
#'   probability the state does not change.
#'
#' @param space The state space: a data frame or a matrix with one named
#'   column per variable and one row per state, the values being numbers.
#' @param events A named list of events. Each event is a list with elements
#'   \describe{
#'     \item{`change`}{The change of the state when the event occurs: a
#'       numeric vector with one element per variable (in the order of the
#'       columns of `space`, or named after them), or a function of the state
#'       returning one.}
#'     \item{`prob`}{The probability of the event in one step: a number in
#'       \eqn{[0, 1]}, or a function of the state returning one.}
#'   }
#'   The functions receive the state as a named numeric vector. In each state
#'   the probabilities of the events must add up to at most 1.
#' @param outside What to do when an event of positive probability leads
#'   outside `space`: `"error"` (default), since it usually reveals a missing
#'   boundary condition; `"drop"`, to block the event, so that the state does
#'   not change (as an arrival to a full system); or `"clamp"`, to move each
#'   variable to the nearest value between its minimum and maximum in
#'   `space` (as sales that cannot take a stock below zero), the resulting
#'   state having to be in `space`.
#' @param sep Separator of the values of the variables in the state names.
#' @param name Name of the chain.
#'
#' @details The probability of going from \eqn{s} to \eqn{s' \neq s} is the
#'   sum of the probabilities of the events that lead from \eqn{s} to
#'   \eqn{s'}; the probability of staying in \eqn{s} is one minus the sum of
#'   the others, so it includes the events that leave the state unchanged
#'   and those blocked or clamped to \eqn{s}. The states are named after the
#'   values of the variables joined by `sep`, for instance `"2,1"`.
#'
#'   Independent changes in the same step (an arrival and a departure, say)
#'   are written as one event per combination, with the product of the
#'   probabilities.
#'
#' @return A row-stochastic [`markovchain`][markovchain-class] object.
#'
#' @author Mauricio Ricardo Delgado Quintero
#' @seealso [ctmcFromEvents()], [boundedRandomWalk()], [thinningChain()]
#'
#' @examples
#' # Two machines, each up (1) or down (0): each machine that is up fails in
#' # a day with probability 0.1, and a single repairman fixes one machine
#' # that is down with probability 0.6 a day, the first one if both are down.
#' space <- expand.grid(m1 = 0:1, m2 = 0:1)
#' events <- list(
#'   fail1   = list(change = c(-1, 0), prob = function(s) 0.1 * s[["m1"]]),
#'   fail2   = list(change = c(0, -1), prob = function(s) 0.1 * s[["m2"]]),
#'   repair1 = list(change = c(1, 0), prob = function(s) if (s[["m1"]] == 0) 0.6 else 0),
#'   repair2 = list(change = c(0, 1),
#'                  prob = function(s) if (s[["m2"]] == 0 && s[["m1"]] == 1) 0.6 else 0)
#' )
#' machines <- dtmcFromEvents(space, events)
#' machines
#' steadyStates(machines)
#'
#' # Inventory of at most 3 units: a unit is sold with probability 0.3 a day
#' # and 2 units arrive with probability 0.2 (the excess is returned)
#' stock <- dtmcFromEvents(data.frame(units = 0:3), list(
#'   sale  = list(change = -1, prob = 0.3),
#'   order = list(change = 2, prob = 0.2)), outside = "clamp")
#' stock
#' @export
dtmcFromEvents <- function(space, events, outside = c("error", "drop", "clamp"), sep = ",",
                           name = "DTMC from events") {
  outside <- match.arg(outside)
  if (!is.character(name) || length(name) != 1L) {
    stop("name must be a single character string.")
  }
  m <- .chainFromEvents(space, events, outside, sep, field = "prob")
  P <- m$weights
  total <- rowSums(P)
  tol <- sqrt(.Machine$double.eps)
  if (any(total > 1 + tol)) {
    bad <- m$keys[total > 1 + tol]
    stop("The probabilities of the events leaving these states add up to more than 1: ",
         paste(bad, collapse = "; "))
  }
  diag(P) <- pmax(0, 1 - total)
  P <- P / rowSums(P)   # removes rounding error only

  new("markovchain", states = m$keys, byrow = TRUE, transitionMatrix = P, name = name)
}
