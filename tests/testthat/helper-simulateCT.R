# Reference implementation of the CTMC path simulation of the parametric
# bootstrap: the R loop that .simulateCT() used before it moved to C++
# (.simulateCTRcpp in src/bootstrapProperties.cpp). The tests check that the
# C++ code gives exactly the same counts and times for the same seed.
.simulateCTReference <- function(Q, paths) {
  N <- Q * 0
  Tt <- -diag(Q) * 0
  for (path in paths) {
    states <- as.character(path[[1]])
    i <- match(states[1], rownames(Q))
    fixed <- length(path) == 3L
    remaining <- if (fixed) path[[3]] - path[[2]][1] else Inf
    jumps <- sum(states[-1] != states[-length(states)])
    while (if (fixed) remaining > 0 else jumps > 0) {
      rate <- -Q[i, i]
      if (rate == 0 && !fixed) stop("absorbed before target jump count")
      wait <- if (rate == 0) Inf else stats::rexp(1, rate)
      Tt[i] <- Tt[i] + min(wait, remaining)
      if (wait >= remaining) break
      if (fixed && remaining - wait == remaining) stop("time step below precision")
      remaining <- remaining - wait
      prob <- Q[i, ]
      prob[i] <- 0
      j <- sample.int(length(prob), 1, prob = prob)
      N[i, j] <- N[i, j] + 1
      i <- j
      jumps <- jumps - 1
    }
  }
  list(counts = N, times = Tt)
}

# Reference implementation of the sufficient statistics of exact CTMC
# trajectories: the loop that .ctmcSufficient() used before it was
# vectorized. `trajectories` is a list of list(states, times[, endTime]) and
# `stateNames` the sorted states. The tests check that .ctmcSufficient()
# gives identical counts and times.
.ctmcSufficientReference <- function(trajectories, stateNames) {
  counts <- matrix(0, length(stateNames), length(stateNames),
                   dimnames = list(stateNames, stateNames))
  times <- stats::setNames(numeric(length(stateNames)), stateNames)
  for (tr in trajectories) {
    s <- as.character(tr[[1]])
    m <- length(s)
    if (length(tr) == 3L)
      times[s[m]] <- times[s[m]] + (tr[[3]] - tr[[2]][m])
    hold <- diff(as.double(tr[[2]]))
    for (k in seq_len(m - 1L)) {
      times[s[k]] <- times[s[k]] + hold[k]
      if (s[k] != s[k + 1L]) counts[s[k], s[k + 1L]] <- counts[s[k], s[k + 1L]] + 1
    }
  }
  list(counts = counts, times = times)
}

# A random exact CTMC trajectory list(states, times[, endTime]) of m visits
# from the generator Q (with state names), simulated in plain R.
.randomTrajectory <- function(Q, m, endTime = TRUE) {
  states <- rownames(Q)
  s <- character(m)
  t <- numeric(m)
  i <- 1L
  now <- 0
  for (k in seq_len(m)) {
    s[k] <- states[i]
    t[k] <- now
    now <- now + stats::rexp(1, -Q[i, i])
    p <- Q[i, ]
    p[i] <- 0
    i <- sample.int(nrow(Q), 1, prob = p)
  }
  if (endTime) list(s, t, endTime = now + stats::runif(1)) else list(s, t)
}
