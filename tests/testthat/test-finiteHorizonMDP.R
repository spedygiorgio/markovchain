# finiteHorizonMDP(): backward induction for finite horizon MDPs

# Value of a deterministic Markov policy (one action per state and epoch),
# computed forward from the definition, for the brute-force check.
policyValue <- function(Pfun, Rfun, pol, horizon, discount, terminal) {
  n <- length(terminal)
  v <- terminal
  for (t in horizon:1) {
    P <- Pfun(t); R <- Rfun(t)
    Pt <- t(vapply(seq_len(n), function(s) P[[pol[s, t]]][s, ], numeric(n)))
    rt <- vapply(seq_len(n), function(s) R[s, pol[s, t]], numeric(1))
    v <- rt + discount * as.numeric(Pt %*% v)
  }
  v
}

randomStochastic <- function(n) {
  m <- matrix(runif(n * n), n, n)
  m / rowSums(m)
}

test_that("a two-state, two-epoch problem solved by hand", {
  states <- c("low", "high")
  P <- list(wait = matrix(c(0.5, 0.5, 0.2, 0.8), 2, byrow = TRUE,
                          dimnames = list(states, states)),
            invest = matrix(c(0.1, 0.9, 0, 1), 2, byrow = TRUE,
                            dimnames = list(states, states)))
  R <- cbind(wait = c(1, 3), invest = c(-1, 2))
  sol <- finiteHorizonMDP(P, R, horizon = 2, terminalValue = c(0, 10))
  # epoch 2: wait = r + P v3: low 1 + 5 = 6, high 3 + 8 = 11;
  #          invest: low -1 + 9 = 8, high 2 + 10 = 12
  expect_equal(unname(sol$value[, 2]), c(8, 12))
  expect_equal(unname(sol$policy[, 2]), c("invest", "invest"))
  # epoch 1: wait: low 1 + 0.5*8 + 0.5*12 = 11, high 3 + 0.2*8 + 0.8*12 = 14.2;
  #          invest: low -1 + 0.1*8 + 0.9*12 = 10.6, high 2 + 12 = 14
  expect_equal(unname(sol$value[, 1]), c(11, 14.2))
  expect_equal(unname(sol$policy[, 1]), c("wait", "wait"))
  expect_equal(unname(sol$value[, 3]), c(0, 10))
  expect_equal(rownames(sol$value), states)
})

test_that("backward induction agrees with enumeration of all policies (non-homogeneous)", {
  set.seed(123)
  n <- 3; horizon <- 3; actions <- c("a", "b")
  for (rep in 1:5) {
    Plist <- lapply(seq_len(horizon), function(t)
      setNames(lapply(actions, function(a) randomStochastic(n)), actions))
    Rlist <- lapply(seq_len(horizon), function(t)
      matrix(rnorm(n * 2), n, 2, dimnames = list(NULL, actions)))
    discount <- 0.9
    terminal <- rnorm(n)
    sol <- finiteHorizonMDP(Plist, Rlist, discount = discount,
                            terminalValue = terminal)
    expect_equal(sol$horizon, horizon)
    grid <- as.matrix(expand.grid(rep(list(actions), n * horizon),
                                  stringsAsFactors = FALSE))
    values <- apply(grid, 1, function(g) {
      policyValue(function(t) Plist[[t]], function(t) Rlist[[t]],
                  matrix(g, n, horizon), horizon, discount, terminal)
    })
    expect_equal(unname(sol$value[, 1]), apply(values, 1, max), tolerance = 1e-12)
    # the policy returned attains the optimal values
    expect_equal(policyValue(function(t) Plist[[t]], function(t) Rlist[[t]],
                             sol$policy, horizon, discount, terminal),
                 unname(sol$value[, 1]), tolerance = 1e-12)
  }
})

test_that("lists of epochs, functions, markovchain objects and sparse matrices agree", {
  set.seed(1)
  n <- 4; horizon <- 5; actions <- c("x", "y", "z")
  Plist <- lapply(seq_len(horizon), function(t)
    setNames(lapply(actions, function(a) {
      m <- randomStochastic(n); dimnames(m) <- list(letters[1:n], letters[1:n]); m
    }), actions))
  R <- matrix(rnorm(n * 3), n, 3, dimnames = list(NULL, actions))
  ref <- finiteHorizonMDP(Plist, R)
  expect_equal(finiteHorizonMDP(function(t) Plist[[t]], R, horizon = horizon), ref)
  expect_equal(finiteHorizonMDP(Plist, rep(list(R), horizon)), ref)
  expect_equal(finiteHorizonMDP(Plist, function(t) R, horizon = horizon), ref)
  # columns of the rewards matched by name
  expect_equal(finiteHorizonMDP(Plist, R[, c("z", "x", "y")]), ref)
  mcs <- lapply(Plist, function(P) lapply(P, function(m)
    new("markovchain", states = rownames(m), transitionMatrix = m)))
  expect_equal(finiteHorizonMDP(mcs, R), ref)
  sparse <- lapply(Plist, function(P) lapply(P, function(m) Matrix::Matrix(m, sparse = TRUE)))
  expect_equal(finiteHorizonMDP(sparse, R), ref)
  # a homogeneous process: the same matrices at every epoch
  expect_equal(finiteHorizonMDP(Plist[[1]], R, horizon = horizon),
               finiteHorizonMDP(rep(list(Plist[[1]]), horizon), R))
})

test_that("actions not allowed are never chosen and their rows are ignored", {
  states <- c("empty", "full")
  P <- list(fill = matrix(c(0, 1, 0, 0), 2, byrow = TRUE,   # row 'full' is zero
                          dimnames = list(states, states)),
            idle = diag(2))
  R <- cbind(fill = c(-1, NA), idle = c(0, 2))
  sol <- finiteHorizonMDP(P, R, horizon = 3)
  expect_true(all(sol$policy["full", ] == "idle"))
  expect_equal(unname(sol$policy["empty", ]), c("fill", "fill", "idle"))
  expect_equal(unname(sol$value[, 1]), c(3, 6))
  R2 <- R; R2[2, 1] <- -Inf
  expect_equal(finiteHorizonMDP(P, R2, horizon = 3), sol)
})

test_that("ties go to the first action and discounting is applied", {
  P <- list(a = diag(2), b = diag(2))
  sol <- finiteHorizonMDP(P, cbind(a = c(1, 1), b = c(1, 1)), horizon = 3,
                          discount = 0.5)
  expect_true(all(sol$policy == "a"))
  expect_equal(unname(sol$value[, 1]), rep(1 + 0.5 + 0.25, 2))
})

test_that("finiteHorizonMDP rejects invalid input", {
  P <- list(a = diag(2), b = matrix(0.5, 2, 2))
  R <- cbind(a = c(1, 2), b = c(0, 0))
  expect_error(finiteHorizonMDP(P, R), "'horizon' must be given")
  expect_error(finiteHorizonMDP(P, R, horizon = 0), "positive integer")
  expect_error(finiteHorizonMDP(P, R, horizon = 2, discount = 0), "\\(0, 1\\]")
  expect_error(finiteHorizonMDP(P, R, horizon = 2, terminalValue = 1:3), "terminalValue")
  expect_error(finiteHorizonMDP(list(diag(2)), R, horizon = 2), "named list")
  bad <- P; bad$b[1, 1] <- 0.4
  expect_error(finiteHorizonMDP(bad, R, horizon = 2), "not probability distributions")
  expect_error(finiteHorizonMDP(P, cbind(a = c(NA, 1), b = c(NA, 0)), horizon = 2),
               "no allowed action")
  expect_error(finiteHorizonMDP(P, cbind(a = 1:2, c = 1:2), horizon = 2),
               "must be the actions")
  expect_error(finiteHorizonMDP(rep(list(P), 3), R, horizon = 2), "one element per epoch")
  expect_error(finiteHorizonMDP(function(t) if (t == 1) P else list(a = diag(2)),
                                R, horizon = 2), "differ")
})
