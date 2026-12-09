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

test_that("an inventory problem reproduces an independent course implementation", {
  # State (demand of the period, inventory), 4 epochs. Producing adds 1000
  # units at a cost of 12000; each unit sold earns 30, unmet demand costs 5 a
  # unit and leftover stock 3 a unit; the inventory is capped at 3000 and the
  # next demand is uniform on its five values. Producing with demand 500 and
  # a full inventory is not allowed. Reference values from the loop-based
  # implementation of a probabilistic models course (Universidad de los Andes).
  demand <- c(500, 1000, 1500, 2000, 2500)
  inventory <- seq(0, 3000, by = 500)
  st <- expand.grid(demand = demand, inventory = inventory)
  names <- paste(st$demand, st$inventory, sep = ";")
  P <- lapply(c(wait = 0, produce = 1), function(a) {
    m <- matrix(0, nrow(st), nrow(st), dimnames = list(names, names))
    for (s in seq_len(nrow(st))) {
      left <- max(0, min(3000, 1000 * a + st$inventory[s] - st$demand[s]))
      m[s, st$inventory == left] <- 0.2
    }
    m
  })
  R <- sapply(c(wait = 0, produce = 1), function(a) {
    stock <- st$inventory + 1000 * a
    -12000 * a - 5 * pmax(st$demand - stock, 0) - 3 * pmax(stock - st$demand, 0) +
      30 * pmin(st$demand, stock)
  })
  R[st$demand == 500 & st$inventory == 3000, "produce"] <- NA
  sol <- finiteHorizonMDP(P, R, horizon = 4)

  expect_equal(unname(sol$value[, 1]),
               c(57136, 58540, 56040, 53540, 51040, 68872, 72136, 73540, 71040, 68540,
                 78200, 83872, 87136, 88540, 86040, 85336, 93200, 98872, 102136, 103540,
                 91004, 100336, 108200, 113872, 117136, 97336, 106004, 115336, 123200, 128872,
                 103004, 112336, 121004, 130336, 138200))
  expect_equal(unname(sol$value[, 4]),
               c(1500, 18000, 15500, 13000, 10500, 15000, 16500, 33000, 30500, 28000,
                 13500, 30000, 31500, 48000, 45500, 12000, 28500, 45000, 46500, 63000, 10500,
                 27000, 43500, 60000, 61500, 9000, 25500, 42000, 58500, 75000, 7500, 24000,
                 40500, 57000, 73500))
  produce <- c("11111111111111111111111110111100111",
               "11111111111111111111011110011100011",
               "11111111110111100111000110000100000",
               "11111011110011100011000010000000000")
  for (t in 1:4) {
    expect_equal(unname(sol$policy[, t]),
                 ifelse(strsplit(produce[t], "")[[1]] == "1", "produce", "wait"))
  }
})

test_that("criterion = 'min' minimizes costs and equals maximizing their opposites", {
  set.seed(7)
  n <- 4; horizon <- 4; actions <- c("a", "b", "c")
  Plist <- lapply(seq_len(horizon), function(t)
    setNames(lapply(actions, function(a) randomStochastic(n)), actions))
  C <- matrix(runif(n * 3, 0, 10), n, 3, dimnames = list(NULL, actions))
  terminal <- runif(n)
  smin <- finiteHorizonMDP(Plist, C, criterion = "min", discount = 0.95,
                           terminalValue = terminal)
  smax <- finiteHorizonMDP(Plist, -C, discount = 0.95, terminalValue = -terminal)
  expect_equal(smin$value, -smax$value)
  expect_equal(smin$policy, smax$policy)
  expect_equal(smin$criterion, "min")
  # Inf (or NA) marks an action not allowed when minimizing
  C2 <- C; C2[1, "a"] <- Inf; C2[2, "b"] <- NA
  s2 <- finiteHorizonMDP(Plist, C2, criterion = "min")
  expect_false(any(s2$policy[1, ] == "a"))
  expect_false(any(s2$policy[2, ] == "b"))
  C3 <- C; C3[1, ] <- -Inf
  expect_error(finiteHorizonMDP(Plist, C3, criterion = "min"), NA)
  C3[1, ] <- Inf
  expect_error(finiteHorizonMDP(Plist, C3, criterion = "min"), "no allowed action")
  expect_error(finiteHorizonMDP(Plist, C, criterion = "median"), "should be one of")
})

test_that("a non-homogeneous cost minimization reproduces an independent course implementation", {
  # Four zones with infected-population levels (bins of 25); each month the
  # level of a zone moves according to a triangular distribution whose mode
  # scales with the monthly rainfall; the decision is to do nothing or to
  # clean one zone (which resets it to the lowest level). 180 states,
  # 5 actions, 12 epochs. Reference values from the loop-based implementation
  # of a probabilistic models course project (Universidad de los Andes).
  ptri <- function(q, a, b, c) {
    ifelse(q <= a, 0, ifelse(q >= b, 1,
      ifelse(q <= c, (q - a)^2 / ((b - a) * (c - a)), 1 - (b - q)^2 / ((b - a) * (b - c)))))
  }
  nLevels <- c(5, 3, 6, 2)
  maxInf <- 25 * nLevels
  rain <- c(99, 79, 76, 96, 68, 59, 44, 71, 98, 112, 135, 136)
  idx <- as.matrix(expand.grid(lapply(nLevels, seq_len)))
  zone <- function(z, t) {
    lower <- 25 * (seq_len(nLevels[z]) - 1); upper <- lower + 25
    t(sapply(lower + 12.5, function(m) {
      mode <- min(maxInf[z], m * rain[t] / 100)
      ptri(upper, 0, maxInf[z], mode) - ptri(lower, 0, maxInf[z], mode)
    }))
  }
  transitions <- function(t) {
    Pz <- lapply(1:4, function(z) zone(z, t)[idx[, z], idx[, z]])
    clean <- lapply(1:4, function(z) matrix(idx[, z] == 1, nrow(idx), nrow(idx), byrow = TRUE) * 1)
    P <- list(none = Reduce(`*`, Pz))
    for (z in 1:4) P[[paste0("Z", z)]] <- Reduce(`*`, c(list(clean[[z]]), Pz[-z]))
    P
  }
  cost <- 35 * rowSums(sapply(1:4, function(z) 25 * (idx[, z] - 1) + 12.5))
  R <- matrix(cost, nrow(idx), 5, dimnames = list(NULL, c("none", paste0("Z", 1:4))))
  sol <- finiteHorizonMDP(transitions, R, horizon = 12, criterion = "min")

  expect_equal(unname(sol$value[c(1, 2, 3, 90, 180), 1]),
               c(47087.0219835236, 48131.8393296318, 49006.8393296318,
                 58690.1585273517, 59959.4439669637), tolerance = 1e-12)
  expect_equal(sum(sol$value[, 1]), 9608762.3145683240, tolerance = 1e-12)
  first <- paste0("4222242222422224422244222442224442244422444224444244442444424444444444",
                  "4444444444444444444442222422224222244222442224422244422444224442244442",
                  "4444244442444444444444444444444444444444")
  expect_equal(unname(sol$policy[, 1]),
               colnames(R)[as.integer(strsplit(first, "")[[1]])])
  expect_equal(as.vector(table(factor(sol$policy, levels = colnames(R)))),
               c(180, 624, 4, 1352, 0))
})

test_that("states are matched by name, not by position (regression)", {
  # Example from the review of the pull request: action y takes every state to
  # "b", but its markovchain lists the states in the order (b, a).
  P1 <- new("markovchain", states = c("a", "b"), transitionMatrix = diag(2))
  P2 <- new("markovchain", states = c("b", "a"),
            transitionMatrix = matrix(c(1, 0, 1, 0), 2, byrow = TRUE))
  r <- matrix(0, 2, 2, dimnames = list(NULL, c("x", "y")))
  sol <- finiteHorizonMDP(list(x = P1, y = P2), r, horizon = 1,
                          terminalValue = c(a = 0, b = 10))
  expect_equal(sol$value[, 1], c(a = 10, b = 10))
  expect_equal(sol$policy[, 1], c(a = "y", b = "x"))

  # terminalValue and the rows of rewards in another order are reordered too
  sol2 <- finiteHorizonMDP(list(x = P1, y = P2),
                           matrix(c(1, 2, 0, 0), 2, dimnames = list(c("b", "a"), c("x", "y"))),
                           horizon = 1, terminalValue = c(b = 10, a = 0))
  expect_equal(sol2$value[, 1], c(a = 10, b = 11))
  expect_equal(sol2$value[, 2], c(a = 0, b = 10))

  # the same problem with named matrices in another order, homogeneous over 3 epochs,
  # agrees with the one with all the matrices in the same order
  set.seed(5)
  rnd <- function() prop.table(matrix(runif(9), 3), 1)
  st <- c("lo", "mid", "hi")
  A <- rnd(); B <- rnd(); dimnames(A) <- dimnames(B) <- list(st, st)
  R <- matrix(runif(6), 3, dimnames = list(st, c("A", "B")))
  ref <- finiteHorizonMDP(list(A = A, B = B), R, horizon = 3, terminalValue = c(1, 2, 3))
  perm <- c("hi", "lo", "mid")
  alt <- finiteHorizonMDP(list(A = A, B = B[perm, perm]), R[perm, ], horizon = 3,
                          terminalValue = c(lo = 1, mid = 2, hi = 3)[perm])
  expect_equal(alt, ref)

  # different epochs may also list the states in different orders
  epochs <- list(list(A = A, B = B), list(A = A[perm, perm], B = B[rev(st), rev(st)]))
  expect_equal(finiteHorizonMDP(epochs, R, terminalValue = 1:3)$value,
               finiteHorizonMDP(list(list(A = A, B = B), list(A = A, B = B)), R,
                                terminalValue = 1:3)$value)

  # names that are not the same set of states are an error
  C <- B; dimnames(C) <- list(c("lo", "mid", "top"), c("lo", "mid", "top"))
  expect_error(finiteHorizonMDP(list(A = A, B = C), R, horizon = 1), "not those of the first action")
  expect_error(finiteHorizonMDP(list(A = A, B = B), R, horizon = 1,
                                terminalValue = c(lo = 1, mid = 2, top = 3)), "terminalValue")
  R2 <- R; rownames(R2) <- c("lo", "mid", "top")
  expect_error(finiteHorizonMDP(list(A = A, B = B), R2, horizon = 1), "rows of the rewards")
})

test_that("finiteHorizonMDP covers the remaining input forms and checks", {
  P <- list(a = diag(2), b = matrix(0.5, 2, 2))
  R <- cbind(a = c(1, 2), b = c(0, 0))
  # horizon taken from a list of rewards when the transitions are homogeneous
  sol <- finiteHorizonMDP(P, list(R, R, R))
  expect_equal(sol$horizon, 3)
  expect_equal(sol$value, finiteHorizonMDP(P, R, horizon = 3)$value)
  expect_error(finiteHorizonMDP(P, list(R, R), horizon = 3), "'rewards' must have one element per epoch")
  expect_error(finiteHorizonMDP(list(a = matrix(0.5, 2, 3), b = diag(2)), R, horizon = 1),
               "square matrices")
  # the states may be named by the column names only
  Pc <- lapply(P, function(m) { colnames(m) <- c("x", "y"); m })
  expect_equal(rownames(finiteHorizonMDP(Pc, R, horizon = 1)$value), c("x", "y"))
  Pd <- lapply(P, function(m) { dimnames(m) <- list(c("x", "x"), c("x", "x")); m })
  expect_error(finiteHorizonMDP(Pd, R, horizon = 1), "unique names")
  expect_error(finiteHorizonMDP(function(t) if (t == 1) P else list(a = diag(3), b = diag(3)),
                                R, horizon = 2), "must all have 2 states")
  expect_error(finiteHorizonMDP(P, cbind(R, c = 0), horizon = 1), "must be a 2 x 2 matrix")
})
