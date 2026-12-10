# infiniteHorizonMDP() and inducedChain()

puterman <- function() {
  states <- c("s1", "s2")
  a1 <- matrix(c(0.5, 0.5, 0, 1), 2, byrow = TRUE, dimnames = list(states, states))
  a2 <- matrix(c(0, 1, 0, 0), 2, byrow = TRUE, dimnames = list(states, states))
  list(P = list(a1 = a1, a2 = a2), r = cbind(a1 = c(5, -1), a2 = c(10, NA)))
}

# a random MDP with every transition probability positive (so it is unichain)
randomMDP <- function(n, A, seed) {
  set.seed(seed)
  st <- paste0("x", 1:n)
  P <- lapply(1:A, function(a) {
    m <- matrix(runif(n * n, 0.05, 1), n)
    m <- m / rowSums(m)
    dimnames(m) <- list(st, st)
    m
  })
  names(P) <- paste0("a", 1:A)
  R <- matrix(round(runif(n * A, -5, 10), 2), n, A, dimnames = list(st, names(P)))
  list(P = P, r = R)
}

# all deterministic stationary policies, as matrices of action indices
allPolicies <- function(n, A) as.matrix(expand.grid(rep(list(1:A), n)))

test_that("the two-state example of Puterman (1994) is solved exactly", {
  m <- puterman()
  for (method in c("policy", "value")) {
    sol <- infiniteHorizonMDP(m$P, m$r, discount = 0.95, method = method, tol = 1e-10)
    expect_equal(sol$value, c(s1 = -4.5 / 0.525, s2 = -20), tolerance = 1e-9)
    expect_equal(sol$policy, c(s1 = "a1", s2 = "a1"))
    expect_true(sol$converged)
  }
  # with a smaller discount factor the immediate reward of a2 wins:
  # a1 gives 5 + d (v1 + v2) / 2, a2 gives 10 + d v2, with v2 = -1 / (1 - d)
  d <- 0.5
  sol <- infiniteHorizonMDP(m$P, m$r, discount = d)
  expect_equal(sol$value[["s1"]], 10 + d * (-1 / (1 - d)))
  expect_equal(sol$policy[["s1"]], "a2")
  # average reward: s2 is absorbing with reward -1, so every policy has gain -1;
  # the bias with h(s1) = 0 is h(s2) = -12 under a1 and -11 under a2
  for (method in c("policy", "value")) {
    sol <- infiniteHorizonMDP(m$P, m$r, type = "average", method = method, tol = 1e-12)
    expect_equal(sol$gain, -1, tolerance = 1e-9)
    expect_equal(sol$policy, c(s1 = "a1", s2 = "a1"))
  }
  expect_equal(infiniteHorizonMDP(m$P, m$r, type = "average")$bias, c(s1 = 0, s2 = -12))
})

test_that("the discounted optimum agrees with enumeration of all policies", {
  for (seed in 1:5) {
    m <- randomMDP(4, 3, seed)
    d <- 0.9
    vals <- apply(allPolicies(4, 3), 1, function(pol) {
      Ppi <- t(sapply(1:4, function(s) m$P[[pol[s]]][s, ]))
      solve(diag(4) - d * Ppi, m$r[cbind(1:4, pol)])
    })
    best <- apply(vals, 1, max)
    pi <- infiniteHorizonMDP(m$P, m$r, discount = d)
    expect_equal(unname(pi$value), unname(best), tolerance = 1e-10)
    vi <- infiniteHorizonMDP(m$P, m$r, discount = d, method = "value", tol = 1e-8)
    expect_true(max(abs(vi$value - pi$value)) < 1e-8)
    expect_equal(vi$policy, pi$policy)
    # minimizing costs is maximizing their opposites
    mn <- infiniteHorizonMDP(m$P, -m$r, discount = d, criterion = "min")
    expect_equal(mn$value, -pi$value)
    expect_equal(mn$policy, pi$policy)
  }
})

test_that("the average reward optimum agrees with enumeration of all policies", {
  for (seed in 1:5) {
    m <- randomMDP(4, 3, seed)
    gains <- apply(allPolicies(4, 3), 1, function(pol) {
      Ppi <- t(sapply(1:4, function(s) m$P[[pol[s]]][s, ]))
      ch <- new("markovchain", transitionMatrix = Ppi)
      sum(as.numeric(steadyStates(ch)) * m$r[cbind(1:4, pol)])
    })
    pi <- infiniteHorizonMDP(m$P, m$r, type = "average")
    expect_equal(pi$gain, max(gains), tolerance = 1e-10)
    rvi <- infiniteHorizonMDP(m$P, m$r, type = "average", method = "value", tol = 1e-11)
    expect_equal(rvi$gain, pi$gain, tolerance = 1e-8)
    expect_equal(rvi$bias, pi$bias, tolerance = 1e-6)
    expect_equal(rvi$policy, pi$policy)
    # the gain is the stationary reward of the induced chain
    ch <- inducedChain(m$P, pi)
    expect_equal(sum(as.numeric(steadyStates(ch)) * m$r[cbind(1:4, match(pi$policy, names(m$P)))]),
                 pi$gain)
    # and the bias solves g + h = r_pi + P_pi h
    Ppi <- ch@transitionMatrix
    rpi <- m$r[cbind(1:4, match(pi$policy, names(m$P)))]
    expect_equal(unname(pi$gain + pi$bias), unname(rpi + as.numeric(Ppi %*% pi$bias)))
  }
})

test_that("a long finite horizon converges to the discounted infinite horizon", {
  m <- randomMDP(5, 2, 7)
  inf <- infiniteHorizonMDP(m$P, m$r, discount = 0.8)
  fin <- finiteHorizonMDP(m$P, m$r, horizon = 200, discount = 0.8)
  expect_equal(fin$value[, 1], inf$value, tolerance = 1e-10)
  expect_equal(fin$policy[, 1], inf$policy)
})

test_that("states are matched by name; sparse matrices and markovchain objects", {
  m <- puterman()
  perm <- c("s2", "s1")
  # a2 as a markovchain with the states in the order (s2, s1): s1 -> s2, and the
  # row of s2, where a2 is not allowed, is any distribution
  a2 <- new("markovchain", states = perm,
            transitionMatrix = matrix(c(1, 0, 1, 0), 2, byrow = TRUE), name = "a2")
  r2 <- m$r[c(2, 1), ]
  rownames(r2) <- perm
  sol <- infiniteHorizonMDP(list(a1 = m$P$a1, a2 = a2), r2, discount = 0.95)
  ref <- infiniteHorizonMDP(m$P, m$r, discount = 0.95)
  expect_equal(sol$value, ref$value)
  sparse <- lapply(m$P, Matrix::Matrix, sparse = TRUE)
  expect_equal(infiniteHorizonMDP(sparse, m$r, discount = 0.95)$value, ref$value)
  # matrices without names give states 1, ..., n
  un <- lapply(m$P, unname)
  expect_named(infiniteHorizonMDP(un, unname(m$r), discount = 0.95)$value, c("1", "2"))
})

test_that("actions that are not allowed are never chosen", {
  m <- randomMDP(4, 3, 3)
  r <- m$r
  r[1, ] <- c(NA, -Inf, 1)
  r[3, 2] <- NA
  for (type in c("discounted", "average")) {
    sol <- infiniteHorizonMDP(m$P, r, discount = 0.9, type = type)
    expect_equal(sol$policy[["x1"]], "a3")
    expect_false(sol$policy[["x3"]] == "a2")
  }
  # with criterion = "min", Inf marks the actions not allowed
  sol <- infiniteHorizonMDP(m$P, -replace(r, is.na(r) | r == -Inf, -Inf), discount = 0.9,
                            criterion = "min")
  expect_equal(sol$policy[["x1"]], "a3")
})

test_that("inducedChain builds the chain of a policy", {
  m <- randomMDP(3, 2, 2)
  ch <- inducedChain(m$P, c("a2", "a1", "a2"), name = "rule")
  expect_s4_class(ch, "markovchain")
  expect_equal(ch@name, "rule")
  expect_equal(ch@transitionMatrix[1, ], m$P$a2[1, ])
  expect_equal(ch@transitionMatrix[2, ], m$P$a1[2, ])
  expect_equal(inducedChain(m$P, c(2, 1, 2))@transitionMatrix, ch@transitionMatrix)
  expect_equal(inducedChain(m$P, c(x3 = "a2", x1 = "a2", x2 = "a1"))@transitionMatrix,
               ch@transitionMatrix)
  un <- lapply(m$P, unname)
  expect_equal(inducedChain(un, c(2, 1, 2), states = c("p", "q", "r"))@states, c("p", "q", "r"))
  expect_error(inducedChain(m$P, c("a2", "a9", "a1")), "actions among")
  expect_error(inducedChain(m$P, c("a1", "a1")), "one action per state")
  m2 <- puterman()
  expect_error(inducedChain(m2$P, c("a1", "a2")), "not probability distributions in states: s2")
})

test_that("infiniteHorizonMDP rejects invalid input", {
  m <- puterman()
  expect_error(infiniteHorizonMDP(m$P, m$r), "discount")
  expect_error(infiniteHorizonMDP(m$P, m$r, discount = 1), "discount")
  expect_error(infiniteHorizonMDP(unname(m$P), m$r, discount = 0.9), "named by the distinct")
  expect_error(infiniteHorizonMDP(m$P, m$r[, 1, drop = FALSE], discount = 0.9), "2 x 2")
  expect_error(infiniteHorizonMDP(m$P, cbind(a1 = c(1, NA), a2 = c(1, NA)), discount = 0.9),
               "no allowed action: s2")
  bad <- m$P; bad$a1[1, ] <- c(0.5, 0.4)
  expect_error(infiniteHorizonMDP(bad, m$r, discount = 0.9), "not probability distributions")
  other <- m$P; dimnames(other$a2) <- list(c("s1", "s9"), c("s1", "s9"))
  expect_error(infiniteHorizonMDP(other, m$r, discount = 0.9), "not those of the other actions")
  expect_error(infiniteHorizonMDP(m$P, m$r, discount = 0.9, tol = 0), "tol")
  expect_warning(infiniteHorizonMDP(m$P, m$r, discount = 0.99, method = "value", maxIter = 3),
                 "not met")
  # a model that is not unichain: two absorbing states under the same policy
  st <- c("u", "v")
  stay <- diag(2); dimnames(stay) <- list(st, st)
  expect_error(infiniteHorizonMDP(list(stay = stay), cbind(stay = c(1, 2)), type = "average"),
               "unichain")
})
