# M/M/1/3 queue: arrival rate 1, service rate 2 (a birth-death chain)
mm13 <- function(byrow = TRUE) {
  Q <- matrix(c(-1, 1, 0, 0,
                 2, -3, 1, 0,
                 0, 2, -3, 1,
                 0, 0, 2, -2), 4, byrow = TRUE, dimnames = list(0:3, 0:3))
  if (byrow) new("ctmc", generator = Q, states = as.character(0:3), byrow = TRUE)
  else new("ctmc", generator = t(Q), states = as.character(0:3), byrow = FALSE)
}

test_that("two states: closed forms", {
  lambda <- 0.7
  mu <- 1.9
  Q <- matrix(c(-lambda, lambda, mu, -mu), 2, byrow = TRUE, dimnames = list(c("a", "b"), c("a", "b")))
  ch <- new("ctmc", generator = Q, states = c("a", "b"), byrow = TRUE)
  m <- meanFirstPassageTime(ch)
  expect_equal(m["a", "b"], 1 / lambda)
  expect_equal(m["b", "a"], 1 / mu)
  expect_equal(unname(diag(m)), c(0, 0))
  expect_equal(meanFirstPassageTime(ch, "b"), c(a = 1 / lambda))
  pi <- c(mu, lambda) / (lambda + mu)
  # time away from a and back: 1 / lambda + 1 / mu = 1 / (pi_a * lambda)
  expect_equal(meanRecurrenceTime(ch), c(a = 1 / lambda + 1 / mu, b = 1 / lambda + 1 / mu))
  expect_equal(kemenyConstant(ch), 1 / (lambda + mu))       # sum_j pi_j m_ij, i != j
  expect_equal(spectralGap(ch), lambda + mu)
  expect_equal(relaxationTime(ch), 1 / (lambda + mu))
})

test_that("times of an irreducible chain agree with the definitions", {
  ch <- mm13()
  Q <- ch@generator
  pi <- steadyStates(ch)[1, ]
  m <- meanFirstPassageTime(ch)
  # one linear system per target: -Q_{-j,-j} m = 1
  for (j in 1:4) {
    direct <- solve(-Q[-j, -j], rep(1, 3))
    expect_equal(unname(m[-j, j]), unname(direct))
    expect_equal(unname(meanFirstPassageTime(ch, as.character(j - 1))), unname(direct))
  }
  # a set of destinations
  set <- c("0", "3")
  expect_equal(unname(meanFirstPassageTime(ch, set)), unname(solve(-Q[2:3, 2:3], c(1, 1))))
  expect_equal(names(meanFirstPassageTime(ch, set)), c("1", "2"))
  # Kemeny's constant: sum_j pi_j m_ij does not depend on i, and is the sum of 1 / (-lambda_k)
  K <- kemenyConstant(ch)
  expect_equal(unname(drop(m %*% pi)), rep(K, 4))
  lam <- eigen(Q, only.values = TRUE)$values
  lam <- lam[Mod(lam) > 1e-9]
  expect_equal(K, sum(1 / -Re(lam)))
  # recurrence times: 1 / (pi_i q_i)
  expect_equal(meanRecurrenceTime(ch), setNames(1 / (pi * -diag(Q)), 0:3))
  # spectral gap and relaxation time
  ev <- sort(Re(eigen(Q, only.values = TRUE)$values), decreasing = TRUE)
  expect_equal(spectralGap(ch), -ev[2])
  expect_equal(relaxationTime(ch), -1 / ev[2])
  # a column-oriented generator gives the same results
  chc <- mm13(byrow = FALSE)
  expect_equal(meanFirstPassageTime(chc), m)
  expect_equal(kemenyConstant(chc), K)
  expect_equal(spectralGap(chc), spectralGap(ch))
  expect_equal(meanRecurrenceTime(chc), meanRecurrenceTime(ch))
})

test_that("times agree with the uniformized discrete time chain", {
  # P = I + Q / q is a (lazy) chain whose steps are the points of a Poisson
  # process of rate q: the expected time to hit j is the expected number of
  # steps divided by q (Wald), and the Kemeny constants differ by q.
  set.seed(3)
  k <- 5
  Q <- matrix(stats::runif(k * k), k)
  diag(Q) <- 0
  diag(Q) <- -rowSums(Q)
  nm <- letters[1:k]
  dimnames(Q) <- list(nm, nm)
  ch <- new("ctmc", generator = Q, states = nm, byrow = TRUE)
  q <- max(-diag(Q)) * 1.3
  P <- diag(k) + Q / q
  mc <- new("markovchain", transitionMatrix = P, states = nm)
  expect_equal(meanFirstPassageTime(ch), meanFirstPassageTime(mc) / q, tolerance = 1e-8)
  expect_equal(kemenyConstant(ch), kemenyConstant(mc) / q, tolerance = 1e-8)
})

test_that("structure is that of the jump chain", {
  # {a, b} closed class, c transient (leads to the class), d absorbing, e transient to d
  nm <- letters[1:5]
  Q <- matrix(0, 5, 5, dimnames = list(nm, nm))
  Q["a", "b"] <- 1; Q["b", "a"] <- 2
  Q["c", c("a", "b")] <- c(1, 1)
  Q["e", c("d", "c")] <- c(3, 1)
  diag(Q) <- -rowSums(Q)
  ch <- new("ctmc", generator = Q, states = nm, byrow = TRUE)
  jump <- new("markovchain", states = nm,
              transitionMatrix = generatorToTransitionMatrix(Q))
  expect_equal(communicatingClasses(ch), communicatingClasses(jump))
  expect_equal(recurrentClasses(ch), recurrentClasses(jump))
  expect_equal(transientClasses(ch), transientClasses(jump))
  expect_equal(transientStates(ch), c("c", "e"))
  expect_equal(absorbingStates(ch), "d")
  expect_false(is.irreducible(ch))
  expect_true(is.accessible(ch, "e", "a"))
  expect_false(is.accessible(ch, "a", "c"))
  expect_equal(hittingProbabilities(ch), hittingProbabilities(jump))
  expect_equal(hittingProbabilities(ch, targets = "d"), hittingProbabilities(jump, targets = "d"))
  # the hitting probabilities are not those of the generator's off-diagonal rates as probabilities
  expect_equal(unname(hittingProbabilities(ch, targets = "d")["e", ]), 0.75)
  # recurrence times: the closed class {a, b} (stationary (2, 1) / 3) and the absorbing state
  expect_equal(meanRecurrenceTime(ch), c(a = 1 / (2 / 3 * 1), b = 1 / (1 / 3 * 2), d = Inf))
  # times need irreducibility
  expect_error(meanFirstPassageTime(ch), "irreducible")
  # nor a number for a destination that may never be reached
  expect_error(meanFirstPassageTime(ch, destination = "d"), "irreducible")
  expect_error(kemenyConstant(ch), "irreducible")
  expect_error(spectralGap(ch), "irreducible")
  expect_error(meanFirstPassageTime(mm13(), "zz"), "do not match")
})

test_that("times do not depend on the time unit", {
  nm <- letters[1:4]
  Q <- matrix(c(-6,  3,   2,  1,
                 1, -4,   0,  3,
                 2,  2, -4.5, 0.5,
                 0,  1,   1, -2), 4, byrow = TRUE, dimnames = list(nm, nm))
  chain <- function(k, byrow = TRUE) {
    G <- Q * k
    diag(G) <- 0
    diag(G) <- -rowSums(G)
    new("ctmc", generator = if (byrow) G else t(G), states = nm, byrow = byrow)
  }
  ch <- chain(1)
  lam <- eigen(Q, only.values = TRUE)$values
  K <- sum(Re(-1 / lam[Mod(lam) > 1e-9]))
  expect_equal(kemenyConstant(ch), K)
  # K used to be computed as trace(H) - 1 with a trace of 1 + K: wrong by a
  # factor of 70 for rates of order 1e9
  for (k in 10^c(-13, -9, -4, 6, 9, 12)) {
    for (byrow in c(TRUE, FALSE)) {
      fast <- chain(k, byrow)
      expect_true(is.irreducible(fast))
      expect_equal(kemenyConstant(fast) * k, K, tolerance = 1e-10)
      expect_equal(meanFirstPassageTime(fast) * k, meanFirstPassageTime(ch), tolerance = 1e-10)
      expect_equal(meanRecurrenceTime(fast) * k, meanRecurrenceTime(ch), tolerance = 1e-10)
      expect_equal(as.numeric(steadyStates(fast)), as.numeric(steadyStates(ch)), tolerance = 1e-10)
    }
    for (statistic in c("kemenyConstant", "meanFirstPassageTime", "steadyStates")) {
      unit <- if (statistic == "steadyStates") 1 else k
      a <- expect_no_warning(markovSensitivity(chain(k), statistic))
      b <- markovSensitivity(ch, statistic)
      expect_equal(a$value * unit, b$value, tolerance = 1e-10)
      expect_equal(a$jacobian * unit * k, b$jacobian, tolerance = 1e-10)
    }
  }
  # generators whose rows do not sum to zero are still rejected
  bad <- Q
  bad[1, 1] <- -6.001
  expect_error(new("ctmc", generator = bad, states = nm), "Row sums")
  expect_error(new("ctmc", generator = bad * 1e9, states = nm), "Row sums")
  # and an exit rate that is only rounding noise still means an absorbing state
  noisy <- Q
  noisy["d", ] <- c(0, 1e-17, 0, -1e-17)
  expect_equal(unname(generatorToTransitionMatrix(noisy)["d", ]), c(0, 0, 0, 1))
  expect_equal(unname(generatorToTransitionMatrix(0 * Q)), diag(4))
})

test_that("a generator with small rounded rates is accepted with a warning", {
  s <- c("a", "b", "c", "d")
  # rates of 1 / 6000 as printed with six decimals: every row sums to 1e-06
  Q <- matrix(0.000167, 4, 4, dimnames = list(s, s))
  diag(Q) <- -0.0005
  expect_warning(ch <- new("ctmc", states = s, generator = Q), "rows of the generator sum to zero only up to 1e-06")
  expect_identical(ch@generator, Q)
  expect_warning(new("ctmc", states = s, generator = t(Q), byrow = FALSE), "columns of the generator")
  # the remedy given by the warning
  diag(Q) <- 0
  diag(Q) <- -rowSums(Q)
  expect_silent(ch <- new("ctmc", states = s, generator = Q))
  expect_equal(as.numeric(steadyStates(ch)), rep(0.25, 4))
  # rows that do not sum to zero at all: accepted before, now with the warning
  expect_warning(new("ctmc", states = s, generator = Q * 1e-4 + diag(1e-8, 4) * -1), "0.1%")
  # above 5e-6 it is an error, as always; ordinary rounded rates give no warning
  expect_error(new("ctmc", states = s, generator = Q - diag(1e-5, 4)), "Row sums")
  expect_silent(new("ctmc", states = s[1:3], generator =
    matrix(c(-1, 0.333333, 0.666666, 0.5, -0.5, 0, 0, 1, -1), 3, byrow = TRUE)))
})

test_that("random generators with large or small rates are valid", {
  set.seed(11)
  for (k in 10^c(-12, -7, 7, 11, 13)) {
    for (r in 1:20) {
      n <- sample(3:12, 1)
      Q <- matrix(stats::rexp(n * n) * k, n, dimnames = list(1:n, 1:n))
      diag(Q) <- 0
      diag(Q) <- -rowSums(Q)    # sums to zero only up to rounding
      ch <- new("ctmc", generator = Q, states = as.character(1:n))
      pi <- as.numeric(steadyStates(ch))
      m <- meanFirstPassageTime(ch)
      expect_equal(as.numeric(m %*% pi), rep(kemenyConstant(ch), n), tolerance = 1e-9)
    }
  }
})

test_that("the sensitivities of a chain with a single state are defined", {
  one <- new("ctmc", states = "a", generator = matrix(0, 1, 1, dimnames = list("a", "a")))
  expect_equal(markovSensitivity(one, "steadyStates")$value, c(a = 1))
  expect_equal(dim(markovSensitivity(one, "steadyStates")$jacobian), c(1L, 0L))
})
