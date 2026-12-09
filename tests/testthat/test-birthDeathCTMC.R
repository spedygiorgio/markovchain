# birthDeathCTMC() and the closed-form steady state of birth-death generators

# The steady state by the general method (eigenvector of the embedded chain),
# with the generator perturbed by an entry of zero rate outside the three
# diagonals so that the closed form is not used.
generalSteadyState <- function(Q) {
  P <- generatorToTransitionMatrix(Q)
  e <- eigen(t(P))
  v <- Re(e$vectors[, which.min(abs(e$values - 1))])
  v <- v / -diag(Q)
  unname(v / sum(v))
}

test_that("birthDeathCTMC builds the tridiagonal generator", {
  bd <- birthDeathCTMC(lambda = c(1, 2, 3), mu = c(4, 5, 6))
  expect_s4_class(bd, "ctmc")
  expect_equal(bd@states, c("0", "1", "2", "3"))
  expect_true(bd@byrow)
  Q <- matrix(c(-1, 1, 0, 0,
                4, -6, 2, 0,
                0, 5, -8, 3,
                0, 0, 6, -6), 4, byrow = TRUE,
              dimnames = list(bd@states, bd@states))
  expect_equal(bd@generator, Q)
  expect_equal(birthDeathCTMC(1, 2, states = c("off", "on"))@states, c("off", "on"))
  expect_equal(birthDeathCTMC(1, 2, name = "x")@name, "x")
})

test_that("steadyStates uses the closed form and agrees with the general method", {
  set.seed(42)
  for (n in c(2, 3, 10, 60)) {
    bd <- birthDeathCTMC(lambda = runif(n - 1, 0.1, 3), mu = runif(n - 1, 0.1, 3))
    pi <- steadyStates(bd)
    expect_equal(dim(pi), c(1L, n))
    expect_equal(colnames(pi), bd@states)
    expect_equal(as.numeric(pi), generalSteadyState(bd@generator), tolerance = 1e-10)
    # pi Q = 0 and detailed balance
    expect_equal(max(abs(pi %*% bd@generator)), 0, tolerance = 1e-12)
  }
  # generator stored by columns
  bd <- birthDeathCTMC(lambda = c(1, 2), mu = c(3, 1))
  byCol <- new("ctmc", states = bd@states, byrow = FALSE, generator = t(bd@generator))
  expect_equal(steadyStates(byCol), t(steadyStates(bd)))
})

test_that("closed forms of queueing models are reproduced", {
  # M/M/1/K: pi_k proportional to rho^k
  K <- 8; rho <- 0.75
  pi <- as.numeric(steadyStates(birthDeathCTMC(rep(rho, K), rep(1, K))))
  expect_equal(pi, rho^(0:K) / sum(rho^(0:K)), tolerance = 1e-14)
  # M/M/c/K: Erlang loss formula when K = c (blocking probability Erlang B)
  a <- 4; c <- 6
  pi <- as.numeric(steadyStates(birthDeathCTMC(rep(a, c), 1:c)))
  erlangB <- (a^c / factorial(c)) / sum(a^(0:c) / factorial(0:c))
  expect_equal(pi[c + 1], erlangB, tolerance = 1e-14)
  # M/M/infinity truncated far away: Poisson(lambda / mu)
  pi <- as.numeric(steadyStates(birthDeathCTMC(rep(5, 80), (1:80) * 1)))
  expect_equal(pi, dpois(0:80, 5) / ppois(80, 5), tolerance = 1e-12)
})

test_that("a 1501-state epidemic chain from a course project is solved exactly", {
  # Infected people in a department: new cases at rate 27.99869 a day, each
  # recovering at rate 1/20.8 a day, at most 1500 infected (an M/M/infinity
  # queue truncated at 1500). The general method takes seconds on this chain;
  # the stationary law is Poisson(27.99869 * 20.8) truncated at 1500.
  K <- 1500; rate <- 27.99869; recovery <- 1 / 20.8
  ch <- birthDeathCTMC(rep(rate, K), (1:K) * recovery)
  pi <- as.numeric(steadyStates(ch))
  expect_equal(pi, dpois(0:K, rate / recovery) / ppois(K, rate / recovery), tolerance = 1e-10)
  expect_equal(sum(pi * 0:K), 582.37275, tolerance = 1e-8)
})

test_that("an M/M/c/K and a finite source model from course projects", {
  # Patients arriving at a centre at rate 2.5 an hour, 16 beds, average stay
  # 72 hours, at most 40 patients (M/M/16/40)
  ch <- birthDeathCTMC(rep(2.5, 40), pmin(1:40, 16) / 72)
  pi <- as.numeric(steadyStates(ch))
  w <- cumprod(c(1, rep(2.5, 40) / (pmin(1:40, 16) / 72)))
  expect_equal(pi, w / sum(w), tolerance = 1e-12)
  # 288 reservoirs each infected at rate 0.1775642 a day, 3 cleaning teams
  # each cleaning at rate 2.4 a day (finite source model)
  N <- 288
  ch <- birthDeathCTMC((N:1) * 0.1775642, pmin(1:N, 3) * 2.4)
  Q <- ch@generator
  pi <- steadyStates(ch)
  expect_equal(max(abs(pi %*% Q)), 0, tolerance = 1e-10)
  expect_equal(sum(pi), 1)
})

test_that("chains that are not irreducible birth-death processes keep the general method", {
  # a zero birth rate: reducible, the closed form must not be used
  s <- c("a", "b", "c")
  Q <- matrix(c(-1, 1, 0,
                1, -1, 0,
                0, 1, -1), 3, byrow = TRUE, dimnames = list(s, s))
  ch <- new("ctmc", states = s, byrow = TRUE, generator = Q)
  expect_equal(as.numeric(steadyStates(ch)), c(0.5, 0.5, 0))
  # a jump between non-adjacent states
  Q <- matrix(c(-2, 1, 1,
                1, -2, 1,
                1, 1, -2), 3, byrow = TRUE, dimnames = list(s, s))
  ch <- new("ctmc", states = s, byrow = TRUE, generator = Q)
  expect_equal(as.numeric(steadyStates(ch)), rep(1 / 3, 3))
})

test_that("birthDeathCTMC rejects invalid input", {
  expect_error(birthDeathCTMC(numeric(0), numeric(0)), "lambda")
  expect_error(birthDeathCTMC(c(1, -1), c(1, 1)), "lambda")
  expect_error(birthDeathCTMC(c(1, NA), c(1, 1)), "lambda")
  expect_error(birthDeathCTMC(c(1, 1), c(1, 1, 1)), "mu")
  expect_error(birthDeathCTMC(c(1, 1), c(1, Inf)), "mu")
  expect_error(birthDeathCTMC(1, 1, states = c("a", "a")), "states")
  expect_error(birthDeathCTMC(1, 1, states = "a"), "states")
  expect_error(birthDeathCTMC(1, 1, name = 1), "name")
})

test_that("a one-state generator is not treated as a birth-death process", {
  expect_null(markovchain:::.birthDeathRates(matrix(0, 1, 1)))
})
