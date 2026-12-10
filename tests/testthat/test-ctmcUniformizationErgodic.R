# probabilityatT(method = "uniformization"), is.CTMCergodic() and is.CTMCirreducible() with
# byrow = FALSE

twoStateCTMC <- function(a, b, byrow = TRUE) {
  states <- c("x", "y")
  gen <- matrix(c(-a, a, b, -b), nrow = 2, byrow = TRUE,
                dimnames = list(states, states))
  if (!byrow) gen <- t(gen)
  new("ctmc", states = states, byrow = byrow, generator = gen, name = "2")
}

randomCTMC <- function(n, seed) {
  set.seed(seed)
  states <- letters[seq_len(n)]
  gen <- matrix(rexp(n * n), n, dimnames = list(states, states))
  diag(gen) <- 0
  diag(gen) <- -rowSums(gen)
  new("ctmc", states = states, byrow = TRUE, generator = gen, name = "random")
}

test_that("uniformization matches the closed form for two states", {
  a <- 2; b <- 3
  mc <- twoStateCTMC(a, b)
  for (t in c(0, 0.1, 1, 5)) {
    P <- probabilityatT(mc, t, method = "uniformization")
    s <- a + b
    expected <- matrix(c(b / s + a / s * exp(-s * t), a / s - a / s * exp(-s * t),
                         b / s - b / s * exp(-s * t), a / s + b / s * exp(-s * t)),
                       nrow = 2, byrow = TRUE, dimnames = list(c("x", "y"), c("x", "y")))
    expect_equal(P, expected, tolerance = 1e-9)
  }
})

test_that("uniformization agrees with the matrix exponential", {
  mc <- randomCTMC(6, 1)
  for (t in c(0.05, 1, 4)) {
    expect_equal(probabilityatT(mc, t, method = "uniformization"),
                 probabilityatT(mc, t, useRCpp = FALSE), tolerance = 1e-8)
    expect_equal(probabilityatT(mc, t, x0 = 3, method = "uniformization"),
                 probabilityatT(mc, t, x0 = 3), tolerance = 1e-8)
  }
})

test_that("uniformization handles byrow = FALSE, absorbing states and t = 0", {
  expect_equal(probabilityatT(twoStateCTMC(2, 3, byrow = FALSE), 0.7,
                              method = "uniformization"),
               probabilityatT(twoStateCTMC(2, 3), 0.7, method = "uniformization"))
  states <- c("a", "b", "c", "d")
  gen <- matrix(c(-1, 1/2, 1/2, 0,
                  1/4, -1/2, 0, 1/4,
                  1/6, 0, -1/3, 1/6,
                  0, 0, 0, 0), nrow = 4, byrow = TRUE,
                dimnames = list(states, states))
  mc <- new("ctmc", states = states, byrow = TRUE, generator = gen)
  P <- probabilityatT(mc, 3, method = "uniformization")
  expect_equal(unname(rowSums(P)), rep(1, 4), tolerance = 1e-9)
  expect_true(all(P >= 0))
  expect_equal(P, probabilityatT(mc, 3), tolerance = 1e-8)
  expect_equal(unname(probabilityatT(mc, 0, method = "uniformization")), diag(4))
})

test_that("uniformization converges to the stationary distribution", {
  mc <- randomCTMC(5, 7)
  expect_equal(probabilityatT(mc, 100, x0 = 1, method = "uniformization"),
               unname(steadyStates(mc)[1, ]), tolerance = 1e-8)
})

test_that("uniformization checks its arguments", {
  mc <- twoStateCTMC(1, 1)
  expect_error(probabilityatT(mc, 1, method = "uniformization", epsilon = 0))
  expect_error(probabilityatT(mc, 1, method = "pade"))
})

test_that("is.CTMCergodic", {
  expect_true(is.CTMCergodic(twoStateCTMC(2, 3)))
  expect_true(is.CTMCergodic(randomCTMC(4, 3)))
  # a birth-death chain: its embedded jump chain has period 2, the CTMC is ergodic
  bd <- birthDeathCTMC(lambda = c(1, 1, 1), mu = c(2, 2, 2))
  expect_true(is.CTMCergodic(bd))
  expect_false(is.CTMCergodic(twoStateCTMC(1, 0)))
  expect_error(is.CTMCergodic(matrix(0, 2, 2)))
})

test_that("is.CTMCirreducible respects byrow = FALSE", {
  expect_true(is.CTMCirreducible(twoStateCTMC(2, 1, byrow = FALSE)))
  expect_false(is.CTMCirreducible(twoStateCTMC(1, 0, byrow = FALSE)))
  expect_identical(is.CTMCergodic(twoStateCTMC(2, 1, byrow = FALSE)),
                   is.CTMCergodic(twoStateCTMC(2, 1)))
})
