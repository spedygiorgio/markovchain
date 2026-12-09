# occupationTime(): M(t) = int_0^t exp(s Q) ds

genAbsorbing <- function() {
  states <- c("a", "b", "c", "d")
  gen <- matrix(c(-1, 1/2, 1/2, 0,
                  1/4, -1/2, 0, 1/4,
                  1/6, 0, -1/3, 1/6,
                  0, 0, 0, 0), nrow = 4, byrow = TRUE,
                dimnames = list(states, states))
  new("ctmc", states = states, byrow = TRUE, generator = gen, name = "absorbing")
}

test_that("occupationTime matches the closed form for two states", {
  a <- 3; b <- 1; t <- 0.7
  states <- c("x", "y")
  gen <- matrix(c(-a, a, b, -b), nrow = 2, byrow = TRUE,
                dimnames = list(states, states))
  mc <- new("ctmc", states = states, byrow = TRUE, generator = gen, name = "2")
  s <- a + b
  decay <- (1 - exp(-s * t)) / s^2
  expected <- matrix(c(b * t / s + a * decay, a * t / s - a * decay,
                       b * t / s - b * decay, a * t / s + b * decay),
                     nrow = 2, byrow = TRUE, dimnames = list(states, states))
  expect_equal(occupationTime(mc, t), expected, tolerance = 1e-12)
})

test_that("rows sum to t and agree with numerical integration of P(s)", {
  mc <- genAbsorbing()
  for (t in c(0.1, 1, 7.5)) {
    M <- occupationTime(mc, t)
    expect_equal(unname(rowSums(M)), rep(t, 4), tolerance = 1e-12)
    expect_true(all(M >= -1e-14))
    for (i in 1:4) for (j in 1:4) {
      f <- function(s) vapply(s, function(u) probabilityatT(mc, u, useRCpp = FALSE)[i, j], 0)
      expect_equal(M[i, j], integrate(f, 0, t, rel.tol = 1e-10)$value,
                   tolerance = 1e-8)
    }
  }
})

test_that("the derivative of M(t) is P(t)", {
  mc <- genAbsorbing()
  t <- 1.3; h <- 1e-5
  dM <- (occupationTime(mc, t + h) - occupationTime(mc, t - h)) / (2 * h)
  expect_equal(dM, probabilityatT(mc, t, useRCpp = FALSE), tolerance = 1e-7)
})

test_that("M(0) is zero and M(t) / t tends to the stationary distribution", {
  states <- c("s1", "s2", "s3")
  gen <- matrix(c(-3, 2, 1, 1, -2, 1, 2, 2, -4), nrow = 3, byrow = TRUE,
                dimnames = list(states, states))
  mc <- new("ctmc", states = states, byrow = TRUE, generator = gen, name = "3")
  expect_equal(occupationTime(mc, 0),
               matrix(0, 3, 3, dimnames = list(states, states)))
  pi <- as.numeric(steadyStates(mc))
  M <- occupationTime(mc, 1e4)
  for (i in 1:3) expect_equal(as.numeric(M[i, ]) / 1e4, pi, tolerance = 1e-4)
})

test_that("x0, initDist and generators stored by columns", {
  mc <- genAbsorbing()
  M <- occupationTime(mc, 2)
  expect_equal(occupationTime(mc, 2, x0 = 2), M[2, ])
  expect_equal(occupationTime(mc, 2, x0 = "b"), M[2, ])
  alpha <- c(0.5, 0.25, 0.25, 0)
  expect_equal(occupationTime(mc, 2, initDist = alpha),
               setNames(as.numeric(alpha %*% M), states(mc)))
  mcCol <- new("ctmc", states = states(mc), byrow = FALSE,
               generator = t(mc@generator), name = "by column")
  expect_equal(occupationTime(mcCol, 2), M)
})

test_that("occupationTime rejects invalid input", {
  mc <- genAbsorbing()
  expect_error(occupationTime(matrix(0, 2, 2), 1), "not a ctmc")
  expect_error(occupationTime(mc, -1), "non-negative")
  expect_error(occupationTime(mc, c(1, 2)), "non-negative")
  expect_error(occupationTime(mc, NA_real_), "non-negative")
  expect_error(occupationTime(mc, 1, x0 = 5), "not correct")
  expect_error(occupationTime(mc, 1, x0 = "z"), "not correct")
  expect_error(occupationTime(mc, 1, x0 = 1.5), "not correct")
  expect_error(occupationTime(mc, 1, initDist = c(1, 1, 0, 0)), "probability vector")
  expect_error(occupationTime(mc, 1, x0 = 1, initDist = c(1, 0, 0, 0)), "at most one")
})

test_that("occupationTime rejects an x0 that is not a single state", {
  gen <- matrix(c(-1, 1, 2, -2), 2, byrow = TRUE, dimnames = list(c("a", "b"), c("a", "b")))
  mc <- new("ctmc", states = c("a", "b"), byrow = TRUE, generator = gen)
  expect_error(occupationTime(mc, 1, x0 = c(1, 2)), "single state")
  expect_error(occupationTime(mc, 1, x0 = NA), "single state")
})
