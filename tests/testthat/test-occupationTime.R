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

test_that("discount = 0 is the undiscounted occupation time", {
  mc <- genAbsorbing()
  expect_identical(occupationTime(mc, 1.7, discount = 0), occupationTime(mc, 1.7))
})

test_that("discounted occupation times agree with numerical integration", {
  mc <- genAbsorbing()
  Q <- mc@generator
  alpha <- 0.3; t <- 2.5
  M <- occupationTime(mc, t, discount = alpha)
  num <- matrix(0, 4, 4)
  for (i in 1:4) for (j in 1:4) {
    num[i, j] <- integrate(Vectorize(function(s) exp(-alpha * s) * expm::expm(s * Q)[i, j]),
                           0, t, rel.tol = 1e-10)$value
  }
  expect_equal(unname(M), num, tolerance = 1e-8)
  expect_equal(unname(rowSums(M)), rep((1 - exp(-alpha * t)) / alpha, 4))
})

test_that("over an infinite horizon the discounted occupation is the resolvent", {
  mc <- genAbsorbing()
  Q <- mc@generator
  alpha <- 0.5
  Minf <- occupationTime(mc, Inf, discount = alpha)
  expect_equal(unname(Minf), unname(solve(alpha * diag(4) - Q)))
  expect_equal(unname(rowSums(Minf)), rep(1 / alpha, 4))
  # the finite horizon tends to it
  expect_equal(occupationTime(mc, 80, discount = alpha), Minf, tolerance = 1e-12)
  # two states: (alpha I - Q)^{-1} in closed form
  a <- 2; b <- 3
  two <- new("ctmc", states = c("0", "1"), byrow = TRUE,
             generator = matrix(c(-a, a, b, -b), 2, byrow = TRUE))
  expect_equal(unname(occupationTime(two, Inf, discount = alpha)),
               matrix(c(alpha + b, a, b, alpha + a), 2, byrow = TRUE) / (alpha * (alpha + a + b)))
  # expected total discounted reward, and the generator stored by columns
  r <- c(5, 1, 0, -2)
  expect_equal(as.numeric(Minf %*% r), as.numeric(solve(alpha * diag(4) - Q, r)))
  byCol <- new("ctmc", states = mc@states, byrow = FALSE, generator = t(Q))
  expect_equal(occupationTime(byCol, Inf, discount = alpha), Minf)
  expect_equal(occupationTime(mc, Inf, x0 = "b", discount = alpha), Minf["b", ])
  expect_equal(occupationTime(mc, Inf, initDist = c(0.5, 0.5, 0, 0), discount = alpha),
               colMeans(Minf[1:2, ]))
})

test_that("occupationTime rejects invalid discounts", {
  mc <- genAbsorbing()
  expect_error(occupationTime(mc, Inf), "finite unless")
  expect_error(occupationTime(mc, 1, discount = -1), "discount")
  expect_error(occupationTime(mc, 1, discount = c(1, 2)), "discount")
  expect_error(occupationTime(mc, 1, discount = NA_real_), "discount")
  expect_error(occupationTime(mc, 1, discount = Inf), "discount")
})
