# boundedRandomWalk(): X' = min(upper, max(lower, X + xi))

# Transition matrix by brute force from the definition, for an increment with
# finite support given as a named vector.
bruteForce <- function(probs, lower, upper) {
  k <- as.numeric(names(probs))
  s <- lower:upper
  P <- matrix(0, length(s), length(s))
  for (i in seq_along(s)) for (j in seq_along(k)) {
    y <- min(upper, max(lower, s[i] + k[j]))
    P[i, y - lower + 1] <- P[i, y - lower + 1] + probs[j]
  }
  P
}

test_that("finite increments agree with the definition", {
  set.seed(3)
  for (rep in 1:20) {
    k <- sort(sample(-7:7, sample(1:6, 1)))
    pr <- prop.table(runif(length(k))); names(pr) <- k
    lower <- sample(-3:3, 1); upper <- lower + sample(1:6, 1)
    ch <- boundedRandomWalk(pr, lower, upper)
    expect_equal(unname(ch@transitionMatrix), bruteForce(pr, lower, upper), tolerance = 1e-14)
    expect_equal(ch@states, as.character(lower:upper))
  }
})

test_that("a distribution function gives the exact chain of an unbounded increment", {
  # Poisson(2) arrivals minus a geometric number of departures, truncated
  # numerically far away for the brute force
  F <- function(k) vapply(k, function(kk) sum(dpois(0:60, 2) * pgeom(-(kk - 0:60) - 1, 0.6, lower.tail = FALSE)), 0)
  ch <- boundedRandomWalk(F, 0, 6)
  a <- 0:60; d <- 0:60
  pr <- outer(dpois(a, 2), dgeom(d, 0.6))
  inc <- outer(a, d, "-")
  probs <- tapply(as.vector(pr), as.vector(inc), sum)
  expect_equal(unname(ch@transitionMatrix), bruteForce(probs, 0, 6), tolerance = 1e-12)
  expect_equal(unname(rowSums(ch@transitionMatrix)), rep(1, 7))
})

test_that("a discrete time queue from a course reproduces its hand-built matrix", {
  # Buffer of 5, Poisson(3) arrivals per period, no departure with
  # probability 0.7 and one with probability 0.3 (an arrival can be served in
  # its period). Matrix built cell by cell as in the course solution.
  C <- 5; lambda <- 3; p <- 0.7
  M <- matrix(0, C + 1, C + 1)
  for (i in 0:C) for (j in 0:C) {
    if (i == 0 && j == 0) M[1, 1] <- dpois(0, lambda) + (1 - p) * dpois(1, lambda)
    if (i < C && j > 0 && j < C) M[i + 1, j + 1] <- dpois(j - i, lambda) * p + (1 - p) * dpois(j - i + 1, lambda)
    if (j == C) M[i + 1, j + 1] <- (1 - ppois(j - i - 1, lambda)) * p + (1 - ppois(j - i, lambda)) * (1 - p)
    if (j == i - 1 && i > 0) M[i + 1, j + 1] <- (1 - p) * dpois(0, lambda)
  }
  ch <- boundedRandomWalk(function(k) p * ppois(k, lambda) + (1 - p) * ppois(k + 1, lambda),
                          lower = 0, upper = C)
  expect_equal(unname(ch@transitionMatrix), M, tolerance = 1e-14)
  # the same with the increment given as a vector, the upper tail lumped
  k <- -1:30
  pr <- p * dpois(k, lambda) + (1 - p) * dpois(k + 1, lambda)
  pr[length(pr)] <- pr[length(pr)] + 1 - sum(pr)
  names(pr) <- k
  expect_equal(unname(boundedRandomWalk(pr, 0, C)@transitionMatrix), M, tolerance = 1e-14)
})

test_that("the simple symmetric walk has a uniform stationary distribution", {
  ch <- boundedRandomWalk(c("-1" = 0.5, "1" = 0.5), 0, 9)
  expect_equal(as.numeric(steadyStates(ch)), rep(0.1, 10), tolerance = 1e-12)
  # two states and custom names
  ch <- boundedRandomWalk(c("-1" = 0.25, "1" = 0.75), 1, 2, states = c("low", "high"), name = "x")
  expect_equal(ch@transitionMatrix,
               matrix(c(0.25, 0.75, 0.25, 0.75), 2, byrow = TRUE,
                      dimnames = list(c("low", "high"), c("low", "high"))))
  expect_equal(ch@name, "x")
})

test_that("boundedRandomWalk rejects invalid input", {
  inc <- c("-1" = 0.5, "1" = 0.5)
  expect_error(boundedRandomWalk(inc, 0), "upper")
  expect_error(boundedRandomWalk(inc, 3, 3), "lower < upper")
  expect_error(boundedRandomWalk(inc, 0, 2.5), "integers")
  expect_error(boundedRandomWalk(c("-1" = 0.5, "1" = 0.4), 0, 3), "summing to 1")
  expect_error(boundedRandomWalk(c(a = 0.5, b = 0.5), 0, 3), "integer")
  expect_error(boundedRandomWalk(c(0.5, 0.5), 0, 3), "named")
  expect_error(boundedRandomWalk(function(k) 2 * pnorm(k), 0, 3), "distribution function")
  expect_error(boundedRandomWalk(function(k) 1 - pnorm(k), 0, 3), "distribution function")
  expect_error(boundedRandomWalk(inc, 0, 3, states = c("a", "b")), "states")
})

test_that("boundedRandomWalk checks the name", {
  expect_error(boundedRandomWalk(c("-1" = 0.5, "1" = 0.5), 0, 3, name = 1), "name")
})
