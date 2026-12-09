# thinningChain(): X' = min(upper, Bin(X, survival) + A)

# Transition matrix by enumeration of the stays and the arrivals, for arrivals
# with finite support given as a named vector.
bruteForceThinning <- function(survival, probs, upper) {
  a <- as.numeric(names(probs))
  P <- matrix(0, upper + 1, upper + 1)
  for (i in 0:upper) for (b in 0:i) for (k in seq_along(a)) {
    j <- min(upper, b + a[k])
    P[i + 1, j + 1] <- P[i + 1, j + 1] + dbinom(b, i, survival) * probs[k]
  }
  P
}

test_that("finite arrivals agree with the definition", {
  set.seed(11)
  for (rep in 1:15) {
    a <- sort(sample(0:6, sample(1:4, 1)))
    pr <- prop.table(runif(length(a))); names(pr) <- a
    s <- runif(1); u <- sample(1:6, 1)
    ch <- thinningChain(s, pr, u)
    expect_equal(unname(ch@transitionMatrix), bruteForceThinning(s, pr, u), tolerance = 1e-14)
    expect_equal(ch@states, as.character(0:u))
  }
})

test_that("the BRT preferential seats exercise matches its matrix written by hand", {
  # Two preferential seats; each occupant gets off at a station with
  # probability p; preferential passengers arrive at rate lambda a minute and
  # a bus passes every 3 minutes; those who find the seats taken leave
  # (Modelos Probabilisticos, Universidad de los Andes).
  p <- 0.35; lambda <- 0.25; m <- 3 * lambda
  a0 <- dpois(0, m); a1 <- dpois(1, m); a2 <- 1 - a0 - a1
  M <- rbind(
    c(a0,                         a1,                                         a2),
    c(p * a0,                     p * a1 + (1 - p) * a0,                      p * a2 + (1 - p) * (1 - a0)),
    c(p^2 * a0,                   p^2 * a1 + 2 * p * (1 - p) * a0,            p^2 * a2 + 2 * p * (1 - p) * (1 - a0) + (1 - p)^2))
  ch <- thinningChain(1 - p, function(k) ppois(k, m), upper = 2)
  expect_equal(unname(ch@transitionMatrix), M, tolerance = 1e-14)
  pi <- as.numeric(steadyStates(ch))
  expect_equal(as.numeric(pi %*% M), pi, tolerance = 1e-12)
})

test_that("Poisson arrivals without capacity give the Poisson(mu / (1 - alpha)) law", {
  mu <- 2; alpha <- 0.6
  ch <- thinningChain(alpha, function(k) ppois(k, mu), upper = 40)
  expect_equal(as.numeric(steadyStates(ch)), dpois(0:40, mu / (1 - alpha)), tolerance = 1e-9)
})

test_that("vector and distribution function agree; boundary cases", {
  pr <- c("0" = 0.2, "1" = 0.5, "3" = 0.3)
  F <- function(k) vapply(k, function(kk) sum(pr[as.numeric(names(pr)) <= kk]), 0)
  expect_equal(thinningChain(0.7, pr, 4)@transitionMatrix,
               thinningChain(0.7, F, 4)@transitionMatrix, tolerance = 1e-14)
  # nobody stays: every row is the law of min(upper, A)
  ch <- thinningChain(0, pr, 2)
  expect_equal(unname(ch@transitionMatrix), matrix(c(0.2, 0.5, 0.3), 3, 3, byrow = TRUE))
  # everybody stays and nobody arrives: the identity
  ch <- thinningChain(1, c("0" = 1), 3, states = c("a", "b", "c", "d"), name = "frozen")
  expect_equal(unname(ch@transitionMatrix), diag(4))
  expect_equal(ch@states, c("a", "b", "c", "d"))
  expect_equal(ch@name, "frozen")
  # a tail lumped by hand may leave a tiny negative rounding error
  k <- 0:25; q <- dpois(k, 3); q[26] <- q[26] + 1 - sum(q); names(q) <- k
  expect_equal(thinningChain(0.5, q, 3)@transitionMatrix,
               thinningChain(0.5, function(k) ppois(k, 3), 3)@transitionMatrix, tolerance = 1e-12)
})

test_that("thinningChain rejects invalid input", {
  ok <- c("0" = 0.5, "1" = 0.5)
  expect_error(thinningChain(1.2, ok, 2), "survival")
  expect_error(thinningChain(NA, ok, 2), "survival")
  expect_error(thinningChain(0.5, ok), "upper")
  expect_error(thinningChain(0.5, ok, 0), "upper")
  expect_error(thinningChain(0.5, ok, 1.5), "upper")
  expect_error(thinningChain(0.5, c("-1" = 0.5, "1" = 0.5), 2), "non-negative")
  expect_error(thinningChain(0.5, c("0" = 0.5, "1" = 0.4), 2), "summing to 1")
  expect_error(thinningChain(0.5, c(0.5, 0.5), 2), "named")
  expect_error(thinningChain(0.5, function(k) pnorm(k), 2), "distribution function")
  expect_error(thinningChain(0.5, ok, 2, states = c("a", "b")), "states")
})

test_that("thinningChain checks the name", {
  expect_error(thinningChain(0.5, c("0" = 0.5, "1" = 0.5), 2, name = 1), "name")
})
