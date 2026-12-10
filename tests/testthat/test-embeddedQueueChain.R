# embeddedQueueChain(): M/G/1/K at departures and GI/M/1/K at arrivals

test_that("M/M/1/K at departures has the time-average law given n < K", {
  lambda <- 0.7; mu <- 1.2; K <- 6
  ch <- embeddedQueueChain("M/G/1", rate = lambda,
                           distribution = function(t) dexp(t, mu), capacity = K)
  p <- (lambda / mu)^(0:K); p <- p / sum(p)
  expect_equal(as.numeric(steadyStates(ch)), p[1:K] / (1 - p[K + 1]), tolerance = 1e-8)
  # the arrivals during an exponential service are geometric
  a <- (mu / (lambda + mu)) * (lambda / (lambda + mu))^(0:(K - 2))
  expect_equal(unname(ch@transitionMatrix[1, 1:(K - 1)]), a, tolerance = 1e-9)
  expect_equal(ch@states, as.character(0:(K - 1)))
})

test_that("GI/M/1/K with exponential interarrival times sees the time-average law", {
  lambda <- 0.9; mu <- 1; K <- 5
  ch <- embeddedQueueChain("GI/M/1", rate = mu,
                           distribution = function(t) dexp(t, lambda), capacity = K)
  p <- (lambda / mu)^(0:K); p <- p / sum(p)
  expect_equal(as.numeric(steadyStates(ch)), p, tolerance = 1e-8)
  expect_equal(ch@states, as.character(0:K))
})

test_that("M/D/1/K and discrete service times give Poisson mixtures exactly", {
  lambda <- 0.8; d <- 1.5; K <- 4
  ch <- embeddedQueueChain("M/G/1", rate = lambda, distribution = d, capacity = K)
  a <- dpois(0:10, lambda * d)
  P <- rbind(c(a[1:3], 1 - sum(a[1:3])),
             c(a[1:3], 1 - sum(a[1:3])),
             c(0, a[1:2], 1 - sum(a[1:2])),
             c(0, 0, a[1], 1 - a[1]))
  expect_equal(unname(ch@transitionMatrix), P)
  # a one-point discrete distribution is the deterministic one
  expect_equal(embeddedQueueChain("M/G/1", rate = lambda, distribution = c("1.5" = 1),
                                  capacity = K)@transitionMatrix, ch@transitionMatrix)
  # a two-point mixture
  mix <- embeddedQueueChain("M/G/1", rate = lambda, distribution = c("1" = 0.25, "3" = 0.75),
                            capacity = K)
  a <- 0.25 * dpois(0:3, lambda) + 0.75 * dpois(0:3, 3 * lambda)
  expect_equal(unname(mix@transitionMatrix[1, 1:3]), a[1:3])
})

test_that("Erlang service: negative binomial arrival counts", {
  lambda <- 1.5; mu <- 4; K <- 8
  ch <- embeddedQueueChain("M/G/1", rate = lambda,
                           distribution = function(t) dgamma(t, shape = 2, rate = mu), capacity = K)
  a <- dnbinom(0:(K - 2), size = 2, prob = mu / (lambda + mu))
  expect_equal(unname(ch@transitionMatrix[1, 1:(K - 1)]), a, tolerance = 1e-9)
})

test_that("a large capacity gives the Pollaczek-Khinchine mean", {
  # M/D/1 with rho = 0.6: L = rho + rho^2 / (2 (1 - rho))
  lambda <- 0.6; K <- 80
  ch <- embeddedQueueChain("M/G/1", rate = lambda, distribution = 1, capacity = K)
  L <- sum(as.numeric(steadyStates(ch)) * (0:(K - 1)))
  expect_equal(L, 0.6 + 0.36 / 0.8, tolerance = 1e-8)
})

test_that("rows sum to 1; boundary capacities and names", {
  ch <- embeddedQueueChain("GI/M/1", rate = 0.6, distribution = c("1" = 0.5, "3" = 0.5),
                           capacity = 4, states = letters[1:5], name = "q")
  expect_equal(unname(rowSums(ch@transitionMatrix)), rep(1, 5))
  expect_equal(ch@states, letters[1:5])
  expect_equal(ch@name, "q")
  # the arrival that finds 0 leaves 1: the next finds 1 with P(no service completed)
  b0 <- 0.5 * dpois(0, 0.6) + 0.5 * dpois(0, 1.8)
  expect_equal(ch@transitionMatrix["a", "b"], b0)
  expect_equal(ch@transitionMatrix["a", "a"], 1 - b0)
  one <- embeddedQueueChain("M/G/1", rate = 1, distribution = 2, capacity = 1)
  expect_equal(unname(one@transitionMatrix), matrix(1))
  expect_equal(embeddedQueueChain("M/G/1", rate = 1, distribution = 2, capacity = 3)@name,
               "M/G/1/3 embedded chain")
})

test_that("embeddedQueueChain rejects invalid input", {
  expect_error(embeddedQueueChain("M/G/1", rate = -1, distribution = 1, capacity = 3), "rate")
  expect_error(embeddedQueueChain("M/G/1", rate = 1, distribution = 1, capacity = 0), "capacity")
  expect_error(embeddedQueueChain("M/G/1", rate = 1, distribution = 1, capacity = 2.5), "capacity")
  expect_error(embeddedQueueChain("M/G/1", rate = 1, capacity = 3), "distribution must be given")
  expect_error(embeddedQueueChain("M/G/1", rate = 1, distribution = 0, capacity = 3), "positive time")
  expect_error(embeddedQueueChain("M/G/1", rate = 1, distribution = c("1" = 0.5, "2" = 0.4),
                                  capacity = 3), "summing to 1")
  expect_error(embeddedQueueChain("M/G/1", rate = 1, distribution = c(0.5, 0.5), capacity = 3),
               "named")
  expect_error(embeddedQueueChain("M/G/1", rate = 1, distribution = function(t) dexp(t) / 2,
                                  capacity = 3), "density")
  expect_error(embeddedQueueChain("M/G/1", rate = 1, distribution = 1, capacity = 3,
                                  states = c("a", "b")), "states")
  expect_error(embeddedQueueChain("G/G/1", rate = 1, distribution = 1, capacity = 3),
               "should be one of")
})
