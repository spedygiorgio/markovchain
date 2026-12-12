rewardChain <- function(M, ct = TRUE, byrow = TRUE) {
  s <- letters[seq_len(nrow(M))]
  dimnames(M) <- list(s, s)
  if (!byrow) M <- t(M)
  if (ct) new("ctmc", states = s, generator = M, byrow = byrow)
  else new("markovchain", states = s, transitionMatrix = M, byrow = byrow)
}

test_that("signed exponential rewards and Erlang times have known moments", {
  x <- rewardChain(rbind(c(-2, 2), c(0, 0)))
  k <- c(4, 0, 1, 2, 2)
  m <- absorptionRewardMoments(x, c(b = 99, a = -3), k, c("b", "a"))
  expect_equal(as.numeric(m[2, , ]), factorial(k) * (-1.5)^k)
  expect_equal(as.numeric(m[1, , ]), as.numeric(k == 0))
  for (d in c(0, .1, 1)) {
    y <- discountedRewardMoments(x, c(1, 0), d, 1:4)
    expect_equal(as.numeric(y), cumprod((1:4) / (2 + d * (1:4))))
  }
  z <- rewardChain(rbind(c(-2, 2, 0), c(0, -2, 2), c(0, 0, 0)), byrow = FALSE)
  y <- absorptionRewardMoments(z, rep(1, 3), 1:4)
  expect_equal(as.numeric(y[1, , ]), factorial(2:5) / 2^(1:4))
  expect_equal(as.numeric(y[1, , ]), unname(phaseTypeMoments(phaseType(z, "a"), 1:4)))
  expect_equal(y[, 1, 1], expectedAbsorptionReward(z, rep(1, 3)))
  expect_equal(as.numeric(discountedRewardMoments(z, c(1, 2, 0), .3, 1)),
               as.numeric(occupationTime(z, Inf, discount = .3)[1:2, ] %*% c(1, 2, 0)))
})

test_that("competing exits, shared holding times and mixtures give joint variation", {
  # A lasts Exp(3), then independently B lasts Exp(2) with probability 2/3.
  x <- rewardChain(rbind(c(-3, 2, 1, 0), c(0, -2, 0, 2), rep(0, 4), rep(0, 4)))
  R <- cbind(time = c(1, 1, 0, 0), net = c(2, -1, 0, 0))
  W <- rbind(a = c(1, 0, 0, 0), mix = c(.5, 0, 0, .5))
  V <- absorptionRewardCovariance(x, R, W)
  A <- R[1:2, ]
  exact <- t(A) %*% diag(c(1/9, 2/9)) %*% A
  expect_equal(V[, , 1], exact)
  expect_equal(V[, , 2], exact / 2 + tcrossprod(colSums(A) / 3) / 4)
  v <- absorptionRewardVariance(x, R, W)
  expect_equal(v$sd^2, v$variance)
  expect_equal(v$variance[1, ], diag(exact))
  set.seed(713)
  n <- 80000
  a <- rexp(n, 3)
  b <- rbinom(n, 1, 2/3) * rexp(n, 2)
  # Six estimated standard errors for independent path statistics.
  check <- function(sample, target) {
    expect_lt(abs(mean(sample) - target), 6 * sd(sample) / sqrt(n))
  }
  check((a + b - 2/3) * (2*a - b - 1/3), exact[1, 2])
  y <- (1 - exp(-.4 * (a + b))) / .4
  check(y^2, discountedRewardMoments(x, R, .4)[1, 2, 1])
})

test_that("DTMC payments include step zero and discount only continuation", {
  x <- rewardChain(rbind(c(.5, .5), c(0, 1)), FALSE, FALSE)
  R <- cbind(first = c(1, 99), second = c(-2, 1))
  expect_equal(as.numeric(absorptionRewardMoments(x, R, 1:3)[, , 1]), c(2, 6, 26))
  expect_equal(unname(absorptionRewardCovariance(x, R)[, , 1]), 2 * tcrossprod(c(1, -2)))
  set.seed(812)
  N <- 1 + rgeom(50000, .5)
  expect_equal(as.numeric(discountedRewardMoments(x, R, 0)[, , 1]), c(1, 1))
  expect_error(discountedRewardMoments(x, R, 1), "discount")
  for (d in c(.2, .8)) {
    y <- (1 - d^N) / (1 - d)
    m <- discountedRewardMoments(x, R, d)
    expect_equal(m[1, 1, 1], 1 / (1 - .5 * d))
    expect_lt(abs(mean(y^2) - m[1, 2, 1]), 6 * sd(y^2) / sqrt(length(y)))
  }
  expect_equal(as.numeric(absorptionRewardMoments(x, R, initial = c(b = .75, a = .25))[, , 1]),
               c(.5, 1.5))
})

test_that("closed classes and malformed inputs fail, rare exits are retained", {
  bad <- rewardChain(rbind(c(0, 1, 0), c(1, 0, 0), c(0, 0, 1)), FALSE)
  expect_error(discountedRewardMoments(bad, 1:3, .5), "absorption")
  x <- rewardChain(rbind(c(-1e-10, 1e-10), c(0, 0)))
  expect_equal(as.numeric(absorptionRewardMoments(x, 1:2, 1)), 1e10)
  expect_error(absorptionRewardMoments(x, 1:2, .5), "integer")
  expect_error(absorptionRewardMoments(x, 1:2, initial = c(.5, .6)), "sum")
  expect_error(absorptionRewardMoments(x, c(1, Inf)), "finite")
  expect_error(discountedRewardMoments(x, 1:2, -1), "discount")
  expect_error(.rewardSolver(matrix(1, 2, 2)), "Singular")
})

test_that("fair gambler's ruin: variance of the duration (Feller)", {
  N <- 6; g <- gamblersRuin(N, 0.5); k <- 1:(N - 1)
  r <- setNames(as.numeric(!states(g) %in% c("0", N)), states(g))
  v <- absorptionRewardVariance(g, r)$variance[, 1]
  expect_equal(unname(v), k * (N - k) * (k^2 + (N - k)^2 - 2) / 3, tolerance = 1e-9)
})

test_that("Erlang(2, lambda) absorption time: raw moments and sojourn covariance", {
  l <- 3; s <- c("a", "b", "c")
  Q <- matrix(c(-l, l, 0, 0, -l, l, 0, 0, 0), 3, byrow = TRUE, dimnames = list(s, s))
  erl <- new("ctmc", generator = Q, states = s)
  m <- absorptionRewardMoments(erl, c(a = 1, b = 1, c = 0), k = 1:3, initial = "a")
  expect_equal(unname(m[1, , 1]), c(2 / l, 6 / l^2, 24 / l^3), tolerance = 1e-12)
  R2 <- cbind(inA = c(a = 1, b = 0, c = 0), inB = c(a = 0, b = 1, c = 0))
  V <- absorptionRewardCovariance(erl, R2, initial = "a")[, , 1]
  expect_equal(unname(V), diag(1 / l^2, 2), tolerance = 1e-12)
})

