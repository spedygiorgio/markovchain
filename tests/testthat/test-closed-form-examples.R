# Closed-form checks for the features of PRs #323, #325, #326, #327 and #329.
# Each block runs only once the corresponding feature is in the package, so
# this file can be merged before or after those pull requests.

hasFun <- function(f) exists(f, envir = asNamespace("markovchain"), inherits = FALSE)
hasArg <- function(f, a) a %in% names(formals(get(f, envir = asNamespace("markovchain"))))

test_that("fair gambler's ruin: variance of the duration (Feller)", {
  skip_if_not(hasFun("absorptionRewardVariance"))
  N <- 6; g <- gamblersRuin(N, 0.5); k <- 1:(N - 1)
  r <- setNames(as.numeric(!states(g) %in% c("0", N)), states(g))
  v <- absorptionRewardVariance(g, r)$variance[, 1]
  expect_equal(unname(v), k * (N - k) * (k^2 + (N - k)^2 - 2) / 3, tolerance = 1e-9)
})

test_that("Erlang(2, lambda) absorption time: raw moments and sojourn covariance", {
  skip_if_not(hasFun("absorptionRewardMoments"))
  l <- 3; s <- c("a", "b", "c")
  Q <- matrix(c(-l, l, 0, 0, -l, l, 0, 0, 0), 3, byrow = TRUE, dimnames = list(s, s))
  erl <- new("ctmc", generator = Q, states = s)
  m <- absorptionRewardMoments(erl, c(a = 1, b = 1, c = 0), k = 1:3, initial = "a")
  expect_equal(unname(m[1, , 1]), c(2 / l, 6 / l^2, 24 / l^3), tolerance = 1e-12)
  R2 <- cbind(inA = c(a = 1, b = 0, c = 0), inB = c(a = 0, b = 1, c = 0))
  V <- absorptionRewardCovariance(erl, R2, initial = "a")[, , 1]
  expect_equal(unname(V), diag(1 / l^2, 2), tolerance = 1e-12)
})

test_that("two-state chain: Kemeny constant, its derivative and elasticity", {
  skip_if_not(hasFun("markovSensitivity"))
  a <- .2; b <- .3
  x <- new("markovchain", states = c("A", "B"),
           transitionMatrix = matrix(c(1 - a, a, b, 1 - b), 2, byrow = TRUE))
  K <- markovSensitivity(x, "kemenyConstant")
  expect_equal(K$value, 1 / (a + b), tolerance = 1e-12)
  expect_true(max(abs(K$jacobian + 1 / (a + b)^2)) < 1e-12)
  S <- markovSensitivity(x)
  expect_true(max(abs(colSums(S$jacobian))) < 1e-12)
  expect_equal(S$jacobian["B", "A->B"], b / (a + b)^2, tolerance = 1e-12)
  expect_equal(markovElasticity(x)["B", "A->B"], b / (a + b), tolerance = 1e-12)
})

test_that("delta method log likelihood agrees with markovchainFit", {
  skip_if_not(hasFun("logLik.markovchainDeltaMethod"))
  s <- c("R", "N", "S")
  P <- matrix(c(.5, .25, .25, .5, 0, .5, .25, .25, .5), 3, byrow = TRUE, dimnames = list(s, s))
  set.seed(1)
  sq <- rmarkovchain(500, new("markovchain", transitionMatrix = P))
  d <- deltaMethodProperties(sq, "steadyStates", structuralZeros = P == 0, transform = "logit")
  expect_equal(as.numeric(logLik(d)), markovchainFit(sq)$logLikelihood, tolerance = 1e-8)
  expect_true(all(d$ci > 0 & d$ci < 1))
  expect_equal(attr(logLik(d), "df"), 5)
})

test_that("ctmcFit with right censoring counts the censored sojourn as exposure", {
  skip_if_not(hasArg("ctmcFit", "endTime"))
  f <- ctmcFit(list(c("a", "b", "a", "b"), c(0, 2, 3, 7)), endTime = 10)
  expect_equal(f$estimate@generator["a", "b"], 2 / 6, tolerance = 1e-12)  # 2 jumps / exposure 6
  expect_equal(f$estimate@generator["b", "a"], 1 / 4, tolerance = 1e-12)  # 1 jump / exposure 1 + 3
})

test_that("a tiny exit rate is not absorption", {
  skip_if_not(hasArg("deltaMethodProperties", "structuralZeros"))  # robustness fixes of #323
  s <- c("a", "b", "c")
  Q <- matrix(c(-1e-9, 1e-9, 0, 1, -2, 1, 0, 0, 0), 3, byrow = TRUE, dimnames = list(s, s))
  m <- meanAbsorptionTime(new("ctmc", generator = Q, states = s))
  expect_true(all(c("a", "b") %in% names(m)))
  expect_gt(m[["a"]], 1e9)
})

test_that("waiting time for two consecutive heads has Fibonacci masses (Feller)", {
  ph <- phaseType(matrix(c(.5, .5, .5, 0), 2), initial = c(1, 0), type = "discrete")
  n <- c(8, 2:6, 3, 12)
  expect_equal(dphasetype(n, ph), c(13, 1, 1, 2, 3, 5, 1, 89) / 2^n)
})
