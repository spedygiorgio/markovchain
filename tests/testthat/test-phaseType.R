# Phase-type distributions: phaseType(), d/p/q/rphasetype(), phaseTypeMoments() and fitPhaseType().

machineCTMC <- function() {
  states <- c("W", "D", "F1", "F2")
  gen <- matrix(c(-0.6, 0.5, 0, 0.1,
                  0.2, -1.5, 1, 0.3,
                  0, 0, 0, 0,
                  0, 0, 0, 0), nrow = 4, byrow = TRUE,
                dimnames = list(states, states))
  new("ctmc", states = states, byrow = TRUE, generator = gen)
}

test_that("Erlang and exponential laws agree with the gamma and exponential laws", {
  S <- matrix(c(-2, 2, 0, 0, -2, 2, 0, 0, -2), 3, byrow = TRUE)
  erlang <- phaseType(S, initial = c(1, 0, 0))
  x <- c(0.1, 0.7, 1.3, 2.5, 6)
  expect_equal(pphasetype(x, erlang), pgamma(x, shape = 3, rate = 2), tolerance = 1e-10)
  expect_equal(pphasetype(x, erlang, lower.tail = FALSE),
               pgamma(x, shape = 3, rate = 2, lower.tail = FALSE), tolerance = 1e-10)
  expect_equal(dphasetype(x, erlang), dgamma(x, shape = 3, rate = 2), tolerance = 1e-10)
  expect_equal(dphasetype(x, erlang, log = TRUE), dgamma(x, shape = 3, rate = 2, log = TRUE),
               tolerance = 1e-10)
  expect_equal(qphasetype(c(0.05, 0.5, 0.99), erlang), qgamma(c(0.05, 0.5, 0.99), 3, 2),
               tolerance = 1e-8)
  # moments of the gamma law: shape (shape + 1) ... / rate^k
  expect_equal(unname(phaseTypeMoments(erlang, 1:3)), c(3 / 2, 3 * 4 / 4, 3 * 4 * 5 / 8))
  expect_equal(mean(erlang), 1.5)

  expo <- phaseType(matrix(-3), initial = 1)
  expect_equal(pphasetype(x, expo), pexp(x, 3))
  expect_equal(dphasetype(c(-1, x), expo), c(0, dexp(x, 3)))
  expect_equal(pphasetype(c(-1, Inf, NA), expo), c(0, 1, NA))
})

test_that("a hyperexponential law is the mixture of exponentials", {
  S <- diag(c(-1, -5))
  h <- phaseType(S, initial = c(0.3, 0.7))
  x <- c(0.2, 1, 3)
  expect_equal(pphasetype(x, h), 0.3 * pexp(x, 1) + 0.7 * pexp(x, 5))
  expect_equal(dphasetype(x, h), 0.3 * dexp(x, 1) + 0.7 * dexp(x, 5))
  expect_equal(unname(phaseTypeMoments(h, 2)), 0.3 * 2 / 1 + 0.7 * 2 / 25)
})

test_that("the time to absorption of a ctmc agrees with the absorption methods", {
  C <- machineCTMC()
  for (s in c("W", "D")) {
    ph <- phaseType(C, initial = s)
    expect_equal(mean(ph), unname(meanAbsorptionTime(C)[s]))
    # the density integrates to 1 and its mean is the first moment
    expect_equal(integrate(function(x) dphasetype(x, ph), 0, Inf)$value, 1, tolerance = 1e-6)
    expect_equal(integrate(function(x) x * dphasetype(x, ph), 0, Inf)$value, mean(ph),
                 tolerance = 1e-6)
  }
  # an initial distribution over all states, with mass on an absorbing one (an atom at 0)
  ph <- phaseType(C, initial = c(0.5, 0.25, 0.25, 0))
  expect_equal(ph$atom, 0.25)
  expect_equal(pphasetype(0, ph), 0.25)
  expect_equal(mean(ph), sum(c(0.5, 0.25) * meanAbsorptionTime(C)))
  expect_equal(qphasetype(0.2, ph), 0)
  # the distribution function is the probability of being absorbed by time t
  Pt <- probabilityatT(C, 2.5)
  expect_equal(pphasetype(2.5, phaseType(C, initial = "W")), sum(Pt["W", c("F1", "F2")]),
               tolerance = 1e-10)
  # named initial distributions over phases or states
  expect_equal(phaseType(C, initial = c(D = 1))$alpha, c(W = 0, D = 1))
})

test_that("discrete phase-type laws: geometric, negative binomial and gambler's ruin", {
  geo <- phaseType(matrix(0.7), initial = 1, type = "discrete")
  k <- 0:8
  # number of trials until the first success of probability 0.3
  expect_equal(dphasetype(k, geo), dgeom(k - 1, 0.3))
  expect_equal(pphasetype(k + 0.5, geo), pgeom(k - 1, 0.3))
  expect_equal(qphasetype(c(0.1, 0.5, 0.9), geo), qgeom(c(0.1, 0.5, 0.9), 0.3) + 1)
  expect_equal(unname(phaseTypeMoments(geo, 1:2)), c(1 / 0.3, (2 - 0.3) / 0.3^2))
  expect_equal(dphasetype(c(1.5, -1), geo), c(0, 0))

  # trials until the third success: negative binomial
  Tm <- matrix(c(0.6, 0.4, 0, 0, 0.6, 0.4, 0, 0, 0.6), 3, byrow = TRUE)
  nb <- phaseType(Tm, initial = c(1, 0, 0), type = "discrete")
  expect_equal(dphasetype(3:12, nb), dnbinom(0:9, size = 3, prob = 0.4))
  expect_equal(unname(phaseTypeMoments(nb, 1:2)),
               c(3 / 0.4, 3 * 0.6 / 0.4^2 + (3 / 0.4)^2))

  ruin <- gamblersRuin(4, 0.5)
  steps <- phaseType(ruin, initial = "2")
  expect_equal(mean(steps), unname(meanAbsorptionTime(ruin)["2"]))
  expect_equal(dphasetype(0:6, steps), c(0, 0, 0.5, 0, 0.25, 0, 0.125))
  expect_equal(phaseType(ruin, initial = "0")$atom, 1)
})

test_that("simulation agrees with the moments", {
  C <- machineCTMC()
  ph <- phaseType(C, initial = "W")
  x <- rphasetype(20000, ph, seed = 1)
  m <- phaseTypeMoments(ph, 1:2)
  expect_equal(mean(x), unname(m[1]), tolerance = 4 * sqrt((m[2] - m[1]^2) / 20000) / m[1])
  expect_identical(x, rphasetype(20000, ph, seed = 1))
  # the caller's stream is left alone
  set.seed(5); a <- runif(1); set.seed(5); rphasetype(10, ph, seed = 2); b <- runif(1)
  expect_identical(a, b)
  ruin <- phaseType(gamblersRuin(4, 0.5), initial = "2")
  y <- rphasetype(20000, ruin, seed = 2)
  expect_true(all(y %% 2 == 0))
  expect_equal(mean(y), 4, tolerance = 0.05)
  expect_length(rphasetype(0, ruin), 0)
})

test_that("phaseType() checks its input", {
  expect_error(phaseType(matrix(c(-1, 2, 0, -1), 2)), "initial")
  expect_error(phaseType(matrix(c(-1, 2, 0, -1), 2), initial = c(1, 0)), "sub-generator")
  expect_error(phaseType(matrix(c(-1, 1, 1, -1), 2), initial = c(1, 0)), "cannot reach")
  expect_error(phaseType(matrix(1), initial = 1, type = "discrete"), "cannot reach")
  expect_error(phaseType(matrix(-1), initial = 2), "sum to at most 1")
  expect_error(phaseType(machineCTMC(), initial = "Z"), "Unknown")
  expect_error(phaseType("a", initial = 1), "ctmc object")
  expect_error(dphasetype(1, list()), "phaseType object")
})

test_that("the EM fit recovers the exponential MLE and increases the likelihood", {
  set.seed(1)
  e <- rexp(200, 3)
  fit <- fitPhaseType(e, 1)
  expect_equal(-fit$estimate$S[1, 1], 1 / mean(e), tolerance = 1e-6)
  expect_equal(fit$logLik, sum(dexp(e, 1 / mean(e), log = TRUE)), tolerance = 1e-8)
  expect_equal(fit$df, 1L)
  # with censoring, the exponential MLE is the number of failures over the total time
  cens <- e > 0.4
  fitc <- fitPhaseType(pmin(e, 0.4), 1, censored = cens)
  expect_equal(-fitc$estimate$S[1, 1], sum(!cens) / sum(pmin(e, 0.4)), tolerance = 1e-6)
})

test_that("the EM fit of Erlang data is close to the Erlang law", {
  set.seed(2)
  x <- rgamma(400, shape = 3, rate = 2)
  fit <- fitPhaseType(x, 3, structure = "coxian", seed = 1)
  expect_true(fit$converged)
  expect_equal(mean(fit$estimate), mean(x), tolerance = 1e-4)
  expect_true(max(abs(pphasetype(c(0.5, 1, 2, 3), fit$estimate) -
                        pgamma(c(0.5, 1, 2, 3), 3, 2))) < 0.05)
  # the Coxian structure is kept, and AIC / BIC work through logLik()
  expect_equal(unname(fit$estimate$alpha), c(1, 0, 0))
  expect_equal(fit$estimate$S[1, 3], 0)
  expect_equal(fit$estimate$S[2, 1], 0)
  expect_equal(AIC(fit), -2 * fit$logLik + 2 * 5)
  # more phases fit better than one; the log-likelihood does not decrease along the iterations
  one <- fitPhaseType(x, 1)
  expect_gt(fit$logLik, one$logLik)
  short <- suppressWarnings(fitPhaseType(x, 3, structure = "coxian", seed = 1, maxIter = 5))
  longer <- suppressWarnings(fitPhaseType(x, 3, structure = "coxian", seed = 1, maxIter = 20))
  expect_gte(longer$logLik, short$logLik)
  expect_warning(fitPhaseType(x, 3, seed = 1, maxIter = 2), "did not converge")
  # weights are frequencies
  w <- fitPhaseType(c(1, 2, 3), 1, weights = c(2, 1, 1))
  expect_equal(-w$estimate$S[1, 1], 4 / 7, tolerance = 1e-6)
  expect_output(print(fit), "Phase-type fit by EM")
})

test_that("fitPhaseType() checks its input", {
  expect_error(fitPhaseType(c(1, -1), 1), "non-negative")
  expect_error(fitPhaseType(1:3, 0), "nPhases")
  expect_error(fitPhaseType(1:3, 1, censored = c(TRUE, TRUE, TRUE)), "uncensored")
  expect_error(fitPhaseType(1:3, 1, weights = c(1, 1)), "weights")
})
