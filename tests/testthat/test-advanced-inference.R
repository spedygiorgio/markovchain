test_that("censoring contributes time, never a jump", {
  path <- list(c("a", "b", "a"), c(0, 1, 3))
  fit <- ctmcFit(path, endTime = 6)
  expect_equal(fit$holdingTimes, c(a = 4, b = 2))
  expect_equal(sum(fit$counts), 2)
  expect_equal(fit$estimate@generator[1, 2], .25)
  expect_equal(ctmcFit(path, FALSE, endTime = 6)$estimate@generator,
               t(fit$estimate@generator))
  expect_equal(ctmcFit(list("a", 0), endTime = 4)$holdingTimes, c(a = 4))
  for (end in list(2, NA_real_, Inf, c(3, 4), "6"))
    expect_error(ctmcFit(path, endTime = end), "endTime")
  expect_error(ctmcFit(data.frame(state = letters[1:2], time = 0:1)), "panel")
})

test_that("conditional likelihood counts free parameters and respects constraints", {
  n <- matrix(c(8, 2, 3, 7), 2, byrow = TRUE, dimnames = list(letters[1:2], letters[1:2]))
  d <- deltaMethodProperties(n, list(p = function(m) m@transitionMatrix[1, 2]))
  ll <- sum(n * log(n / 10))
  expect_equal(as.numeric(logLik(d)), ll)
  expect_equal(AIC(d), 4 - 2 * ll)
  expect_equal(BIC(d), 2 * log(20) - 2 * ll)
  expect_equal(vcov(d), d$vcov)
  expect_equal(confint(d), d$ci)
  expect_equal(as.numeric(confint(d, "p", transform = "logit")),
               plogis(qlogis(.2) + qnorm(c(.025, .975)) / sqrt(1.6)))
  expect_equal(as.numeric(confint(d, transform = "log")),
               .2 * exp(qnorm(c(.025, .975)) * sqrt(.016) / .2))
  expect_true(d$diagnostics$rare[1, 2])
  n[1, 2] <- 0
  expect_warning(b <- deltaMethodProperties(n, list(p = function(m) m@transitionMatrix[1, 2]),
                                           structuralZeros = n == 0, transform = "logit"), "boundary")
  expect_equal(attr(logLik(b), "df"), 1)
  expect_true(all(is.na(b$ci)))
  expect_true(b$diagnostics$illConditioned)
  expect_equal(b$diagnostics$nearAbsorbing, "a")
})

test_that("exact paths retain horizons and fixed jump designs", {
  paths <- list(list(c("a", "b"), c(0, 2), endTime = 4), list("a", 0, endTime = 3))
  rate <- function(m) m@generator["a", "b"]
  d <- deltaMethodProperties(paths, list(rate = rate), "ctmc", absorbing = "b")
  expect_equal(as.numeric(logLik(d)), log(.2) - 1)
  expect_equal(attr(logLik(d), "nobs"), 2)
  expect_equal(unname(d$se), .2, tolerance = 1e-7)
  sim <- markovchain:::.simulateCT(d$chain@generator, paths)
  expect_equal(sum(sim$times), 7)
  run <- function() bootstrapProperties(paths, list(rate = rate), model = "ctmc",
                                        nboot = 25, absorbing = "b", seed = 11)
  expect_identical(run()$replicates, run()$replicates)
  expect_equal(unname(run()$failures), 0)
  x <- list(c("a", "b", "a"), 0:2)
  q <- ctmcFit(x)$estimate@generator
  expect_equal(sum(markovchain:::.simulateCT(q, list(x))$counts), 2)
  bad <- function(m) if (rate(m) == 1) 1 else Inf
  boot <- bootstrapProperties(x, list(bad = bad, rate = rate), model = "ctmc", nboot = 9, seed = 4)
  expect_equal(unname(boot$failures), c(9, 0))
  expect_true(all(is.na(boot$ci[1, ])))
  expect_error(bootstrapProperties(x, model = "ctmc", method = "multinomial"), "parametric")
})

test_that("censored zero-jump paths flag nonregular inference", {
  path <- list("a", 0, endTime = 2)
  stat <- list(rate = function(m) m@generator["a", "b"])
  expect_warning(d <- deltaMethodProperties(path, stat, "ctmc", possibleStates = "b",
                                            absorbing = "b", transform = "log"), "boundary")
  expect_equal(d$diagnostics$boundary, "rate")
  expect_equal(attr(logLik(d), "df"), 1)
  expect_true(is.na(d$ci[1]))
  expect_error(bootstrapProperties(list(c("a", "a"), 0:1), model = "ctmc"), "actual jumps")
  expect_error(deltaMethodProperties(data.frame(x = 1:2, t = 0:1), model = "ctmc"), "panel")
})
