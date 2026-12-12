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
})

test_that("censored zero-jump paths flag nonregular inference", {
  path <- list("a", 0, endTime = 2)
  stat <- list(rate = function(m) m@generator["a", "b"])
  expect_warning(d <- deltaMethodProperties(path, stat, "ctmc", possibleStates = "b",
                                            absorbing = "b", transform = "log"), "boundary")
  expect_equal(d$diagnostics$boundary, "rate")
  expect_equal(attr(logLik(d), "df"), 1)
  expect_true(is.na(d$ci[1]))
  expect_error(deltaMethodProperties(data.frame(x = 1:2, t = 0:1), model = "ctmc"), "panel")
})

test_that("delta method log likelihood agrees with markovchainFit", {
  s <- c("R", "N", "S")
  P <- matrix(c(.5, .25, .25, .5, 0, .5, .25, .25, .5), 3, byrow = TRUE, dimnames = list(s, s))
  set.seed(1)
  sq <- rmarkovchain(500, new("markovchain", transitionMatrix = P))
  d <- deltaMethodProperties(sq, "steadyStates", structuralZeros = P == 0, transform = "logit")
  expect_equal(as.numeric(logLik(d)), markovchainFit(sq)$logLikelihood, tolerance = 1e-8)
  expect_true(all(d$ci > 0 & d$ci < 1))
  expect_equal(attr(logLik(d), "df"), 5)
})

test_that("confint inherits the fitted level unless explicitly overridden", {
  n <- matrix(c(8, 2, 3, 7), 2, dimnames = list(letters[1:2], letters[1:2]))
  d <- deltaMethodProperties(n, level = .90, transform = "logit")
  expect_equal(confint(d), d$ci)
  expect_false(isTRUE(all.equal(confint(d, level = .95), d$ci)))
})
