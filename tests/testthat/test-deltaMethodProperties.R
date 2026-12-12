# Delta method intervals for properties of estimated discrete and continuous time chains, and the
# absorbing states of bootstrapProperties().

test_that("two-state chain: the stationary probability against the closed form", {
  x <- c(rep(c("a", "a", "b"), 100), rep(c("a", "b", "b", "b"), 50))
  cnt <- createSequenceMatrix(x)
  na <- sum(cnt["a", ]); nb <- sum(cnt["b", ])
  p12 <- cnt["a", "b"] / na; p21 <- cnt["b", "a"] / nb
  # pi_a = p21 / (p12 + p21)
  g <- c(-p21 / (p12 + p21)^2, p12 / (p12 + p21)^2)
  se <- sqrt(g[1]^2 * p12 * (1 - p12) / na + g[2]^2 * p21 * (1 - p21) / nb)
  d <- deltaMethodProperties(x)
  expect_equal(unname(d$estimate), c(p21, p12) / (p12 + p21))
  expect_equal(unname(d$se), c(se, se), tolerance = 1e-7)
  # pi_a + pi_b = 1: perfectly negatively correlated
  expect_equal(d$vcov[1, 2], -d$vcov[1, 1], tolerance = 1e-7)
  expect_equal(unname(d$ci[, 1]), unname(d$estimate - qnorm(0.975) * d$se))
  # the same from the counts, and a user function
  d2 <- deltaMethodProperties(cnt, statistics = list(pa = function(mc) steadyStates(mc)[1, "a"]))
  expect_equal(unname(d2$se), se, tolerance = 1e-7)
  expect_output(print(d), "Delta method")
})

test_that("the delta method agrees with the bootstrap on the rain data", {
  data(rain)
  stats <- c("steadyStates", "kemenyConstant", "entropyRate")
  d <- deltaMethodProperties(rain$rain, statistics = stats)
  b <- bootstrapProperties(rain$rain, statistics = stats, nboot = 2000, seed = 1)
  expect_equal(d$estimate, b$estimate)
  expect_equal(unname(d$se), unname(b$se), tolerance = 0.1)
  expect_error(deltaMethodProperties(rain$rain, statistics = "mixingTime"), "unknown")
})

test_that("absorbing states: mean absorption times with sequences that stop at absorption", {
  P <- matrix(c(0.7, 0.2, 0.1,
                0.3, 0.6, 0.1,
                0, 0, 1), 3, byrow = TRUE,
              dimnames = list(c("basic", "premium", "churn"), c("basic", "premium", "churn")))
  customers <- new("markovchain", transitionMatrix = P)
  set.seed(3)
  paths <- lapply(1:150, function(i) {
    s <- rmarkovchain(60, customers, t0 = "basic", include.t0 = TRUE)
    s[seq_len(match("churn", s, nomatch = length(s)))]
  })
  expect_error(deltaMethodProperties(paths, statistics = "meanAbsorptionTime"), "absorbing")
  expect_error(bootstrapProperties(paths, statistics = "meanAbsorptionTime"), "never left")
  d <- deltaMethodProperties(paths, statistics = c("meanAbsorptionTime", "absorptionProbabilities"),
                             absorbing = "churn")
  expect_equal(names(d$estimate), c("meanAbsorptionTime.basic", "meanAbsorptionTime.premium",
                                    "absorptionProbabilities.basic->churn",
                                    "absorptionProbabilities.premium->churn"))
  # a single absorbing state: absorption is certain, with no uncertainty
  expect_equal(unname(d$se[3:4]), c(0, 0), tolerance = 1e-8)
  # the true mean absorption time (10) is within the intervals
  expect_true(all(d$ci[1:2, 1] < 10 & d$ci[1:2, 2] > 10))
  b <- bootstrapProperties(paths, statistics = "meanAbsorptionTime", absorbing = "churn",
                           nboot = 1000, seed = 1)
  expect_equal(unname(b$estimate), unname(d$estimate[1:2]))
  expect_equal(unname(b$se), unname(d$se[1:2]), tolerance = 0.15)
  expect_equal(b$chain@transitionMatrix["churn", "churn"], 1)
  expect_error(deltaMethodProperties(paths, absorbing = "basic"), "left in the data")
  expect_error(bootstrapProperties(paths, absorbing = "zzz"), "not states")
})

test_that("coverage of the delta method intervals by simulation", {
  P <- matrix(c(0.6, 0.3, 0.1,
                0.2, 0.5, 0.3,
                0.3, 0.3, 0.4), 3, byrow = TRUE)
  mc <- new("markovchain", states = c("a", "b", "c"), transitionMatrix = P)
  truth <- as.numeric(steadyStates(mc))
  set.seed(10)
  covered <- replicate(300, {
    x <- rmarkovchain(400, mc)
    ci <- deltaMethodProperties(x)$ci
    ci[, 1] <= truth & truth <= ci[, 2]
  })
  # nominal 95%: with 300 replicates the coverage is within 0.91 and 0.99
  expect_true(all(rowMeans(covered) > 0.91 & rowMeans(covered) < 0.99))
})

test_that("continuous time: the mean absorption time against the closed form", {
  # from state 0, absorbed in A at rate a or in B at rate b: observed n_a and n_b exits over time T
  na <- 30; nb <- 50; Tt <- 20
  data <- list(transitions = matrix(c(0, na, nb, 0, 0, 0, 0, 0, 0), 3, byrow = TRUE,
                                    dimnames = list(c("0", "A", "B"), c("0", "A", "B"))),
               holdingTimes = c("0" = Tt, A = 0, B = 0))
  d <- deltaMethodProperties(data, statistics = c("meanAbsorptionTime", "absorptionProbabilities"),
                             model = "ctmc", absorbing = c("A", "B"))
  a <- na / Tt; b <- nb / Tt
  expect_equal(unname(d$estimate[1]), 1 / (a + b))
  # g = 1 / (a + b): gradient -1 / (a + b)^2 for both, variances n / T^2
  se <- sqrt((1 / (a + b)^2)^2 * (na + nb) / Tt^2)
  expect_equal(unname(d$se[1]), se, tolerance = 1e-7)
  # absorption in A: a / (a + b), with the binomial standard error
  pa <- a / (a + b)
  expect_equal(unname(d$estimate[2]), pa)
  expect_equal(unname(d$se[2]), sqrt(pa * (1 - pa) / (na + nb)), tolerance = 1e-7)
  expect_error(deltaMethodProperties(data, model = "ctmc", statistics = "meanAbsorptionTime"),
               "never left")
})

test_that("continuous time: trajectories give the ctmcFit() estimate", {
  traj <- list(c("a", "b", "c", "a", "b", "a", "c", "b", "c", "a"),
               c(0, 0.8, 2.1, 2.4, 4, 5, 5.9, 8.2, 9, 9.7))
  d <- deltaMethodProperties(traj, model = "ctmc")
  fit <- ctmcFit(traj)$estimate
  expect_equal(unname(d$chain@generator), unname(fit@generator), tolerance = 1e-12)
  expect_equal(sum(d$estimate), 1)
  # two copies of a trajectory: same estimate, standard errors divided by sqrt(2)
  d2 <- deltaMethodProperties(list(traj, traj), model = "ctmc")
  expect_equal(d2$estimate, d$estimate)
  expect_equal(d2$se, d$se / sqrt(2), tolerance = 1e-6)
  expect_error(deltaMethodProperties(list(1, 2, 3), model = "ctmc"), "trajectory")
})
