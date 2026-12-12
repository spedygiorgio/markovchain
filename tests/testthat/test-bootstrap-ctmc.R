test_that("exact paths retain horizons and fixed jump designs", {
  paths <- list(list(c("a", "b"), c(0, 2), endTime = 4), list("a", 0, endTime = 3))
  rate <- function(m) m@generator["a", "b"]
  d <- deltaMethodProperties(paths, list(rate = rate), "ctmc", absorbing = "b")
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
  expect_error(bootstrapProperties(list(c("a", "a"), 0:1), model = "ctmc"), "actual jumps")
})
