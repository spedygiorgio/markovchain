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

test_that("the C++ path simulation reproduces the former R loop exactly", {
  set.seed(2024)
  for (n in c(2L, 5L, 12L)) {
    Q <- matrix(stats::runif(n * n), n)
    Q[matrix(stats::runif(n * n) < 0.3, n)] <- 0
    diag(Q) <- 0
    Q[cbind(seq_len(n), c(2:n, 1L))] <- 1   # every state can be left
    diag(Q) <- -rowSums(Q)
    dimnames(Q) <- list(letters[seq_len(n)], letters[seq_len(n)])
    paths <- list(.randomTrajectory(Q, 40), .randomTrajectory(Q, 25, endTime = FALSE),
                  list("b", 0, endTime = 3))
    for (seed in c(1, 17, 333)) {
      set.seed(seed)
      new <- markovchain:::.simulateCT(Q, paths)
      after <- stats::runif(1)   # the generator must also end in the same state
      set.seed(seed)
      old <- .simulateCTReference(Q, paths)
      expect_identical(new$counts, old$counts)
      expect_equal(new$times, old$times, tolerance = 0)
      expect_identical(names(new$times), names(old$times))
      expect_identical(after, stats::runif(1))
    }
  }
  # an absorbing state reached before the horizon: no random number is drawn there
  Q <- matrix(c(-1, 1, 0, 0), 2, byrow = TRUE, dimnames = list(c("a", "b"), c("a", "b")))
  set.seed(5)
  new <- markovchain:::.simulateCT(Q, list(list(c("a", "b"), c(0, 1), endTime = 10)))
  set.seed(5)
  old <- .simulateCTReference(Q, list(list(c("a", "b"), c(0, 1), endTime = 10)))
  expect_identical(new$counts, old$counts)
  expect_equal(new$times, old$times, tolerance = 0)
  expect_equal(sum(new$times), 10)
  expect_error(markovchain:::.simulateCT(Q, list(list(c("a", "b", "a"), 0:2))), "absorbed")
})

test_that("vectorized CTMC sufficient statistics equal the former loop", {
  set.seed(99)
  Q <- matrix(stats::runif(16), 4, dimnames = list(c("w", "x", "y", "z"), c("w", "x", "y", "z")))
  diag(Q) <- 0
  diag(Q) <- -rowSums(Q)
  trajectories <- list(.randomTrajectory(Q, 200), .randomTrajectory(Q, 50, endTime = FALSE),
                       # repeated states (not jumps), integer times, a one-state censored path
                       list(c("x", "x", "y", "y", "w"), c(0L, 2L, 3L, 7L, 8L), endTime = 11L),
                       list("z", 1.5, endTime = 4.25))
  stateNames <- sort(c(rownames(Q), "extra"))
  new <- markovchain:::.ctmcSufficient(trajectories, "extra")
  old <- .ctmcSufficientReference(trajectories, stateNames)
  expect_identical(new$counts, old$counts)
  expect_identical(new$times, old$times)
  one <- markovchain:::.ctmcSufficient(trajectories[[1]], character())
  expect_identical(one$times, .ctmcSufficientReference(trajectories[1], rownames(Q))$times)
})
