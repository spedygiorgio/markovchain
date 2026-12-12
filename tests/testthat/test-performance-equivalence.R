test_that("phase grids preserve order, duplicates and isolated times", {
  times <- c(1000, 3, 1, 0, 2, 3, 5, 4, NA, Inf)
  d <- phaseType(matrix(0.99), initial = 1, type = "discrete")
  expect_equal(pphasetype(times, d), 1 - 0.99^times, tolerance = 1e-12)
  ct <- phaseType(matrix(-0.01), initial = 1)
  expect_equal(pphasetype(times, ct), pexp(times, 0.01), tolerance = 1e-12)
})

test_that("thinning preserves overflow and rare events", {
  for (p in c(0, 0.4, 1)) {
    chain <- thinningChain(p, c("0" = .7, "1" = .2, "5" = .1), 3)
    for (i in 0:3) {
      b <- 0:i
      expected <- vapply(0:3, function(j) {
        sum(dbinom(b, i, p) * (.7 * (pmin(b, 3) == j) +
          .2 * (pmin(b + 1, 3) == j) + .1 * (j == 3)))
      }, numeric(1))
      expect_equal(unname(chain@transitionMatrix[i + 1, ]), expected)
    }
  }
  expect_gt(thinningChain(.01, c("0" = 1), 10)@transitionMatrix[11, 11], 0)
})

test_that("stationarity handles uneven blocks and a terminal-only state", {
  path <- c("a", "b", "a", "a", "b", "a", "a", "a", "c")
  result <- assessStationarity(path, 2, verbose = FALSE)
  # From a, the two blocks have counts (1,2,0) and (2,0,1).
  # From b, both blocks lead only to a.
  expect_equal(as.numeric(result$statistic), 10/3)
  expect_equal(as.numeric(result$dof), 4)
})
