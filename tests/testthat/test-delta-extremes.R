test_that("CTMC inputs reject ambiguous names and arithmetic overflow", {
  s <- c("a", "b")
  jumps <- matrix(c(0, 1, 1, 0), 2, dimnames = list(s, s))
  times <- c(a = 1, b = 1)
  ambiguous <- list(transitions = jumps, holdingTimes = times, holdingTimes = 2 * times)
  expect_error(deltaMethodProperties(ambiguous, model = "ctmc"),
               "duplicate CTMC sufficient statistics")
  path <- list(s, c(0, .Machine$double.xmax))
  expect_error(deltaMethodProperties(list(path, path), model = "ctmc"),
               "non-finite total holding time")
  exposure <- c(a = .Machine$double.xmin, b = 1)
  expect_error(deltaMethodProperties(list(transitions = 10 * jumps, holdingTimes = exposure),
                                     model = "ctmc"), "non-finite estimated rates")
})

test_that("finite perturbed statistics can overflow the numerical Jacobian", {
  s <- c("a", "b")
  counts <- matrix(10, 2, 2, dimnames = list(s, s))
  contrast <- function(x) sign(x@transitionMatrix[1, 1] - 0.5) * 1e305
  expect_error(deltaMethodProperties(counts, list(contrast = contrast)),
               "non-finite Jacobian")
})
