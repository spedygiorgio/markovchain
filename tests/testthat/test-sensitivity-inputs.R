test_that("sensitivity rejects inconsistent models and constraints", {
  s <- c("a", "b")
  P <- matrix(0.5, 2, 2, dimnames = list(s, s))
  x <- new("markovchain", states = s, transitionMatrix = P)
  expect_error(markovSensitivity(P), "Expected a markovchain")
  expect_error(markovSensitivity(x, c("entropyRate", "steadyStates")), "one statistic")
  expect_error(markovSensitivity(x, "unknown"), "Unknown statistic")
  expect_error(markovSensitivity(x, structuralZeros = diag(2) == 1), "Invalid structuralZeros")
  expect_error(markovSensitivity(x, "meanAbsorptionTime"), "Need absorbing")
  x@transitionMatrix[1, 1] <- 0.9
  expect_error(markovSensitivity(x), "Invalid transition matrix")
})

test_that("absorption rewards follow state names and detect overflow", {
  s <- c("open", "done")
  P <- matrix(c(.5, .5, 0, 1), 2, byrow = TRUE, dimnames = list(s, s))
  x <- new("markovchain", states = s, transitionMatrix = P)
  fit <- function(r) markovSensitivity(x, "expectedAbsorptionReward", rewards = r)
  expect_equal(fit(c(done = 0, open = 3)), fit(c(3, 0)))
  expect_equal(unname(fit(c(done = 0, open = 3))$value), 6)
  expect_error(fit(c(1, Inf)), "finite reward")
  expect_error(fit(c(open = 1, other = 2)), "Invalid reward names")
  expect_error(fit(c(.Machine$double.xmax, 0)), "Non-finite sensitivity")
})

test_that("closed classes and fully constrained dynamics are distinguished", {
  s <- letters[1:3]
  P <- diag(3)[c(2, 1, 3), ]
  dimnames(P) <- list(s, s)
  x <- new("markovchain", states = s, transitionMatrix = P)
  expect_error(markovSensitivity(x, "meanAbsorptionTime"), "cannot reach absorption")
  expect_equal(dim(markovElasticity(x, "transitionProbabilities", horizon = 2)), c(9L, 0L))
})

test_that("a statistic finite only at the fit cannot be differentiated", {
  s <- c("a", "b")
  counts <- matrix(10, 2, 2, dimnames = list(s, s))
  f <- function(x) if (x@transitionMatrix[1, 1] == 0.5) 1 else Inf
  expect_error(deltaMethodProperties(counts, list(local = f), jacobianMethod = "numeric"),
               "cannot be computed near the estimate")
})
