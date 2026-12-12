.deltaMatrix <- function(x, states = c("a", "b")) {
  matrix(x, length(states), length(states), byrow = TRUE, dimnames = list(states, states))
}

test_that("rare positive probabilities retain their multinomial uncertainty", {
  m <- .deltaMatrix(c(1e12, 1, 30, 20))
  stat <- list(p = function(x) x@transitionMatrix["a", "b"])
  fit <- deltaMethodProperties(m, stat)
  p <- 1 / (1e12 + 1)
  expect_equal(unname(fit$se / (p * sqrt(1 - p))), 1, tolerance = 1e-7)
  expect_true("P[a,b]" %in% colnames(fit$jacobian))
  rev <- deltaMethodProperties(m[2:1, 2:1], stat)
  expect_equal(rev$se / fit$se, c(p = 1))
  expect_equal(rev$estimate, fit$estimate)
})

test_that("constraints distinguish sampling zeros and preserve counts", {
  m <- .deltaMatrix(c(0, 10, 0, 5))
  stat <- list(p = function(x) x@transitionMatrix[1, 2])
  expect_message(fit <- deltaMethodProperties(m, stat, absorbing = "b"), "boundary")
  expect_equal(fit$observedCounts, m)
  expect_equal(fit$counts["b", "b"], 1)
  expect_equal(sum(fit$samplingZeros), 1)
  mask <- m == 0
  expect_silent(deltaMethodProperties(m, stat, absorbing = "b",
                                      structuralZeros = mask[2:1, 2:1]))
  for (bad in list(!mask, unname(mask), m, mask | NA)) {
    expect_error(deltaMethodProperties(m, stat, absorbing = "b", structuralZeros = bad),
                 "structuralZeros")
  }
  b <- bootstrapProperties(m, stat, absorbing = "b", nboot = 10)
  expect_equal(b$observedCounts, m)
})

test_that("invalid counts, state labels and exposures fail early", {
  m <- .deltaMatrix(c(0, 10, 2, 0))
  ct <- function(n, t = c(a = 1, b = 2)) {
    deltaMethodProperties(list(transitions = n, holdingTimes = t), model = "ctmc")
  }
  for (bad in list(m / 3, -m, m * Inf, unname(m), .deltaMatrix(1, c("x", "x")))) {
    expect_error(ct(bad))
    expect_error(deltaMethodProperties(bad))
  }
  expect_error(ct(m + diag(2)), "diagonal")
  for (t in list(c(a = 0, b = 2), c(a = Inf, b = 1), c(a = 1, a = 1, b = 1))) {
    expect_error(ct(m, t), "holding")
  }
  expect_error(deltaMethodProperties(c("a", "", "a")), "state")
  expect_error(deltaMethodProperties(m, possibleStates = NA), "missing")
})

test_that("exact observations exclude instantaneous state changes", {
  run <- function(t) deltaMethodProperties(list(c("a", "b", "a"), t), model = "ctmc")
  for (t in list(c(0, 1, Inf), c(-Inf, 1, 2), c(0, NA, 2), c(0, 2, 1))) {
    expect_error(run(t), "time")
  }
  expect_error(run(c(0, 1, 1)), "simultaneous")
  expect_silent(deltaMethodProperties(list(c("a", "a", "b", "a"), c(0, 0, 1, 2)),
                                      model = "ctmc"))
})

test_that("spectral ties and non-finite evaluations are diagnosed", {
  m <- .deltaMatrix(1, letters[1:3]) + diag(3)
  for (nm in c("slem", "spectralGap", "relaxationTime")) {
    expect_warning(deltaMethodProperties(m, list(alias = nm)), "non-differentiable")
  }
  expect_error(deltaMethodProperties(m, list(x = function(x) Inf)), "non-finite")
  f <- function(x) if (x@transitionMatrix[1, 1] == 0.5) 1 else Inf
  expect_error(deltaMethodProperties(m, list(x = f)), "near the estimate")
  expect_error(deltaMethodProperties(m, list(x = function(x) x@transitionMatrix[1, 1] * 1e200)),
               "covariance")
})

test_that("tiny positive rates survive rescaling and state permutations", {
  n <- .deltaMatrix(c(0, 0, 10, 0, 0, 20, 0, 0, 0), letters[1:3])
  fit <- function(k, perm = 1:3, mask = n == 0) {
    deltaMethodProperties(list(transitions = n[perm, perm],
                               holdingTimes = k * c(a = 1e21, b = 10, c = 0)),
                          "meanAbsorptionTime", "ctmc", absorbing = "c", structuralZeros = mask)
  }
  expect_message(fit(1, mask = NULL), "boundary")
  a <- fit(1)
  b <- fit(1e6, 3:1)
  expect_equal(unname(a$estimate / c(1e20, 0.5)), c(1, 1))
  expect_equal(unname(a$se / a$estimate), 1 / sqrt(c(10, 20)), tolerance = 1e-7)
  expect_equal(unname(b$estimate[names(a$estimate)] / a$estimate), rep(1e6, 2))
  expect_equal(unname(b$se[names(a$se)] / a$se), rep(1e6, 2), tolerance = 1e-7)
  expect_equal(as.numeric(absorptionProbabilities(a$chain)), c(1, 1))
  expect_true("Q[a,c]" %in% colnames(a$jacobian))
})

test_that("fully constrained chains have no estimated parameters", {
  m <- .deltaMatrix(c(1, 0, 0, 1))
  fit <- deltaMethodProperties(m, list(p = function(x) x@transitionMatrix[1, 1]),
                               absorbing = c("a", "b"))
  expect_equal(ncol(fit$jacobian), 0L)
  expect_equal(unname(fit$se), 0)
})

test_that("a tiny exit rate is not absorption", {
  s <- c("a", "b", "c")
  Q <- matrix(c(-1e-9, 1e-9, 0, 1, -2, 1, 0, 0, 0), 3, byrow = TRUE, dimnames = list(s, s))
  m <- meanAbsorptionTime(new("ctmc", generator = Q, states = s))
  expect_true(all(c("a", "b") %in% names(m)))
  expect_gt(m[["a"]], 1e9)
})
