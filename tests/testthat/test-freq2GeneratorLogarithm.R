# Without a reliable real principal logarithm the estimate comes with a warning
# that gives the reason and the largest difference between exp(t Q) and P.
gapOf <- function(Q, P, t = 1) max(abs(expm::expm(t * Q) - P))
validGenerator <- function(Q) {
  all(is.finite(Q)) && all(Q[row(Q) != col(Q)] >= 0) && max(abs(rowSums(Q))) < 1e-10
}
expect_gap_warning <- function(P, reason, t = 1, ...) {
  w <- NULL
  Q <- withCallingHandlers(freq2Generator(P, t, ...), warning = function(e) {
    w <<- c(w, conditionMessage(e))
    invokeRestart("muffleWarning")
  })
  expect_length(w, 1)
  expect_match(w, reason)
  expect_equal(as.numeric(sub(".* is ", "", w)), signif(gapOf(Q, P, t), 2))
  expect_true(validGenerator(Q))
  Q
}

test_that("freq2Generator() warns when 'P' has a negative eigenvalue", {
  # far from P
  P <- matrix(c(0.2, 0.8, 0.8, 0.2), 2)
  for (m in c("QO", "WA", "DA")) {
    expect_gt(gapOf(expect_gap_warning(P, "negative eigenvalue", method = m), P), 0.5)
  }
  expect_gt(gapOf(expect_gap_warning(P, "negative eigenvalue", t = 2), P, 2), 0.5)
  # close to P: an eigenvalue of -0.02
  P <- matrix(c(0.90, 0.05, 0.05, 0.1, 0.44, 0.46, 0.1, 0.46, 0.44), 3, byrow = TRUE)
  expect_lt(gapOf(expect_gap_warning(P, "negative eigenvalue"), P), 0.021)
})

test_that("freq2Generator() warns when 'P' is singular to working precision", {
  # an eigenvalue that is exactly zero, which depends on the linear algebra
  # library, gives a logarithm that is not finite, and that is an error
  singular <- tryCatch(suppressWarnings(freq2Generator(matrix(0.5, 2, 2))), error = conditionMessage)
  skip_if(is.character(singular), "eigenvalue computed as exactly zero")
  P <- matrix(0.5, 2, 2)
  expect_lt(gapOf(expect_gap_warning(P, "singular"), P), 1e-12)
  # the exponential of a generator
  P <- expm::expm(20 * matrix(c(-1, 1, 1, -1), 2))
  expect_lt(gapOf(expect_gap_warning(P, "singular"), P), 1e-12)
})

test_that("freq2Generator() is silent when the logarithm is real", {
  P <- matrix(c(0.90, 0.08, 0.02, 0.1, 0.8, 0.1, 0, 0.1, 0.9), 3, byrow = TRUE)
  expect_silent(freq2Generator(P))
})

test_that("a matrix with complex eigenvalues and a real logarithm is accepted", {
  Q <- matrix(c(-1, 1, 0, 0, -1, 1, 1, 0, -1), 3, byrow = TRUE)
  P <- expm::expm(0.5 * Q)
  expect_true(is.complex(eigen(P)$values))
  expect_equal(unname(freq2Generator(P, 0.5)), Q, tolerance = 1e-8)
})

test_that("very small eigenvalues of a valid matrix are not taken as zero", {
  Q <- matrix(c(-22, 22, 0, 0.5, -1, 0.5, 0, 0, 0), 3, byrow = TRUE)
  P <- expm::expm(Q)
  expect_lt(min(Mod(eigen(P)$values)), 1e-9)
  expect_equal(unname(freq2Generator(P, 1)), Q, tolerance = 1e-3)
})
