# Matrices without a real principal logarithm are an error, not a generator.
test_that("freq2Generator() rejects singular matrices and negative eigenvalues", {
  expect_error(freq2Generator(matrix(0.5, 2, 2)), "singular")
  expect_error(freq2Generator(matrix(c(0.2, 0.8, 0.8, 0.2), 2)), "negative eigenvalue")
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
