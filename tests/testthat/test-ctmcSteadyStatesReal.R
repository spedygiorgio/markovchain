# steadyStates() of a ctmc returns a real matrix (eigen() of a non-symmetric
# matrix gives complex eigenvectors with zero imaginary part).

test_that("steadyStates of an irreducible ctmc is real and solves pi Q = 0", {
  # not a birth-death process: every pair of states communicates directly
  Q <- matrix(c(-3, 2, 1,
                1, -2, 1,
                2, 2, -4), 3, byrow = TRUE,
              dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  pi <- c(a = 0.3, b = 0.5, c = 0.2)

  byRow <- steadyStates(new("ctmc", states = c("a", "b", "c"), byrow = TRUE, generator = Q))
  expect_false(is.complex(byRow))
  expect_true(is.numeric(byRow))
  expect_equal(dim(byRow), c(1L, 3L))
  expect_equal(byRow[1, ], pi)
  expect_equal(as.numeric(byRow %*% Q), rep(0, 3))

  byCol <- steadyStates(new("ctmc", states = c("a", "b", "c"), byrow = FALSE, generator = t(Q)))
  expect_false(is.complex(byCol))
  expect_equal(dim(byCol), c(3L, 1L))
  expect_equal(byCol[, 1], pi)

  # the result can be used directly in real arithmetic and comparisons
  expect_equal(sum(byRow * c(0, 1, 2)), 0.9)
  expect_true(all(byRow > 0))
})

test_that("a larger random irreducible ctmc also gives a real stationary vector", {
  set.seed(42)
  n <- 6
  Q <- matrix(runif(n * n), n)
  diag(Q) <- 0
  diag(Q) <- -rowSums(Q)
  st <- paste0("s", 1:n)
  dimnames(Q) <- list(st, st)
  ss <- steadyStates(new("ctmc", states = st, byrow = TRUE, generator = Q))
  expect_false(is.complex(ss))
  expect_equal(sum(ss), 1)
  expect_equal(as.numeric(ss %*% Q), rep(0, n), tolerance = 1e-10)
})

test_that("a reducible ctmc still gives NULL with a warning", {
  st <- c("a", "b", "c", "d")
  Q <- matrix(c(-1, 1, 0, 0,
                2, -2, 0, 0,
                0, 0, -3, 3,
                0, 0, 1, -1), 4, byrow = TRUE, dimnames = list(st, st))
  expect_warning(ss <- steadyStates(new("ctmc", states = st, byrow = TRUE, generator = Q)),
                 "multiplicity")
  expect_null(ss)
})
