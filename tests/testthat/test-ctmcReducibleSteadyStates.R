# steadyStates() of reducible ctmc objects.
ctmcOf <- function(Q, byrow = TRUE) {
  st <- letters[seq_len(nrow(Q))]
  diag(Q) <- 0
  diag(Q) <- -rowSums(Q)
  dimnames(Q) <- list(st, st)
  new("ctmc", states = st, byrow = byrow, generator = if (byrow) Q else t(Q))
}

test_that("one absorbing state takes all the stationary mass", {
  two <- matrix(c(0, 2, 0, 0), 2, byrow = TRUE)
  expect_equal(steadyStates(ctmcOf(two))[1, ], c(a = 0, b = 1))
  cav <- matrix(c(0, 0.13, 0, 0.04, 0.23, 0, 0.34, 0.04, 0, 0.13, 0, 0.31, 0, 0, 0, 0),
                4, byrow = TRUE)
  expect_equal(steadyStates(ctmcOf(cav))[1, ], c(a = 0, b = 0, c = 0, d = 1))
  expect_equal(steadyStates(ctmcOf(cav, byrow = FALSE))[, 1], c(a = 0, b = 0, c = 0, d = 1))
})

test_that("one closed class that is not absorbing gives zero mass to transient states", {
  Q <- matrix(c(0, 1, 1, 0, 0, 3, 0, 1, 0), 3, byrow = TRUE)
  expect_equal(steadyStates(ctmcOf(Q))[1, ], c(a = 0, b = 0.25, c = 0.75))
})

test_that("several closed classes give NULL with a warning", {
  twoAbsorbing <- matrix(c(0, 1, 1, 0, 0, 0, 0, 0, 0), 3, byrow = TRUE)
  mixed <- matrix(c(0, 1, 0, 1, 0, 0, 0, 0, 0), 3, byrow = TRUE)
  for (Q in list(twoAbsorbing, mixed, matrix(0, 3, 3))) {
    expect_warning(ss <- steadyStates(ctmcOf(Q)), "multiplicity")
    expect_null(ss)
  }
})

test_that("a chain close to reducible keeps a valid stationary distribution", {
  Q <- matrix(c(0, 1, 1, 1e-6, 0, 3, 0, 1, 0), 3, byrow = TRUE)
  x <- ctmcOf(Q)
  pi <- steadyStates(x)
  expect_equal(sum(pi), 1)
  expect_true(all(pi > 0))
  expect_lt(max(abs(pi %*% x@generator)), 1e-12)
})
