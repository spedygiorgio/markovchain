# sort() for markovchain objects: it reorders the states alphabetically, rows and columns together.
# The method used to be documented but not exported, so these calls go through markovchain::sort().

test_that("the sort method is exported", {
  expect_true("sort" %in% getNamespaceExports("markovchain"))
})

test_that("sort() orders the states of a chain stored by rows", {
  P <- matrix(c(0.1, 0.2, 0.7,
                0.5, 0.3, 0.2,
                0.6, 0.1, 0.3), nrow = 3, byrow = TRUE,
              dimnames = list(c("b", "c", "a"), c("b", "c", "a")))
  mc <- new("markovchain", transitionMatrix = P, states = c("b", "c", "a"), name = "unsorted")

  s <- markovchain::sort(mc)
  expect_s4_class(s, "markovchain")
  expect_equal(states(s), c("a", "b", "c"))
  expect_equal(s@transitionMatrix, P[c("a", "b", "c"), c("a", "b", "c")])
  expect_equal(name(s), "unsorted")

  d <- markovchain::sort(mc, decreasing = TRUE)
  expect_equal(states(d), c("c", "b", "a"))
  expect_equal(d@transitionMatrix, P[c("c", "b", "a"), c("c", "b", "a")])

  # the argument is left unchanged
  expect_equal(states(mc), c("b", "c", "a"))
})

test_that("sort() orders the states of a chain stored by columns", {
  P <- matrix(c(0.1, 0.2, 0.7,
                0.5, 0.3, 0.2,
                0.6, 0.1, 0.3), nrow = 3, byrow = TRUE,
              dimnames = list(c("b", "c", "a"), c("b", "c", "a")))
  mc <- new("markovchain", transitionMatrix = t(P), states = c("b", "c", "a"), byrow = FALSE)

  s <- markovchain::sort(mc)
  expect_equal(states(s), c("a", "b", "c"))
  expect_equal(s@transitionMatrix, t(P)[c("a", "b", "c"), c("a", "b", "c")])
  expect_false(s@byrow)
})

test_that("sort() of other objects is unchanged", {
  expect_equal(sort(c(3, 1, 2)), c(1, 2, 3))
  expect_equal(sort(c("b", "a"), decreasing = TRUE), c("b", "a"))
})
