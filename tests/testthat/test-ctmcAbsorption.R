# Absorption in continuous time Markov chains: ExpectedTime() with sets of
# target states, meanAbsorptionTime(), absorptionProbabilities() and
# expectedAbsorptionReward() for ctmc objects.

machineCTMC <- function(byrow = TRUE) {
  states <- c("W", "D", "F1", "F2")
  gen <- matrix(c(-0.6, 0.5, 0, 0.1,
                  0.2, -1.5, 1, 0.3,
                  0, 0, 0, 0,
                  0, 0, 0, 0), nrow = 4, byrow = TRUE,
                dimnames = list(states, states))
  if (byrow) {
    new("ctmc", states = states, byrow = TRUE, generator = gen)
  } else {
    new("ctmc", states = states, byrow = FALSE, generator = t(gen))
  }
}

test_that("closed forms: competing absorption and a sequence of phases", {
  # from state 0, absorbed in A at rate a or in B at rate b
  a <- 2; b <- 3
  st <- c("0", "A", "B")
  Q <- matrix(c(-(a + b), a, b, 0, 0, 0, 0, 0, 0), 3, byrow = TRUE, dimnames = list(st, st))
  C <- new("ctmc", states = st, byrow = TRUE, generator = Q)
  expect_equal(meanAbsorptionTime(C), c("0" = 1 / (a + b)))
  expect_equal(absorptionProbabilities(C),
               matrix(c(a, b) / (a + b), 1, dimnames = list("0", c("A", "B"))))
  expect_equal(expectedAbsorptionReward(C, c(7, 100, 100)), c("0" = 7 / (a + b)))

  # phases 1 -> 2 -> 3 (absorbing): an Erlang-like time 1/l1 + 1/l2
  l1 <- 0.5; l2 <- 4
  st <- c("p1", "p2", "end")
  Q <- matrix(c(-l1, l1, 0, 0, -l2, l2, 0, 0, 0), 3, byrow = TRUE, dimnames = list(st, st))
  C <- new("ctmc", states = st, byrow = TRUE, generator = Q)
  expect_equal(meanAbsorptionTime(C), c(p1 = 1 / l1 + 1 / l2, p2 = 1 / l2))
  expect_equal(expectedAbsorptionReward(C, c(p1 = 1, p2 = 10, end = 0)),
               c(p1 = 1 / l1 + 10 / l2, p2 = 10 / l2))
})

test_that("absorption agrees with the embedded jump chain", {
  for (byrow in c(TRUE, FALSE)) {
    C <- machineCTMC(byrow)
    Q <- machineCTMC()@generator
    rates <- -diag(Q)[1:2]
    P <- generatorToTransitionMatrix(Q)
    emb <- new("markovchain", states = rownames(Q), transitionMatrix = P)
    # probabilities: those of the embedded chain (existing discrete time method)
    expect_equal(absorptionProbabilities(C), absorptionProbabilities(emb))
    # times: expected visits of the embedded chain times mean holding times
    visits <- solve(diag(2) - P[1:2, 1:2])
    expect_equal(meanAbsorptionTime(C), setNames(as.numeric(visits %*% (1 / rates)), c("W", "D")))
    r <- c(W = 10, D = 4, F1 = 0, F2 = 0)
    expect_equal(expectedAbsorptionReward(C, r),
                 setNames(as.numeric(visits %*% (r[1:2] / rates)), c("W", "D")))
    # rows of the absorption probabilities sum to 1
    expect_equal(unname(rowSums(absorptionProbabilities(C))), c(1, 1))
  }
})

test_that("ExpectedTime accepts names, sets of target states and all starting states", {
  C <- machineCTMC()
  mat <- meanAbsorptionTime(C)
  expect_equal(ExpectedTime(C, j = c("F1", "F2"))[c("W", "D")], mat)
  expect_equal(ExpectedTime(C, "W", c("F1", "F2")), mat[["W"]])
  expect_equal(ExpectedTime(C, 1, c(3, 4), useRCpp = FALSE), mat[["W"]])
  expect_equal(ExpectedTime(C, "F1", c("F1", "F2")), 0)
  all <- ExpectedTime(C, j = 3:4)
  expect_named(all, c("W", "D", "F1", "F2"))
  expect_equal(unname(all[3:4]), c(0, 0))
  # a single target state, as before, also by name; repeated targets are ignored
  states <- c("a", "b", "c", "d")
  gen <- matrix(c(-1, 1/2, 1/2, 0, 1/4, -1/2, 0, 1/4, 1/6, 0, -1/3, 1/6, 0, 0, 0, 0),
                nrow = 4, byrow = TRUE, dimnames = list(states, states))
  ctmc <- new("ctmc", states = states, byrow = TRUE, generator = gen)
  expect_equal(ExpectedTime(ctmc, 1, 4), ExpectedTime(ctmc, "a", "d"))
  expect_equal(ExpectedTime(ctmc, 1, c(4, 4)), ExpectedTime(ctmc, 1, 4))
  expect_equal(ExpectedTime(ctmc, j = "d")[["a"]], meanAbsorptionTime(ctmc)[["a"]])
})

test_that("invalid input is rejected", {
  C <- machineCTMC()
  expect_error(ExpectedTime(C, 1, "Z"), "'j' must give states")
  expect_error(ExpectedTime(C, 9, 3), "'i' must give states")
  expect_error(ExpectedTime(C, c(1, 2), 3), "single state")
  expect_error(ExpectedTime(C, 1, 2.5), "'j' must give states")
  expect_error(expectedAbsorptionReward(C, c(1, 2)), "one element per state")
  expect_error(expectedAbsorptionReward(C, c(W = 1, D = 2, F1 = 0, X = 0)), "names of 'rewards'")
  expect_error(expectedAbsorptionReward(machineCTMC()@generator, rep(0, 4)), "not a ctmc")
  # no absorbing state
  st <- c("a", "b")
  irr <- new("ctmc", states = st, byrow = TRUE,
             generator = matrix(c(-1, 1, 2, -2), 2, byrow = TRUE, dimnames = list(st, st)))
  expect_error(meanAbsorptionTime(irr), "no absorbing")
  # a closed class {b, c} that never reaches the absorbing state d
  st <- c("a", "b", "c", "d")
  Q <- matrix(c(-2, 1, 0, 1,
                0, -1, 1, 0,
                0, 1, -1, 0,
                0, 0, 0, 0), 4, byrow = TRUE, dimnames = list(st, st))
  trap <- new("ctmc", states = st, byrow = TRUE, generator = Q)
  expect_error(absorptionProbabilities(trap), "b, c cannot reach")
})
