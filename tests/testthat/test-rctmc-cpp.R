# rctmc() runs its loop in C++ (.rctmcRcpp). For a given seed it must give the
# very path of the R loop it replaced, kept in helper-rctmc.R.
pathLikeRctmc <- function(chain, seed, n, T = 0, initDist = numeric(), include.T0 = TRUE) {
  set.seed(seed)
  new <- rctmc(n, chain, initDist = initDist, T = T, include.T0 = include.T0)
  after <- stats::runif(1)    # the generator must end in the same state too
  set.seed(seed)
  # the first lines of rctmc(): the initial state, then the embedded chain
  state <- if (identical(initDist, numeric())) sample(chain@states, 1)
           else sample(chain@states, 1, prob = initDist)
  generator <- if (chain@byrow) chain@generator else t(chain@generator)
  trans <- generatorToTransitionMatrix(generator)
  old <- .rctmcReference(chain, state, generator, trans, n, T, include.T0)
  expect_identical(new, old)
  expect_identical(after, stats::runif(1))
}

test_that("rctmc() gives the same paths as the former R loop", {
  set.seed(7)
  for (k in c(2L, 4L, 9L)) {
    Q <- matrix(stats::runif(k * k), k)
    Q[matrix(stats::runif(k * k) < 0.3, k)] <- 0
    dimnames(Q) <- NULL
    diag(Q) <- 0
    Q[cbind(seq_len(k), c(2:k, 1L))] <- 1
    diag(Q) <- -rowSums(Q)
    nm <- paste0("s", seq_len(k))
    chain <- new("ctmc", generator = Q, states = nm, byrow = TRUE)
    for (seed in c(1, 42, 2024)) {
      pathLikeRctmc(chain, seed, n = 200)                          # fixed number of jumps
      pathLikeRctmc(chain, seed, n = Inf, T = 25)                  # time horizon
      pathLikeRctmc(chain, seed, n = 50, T = 3)                    # whichever comes first
      pathLikeRctmc(chain, seed, n = 30, include.T0 = FALSE)
      pathLikeRctmc(chain, seed, n = 30, initDist = c(1, rep(0, k - 1)))
    }
    # generator stored by columns
    byCol <- new("ctmc", generator = t(Q), states = nm, byrow = FALSE)
    pathLikeRctmc(byCol, 5, n = 100)
  }
})

test_that("rctmc() stops in absorbing states and handles empty paths", {
  Q <- matrix(c(-1, 1, 0, 0), 2, byrow = TRUE, dimnames = list(c("a", "b"), c("a", "b")))
  chain <- new("ctmc", generator = Q, states = c("a", "b"), byrow = TRUE)
  for (seed in 1:5) {
    pathLikeRctmc(chain, seed, n = 20)
    pathLikeRctmc(chain, seed, n = 20, include.T0 = FALSE)
    pathLikeRctmc(chain, seed, n = Inf, T = 0.01)     # often no jump before T: empty path
  }
  set.seed(1)
  empty <- rctmc(Inf, chain, initDist = c(0, 1), T = 1, include.T0 = FALSE)   # starts absorbed
  expect_identical(empty, list(NULL, NULL))
  expect_equal(rctmc(5, chain, initDist = c(0, 1))[[1]], "b")
})

test_that("rctmc() is no longer quadratic in the number of jumps", {
  skip_on_cran()
  Q <- matrix(c(-2, 1, 1, 1, -3, 2, 0.5, 0.5, -1), 3, byrow = TRUE,
              dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  chain <- new("ctmc", generator = Q, states = c("a", "b", "c"), byrow = TRUE)
  elapsed <- system.time(path <- rctmc(1e5, chain, initDist = c(1, 0, 0)))[["elapsed"]]
  expect_length(path[[1]], 1e5 + 1)
  expect_true(all(diff(path[[2]]) > 0))
  expect_lt(elapsed, 5)   # 53 s with the R loop
})
