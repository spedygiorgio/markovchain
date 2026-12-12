# Small dense oracles only. Parameter order is column-major, so entries
# from a given origin need not be contiguous.
.denseRowOracle <- function(J, p, origin, totals) {
  S <- (diag(p, nrow = length(p)) - tcrossprod(p)) *
    outer(origin, origin, "==") / totals[origin]
  J %*% S %*% t(J)
}

test_that("structured propagation agrees with dense fitted-chain covariances", {
  set.seed(348)
  for (n in c(3L, 5L, 7L)) {
    states <- paste0("s", seq_len(n))
    for (sparse in c(FALSE, TRUE)) {
      N <- matrix(sample.int(100, n*n, replace = TRUE), n, n,
                  dimnames = list(states, states))
      if (sparse) N[!((col(N) - row(N)) %% n %in% 1:2)] <- 0
      N[n, ] <- 0
      for (model in c("dtmc", "ctmc")) {
        if (model == "dtmc") {
          data <- N
          mask <- N == 0
          mask[n, n] <- FALSE
          f <- function(x) c(a = sum(x@transitionMatrix^2), b = x@transitionMatrix[1, 2])
        } else {
          diag(N) <- 0
          times <- stats::setNames(runif(n, 1, 50), states)
          data <- list(transitions = N, holdingTimes = times)
          mask <- N == 0
          f <- function(x) c(a = sum(x@generator^2), b = x@generator[1, 2])
        }
        fit <- deltaMethodProperties(data, list(stat = f), model, absorbing = states[n],
                                     structuralZeros = mask)
        J <- fit$jacobian
        free <- which(N > 0)
        origin <- row(N)[free]
        if (model == "dtmc") {
          totals <- rowSums(N)
          ref <- .denseRowOracle(J, N[free] / totals[origin], origin, totals)
        } else {
          S <- diag(N[free] / times[origin]^2, nrow = length(free))
          ref <- J %*% S %*% t(J)
        }
        expect_equal(fit$vcov, ref, tolerance = 1e-10)
        expect_equal(fit$se, sqrt(diag(ref)), tolerance = 1e-10)
        expect_identical(rownames(J), names(fit$estimate))
        expect_identical(colnames(J), paste0(if (model == "dtmc") "P[" else "Q[",
                                             states[origin], ",", states[col(N)[free]], "]"))
      }
    }
  }
})

test_that("reduced multinomial rows retain the reference contribution", {
  set.seed(639)
  for (k in 1:20) {
    origin <- sample(rep(c(1L, 3L), c(3L, 2L)))
    totals <- c(101, 0, 49)
    weights <- rexp(5)
    p <- weights / (1 + ave(weights, origin, FUN = sum))
    J <- matrix(rnorm(15), 3, dimnames = list(letters[1:3], LETTERS[1:5]))
    expect_equal(.deltaRowCov(J, p, origin, totals),
                 .denseRowOracle(J, p, origin, totals), tolerance = 1e-12)
  }
  J <- matrix(2, 1, 1, dimnames = list("stat", "p"))
  expect_equal(as.numeric(.deltaRowCov(J, 0.2, 1, 10)), 4 * 0.2 * 0.8 / 10)
  expect_equal(as.numeric(.deltaRowCov(J, 1, 1, 10)), 0)
  expect_equal(as.numeric(.deltaRateCov(J, 3, 9)), 4)
  empty <- J[, FALSE, drop = FALSE]
  zero <- matrix(0, 1, 1, dimnames = list("stat", "stat"))
  expect_identical(.deltaRateCov(empty, numeric(), numeric()), zero)
  expect_identical(.deltaRowCov(empty, numeric(), integer(), 0), zero)
})

test_that("scaled derivatives avoid squared exposure overflow", {
  J <- matrix(1e200, 1, 1)
  expect_equal(as.numeric(.deltaRateCov(J, 1e-200, 1)), 1)
  # A tiny known reference probability can be lost in 1 - sum(p).
  expect_equal(as.numeric(.deltaRowCov(matrix(1e10), 1, 1, 1, reference = 1e-20)), 1)
})
