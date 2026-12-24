# The covariance matrix of the rates needs a positive definite observed
# information at a maximum, and refits that did not converge are not estimates.

states <- c("healthy", "ill", "dead")
Q <- matrix(c(-0.3, 0.2, 0.1,
               0.1, -0.4, 0.3,
               0,    0,   0), 3, byrow = TRUE, dimnames = list(states, states))
panel <- function(n, seed) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n), function(id) {
    times <- cumsum(c(0, runif(5, 0.5, 2)))
    state <- character(6)
    state[1] <- "healthy"
    for (k in 2:6) {
      P <- expm::expm(Q * (times[k] - times[k - 1]))
      state[k] <- sample(states, 1, prob = pmax(P[state[k - 1], ], 0))
    }
    data.frame(subject = id, time = times, state = state)
  }))
}
inverse <- markovchain:::.inverseInformation

test_that("an indefinite information matrix is refused although its inverse has a positive diagonal", {
  V <- matrix(c(1, 2, 2, 1), 2)              # eigenvalues 3 and -1
  info <- solve(V)
  expect_true(all(diag(solve(info)) > 0))
  r <- inverse(info)
  expect_null(r$inverse)
  expect_match(r$problem, "not positive definite")
})

test_that("rounding error is told apart from an indefinite matrix", {
  A <- crossprod(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 1), 3))
  expect_equal(inverse(A)$inverse, solve(A), tolerance = 1e-12)
  skewed <- A
  skewed[1, 2] <- skewed[1, 2] + 1e-13       # asymmetry of rounding size
  expect_equal(inverse(skewed)$inverse, solve(A), tolerance = 1e-10)
  nearlySingular <- diag(c(1, -1e-9))
  expect_match(inverse(nearlySingular, noise = 1e-8)$problem, "singular")
  expect_match(inverse(nearlySingular, noise = 0)$problem, "not positive definite")
  expect_match(inverse(matrix(1, 2, 2))$problem, "singular")
  expect_match(inverse(diag(c(1, NA)))$problem, "not finite")
})

test_that("the covariance matrix of a regular fit is positive definite", {
  d <- panel(150, 1)
  V <- vcov(ctmcFitPanel(d, states = states, allowed = Q > 0))
  expect_true(isSymmetric(V))
  expect_true(all(eigen(V, symmetric = TRUE)$values > 0))
})

test_that("a fit that did not converge gives no standard errors and no delta method", {
  d <- panel(80, 2)
  w <- capture_warnings(fit <- ctmcFitPanel(d, states = states, allowed = Q > 0, maxIter = 2))
  expect_match(w, "did not converge", all = FALSE)
  expect_match(w, "no standard errors", all = FALSE)
  expect_true(all(is.na(fit$vcov)))
  expect_error(ctmcPanelProperties(fit), "not available")
})

test_that("refits that do not converge do not enter the bootstrap", {
  d <- panel(80, 3)
  fit <- ctmcFitPanel(d, states = states, allowed = Q > 0)
  b <- ctmcPanelProperties(fit, method = "bootstrap", data = d, nboot = 20, seed = 1)
  expect_identical(b$unconverged, 0L)
  # enough iterations for some of the samples only
  probe <- fit
  for (m in c(5, 8, 12, 17, 25, 35, 50, 70, 100)) {
    probe$args$maxIter <- m
    r <- tryCatch(suppressWarnings(ctmcPanelProperties(probe, method = "bootstrap", data = d,
                                                       nboot = 20, seed = 1)),
                  error = function(e) NULL)
    if (!is.null(r) && r$unconverged > 1 && r$unconverged < 18) break
  }
  expect_true(!is.null(r) && r$unconverged > 1 && r$unconverged < 18)
  omitted <- is.na(r$replicates[, 1])
  expect_identical(sum(omitted), r$unconverged)
  expect_equal(r$replicates[!omitted, ], b$replicates[!omitted, ])
  expect_equal(unname(r$ci[1, ]),
               unname(quantile(b$replicates[!omitted, 1], c(0.025, 0.975))))
  expect_warning(ctmcPanelProperties(probe, method = "bootstrap", data = d, nboot = 20, seed = 1),
                 "did not converge")
  probe$args$maxIter <- 1
  expect_error(ctmcPanelProperties(probe, method = "bootstrap", data = d, nboot = 5, seed = 1),
               "fewer than two")
})

test_that("with one of seven rates on the boundary the other six keep their errors", {
  st <- c("well", "mild", "severe", "dead")
  G <- matrix(c(-0.17, 0.13, 0,     0.04,
                 0.23, -0.61, 0.34, 0.04,
                 0,     0.13, -0.44, 0.31,
                 0,     0,     0,    0), 4, byrow = TRUE, dimnames = list(st, st))
  chain <- new("ctmc", states = st, byrow = TRUE, generator = G)
  # visits every two years during ten years, deaths recorded exactly
  set.seed(105)
  d <- do.call(rbind, lapply(1:100, function(id) {
    path <- rctmc(n = Inf, ctmc = chain, initDist = c(1, 0, 0, 0), T = 10)
    s <- as.character(path[[1]])
    entry <- as.numeric(path[[2]])
    death <- if ("dead" %in% s) entry[match("dead", s)] else Inf
    visits <- seq(0, 10, by = 2)
    visits <- visits[visits < death]
    state <- s[findInterval(visits, entry)]
    if (death <= 10) {
      visits <- c(visits, death)
      state <- c(state, "dead")
    }
    data.frame(subject = id, time = visits, state = state)
  }))
  fit <- ctmcFitPanel(d, states = st, allowed = G > 0, deathExact = "dead")
  rates <- coef(fit)
  zero <- names(rates) == "mild->dead"
  # small, but not below 1e-8 times the largest rate
  expect_true(rates[zero] < 1e-6 * max(rates) && rates[zero] > 1e-8 * max(rates))
  V <- vcov(fit)
  expect_true(all(is.na(V[zero, ])) && all(is.na(V[, zero])))
  inner <- V[!zero, !zero]
  expect_true(all(eigen(inner, symmetric = TRUE)$values > 0))
  # inverse of the information of the six rates, with the seventh held at zero
  cells <- which(G > 0)
  logLikAt <- function(x) {
    A <- matrix(0, 4, 4)
    A[cells[!zero]] <- x
    diag(A) <- -rowSums(A)
    markovchain:::.ctmcPanelLogLikRcpp(A, fit$intervals$lengths, fit$intervals$counts,
                                       fit$intervals$exact)
  }
  H <- optimHess(rates[!zero], logLikAt, control = list(ndeps = rep(1e-4, 6)))
  expect_equal(unname(inner), unname(solve(-H)), tolerance = 1e-3)
  expect_warning(p <- ctmcPanelProperties(fit), "mild->dead.*held fixed")
  expect_true(all(is.finite(p$ci)))
})
