# Panel data simulated from a generator: N subjects, each observed at the
# given times (the same for all, or drawn per subject), starting in `start`.
simulatePanel <- function(Q, N, times, start = rownames(Q)[1]) {
  states <- rownames(Q)
  do.call(rbind, lapply(seq_len(N), function(id) {
    t <- if (is.function(times)) times() else times
    s <- character(length(t))
    s[1] <- start
    for (k in seq_along(t)[-1]) {
      P <- expm::expm(Q * (t[k] - t[k - 1]))
      s[k] <- sample(states, 1, prob = P[s[k - 1], ])
    }
    data.frame(subject = id, time = t, state = s)
  }))
}

test_that("equally spaced panels give the matrix logarithm of the empirical transition matrix", {
  # With every interval of the same length d, P(d) = exp(Q d) is a one-to-one
  # function of Q (when the logarithm is a generator), so by invariance the
  # maximum likelihood estimate is Q = log(P^) / d, with P^ the empirical
  # transition matrix of the observed pairs.
  set.seed(10)
  Q <- matrix(c(-0.6, 0.4, 0.2,
                0.3, -0.5, 0.2,
                0.1, 0.4, -0.5), 3, byrow = TRUE,
              dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  d <- 0.5
  panel <- simulatePanel(Q, 400, seq(0, 4, by = d))
  fit <- ctmcFitPanel(panel, se = FALSE)
  pairs <- do.call(rbind, lapply(split(panel$state, panel$subject), function(s) {
    cbind(s[-length(s)], s[-1])
  }))
  N <- table(factor(pairs[, 1], levels = rownames(Q)), factor(pairs[, 2], levels = rownames(Q)))
  Phat <- unclass(N) / rowSums(N)
  closed <- expm::logm(Phat) / d
  expect_true(all(closed[row(closed) != col(closed)] > 0))   # a valid generator
  expect_true(fit$converged)
  expect_equal(unname(fit$estimate@generator), unname(closed), tolerance = 1e-6)
  # the log likelihood is that of the multinomial rows at P^
  expect_equal(fit$logLik, sum(N[N > 0] * log(Phat[N > 0])), tolerance = 1e-9)
})

test_that("the estimate is a maximum of the panel likelihood", {
  set.seed(11)
  Q <- matrix(c(-1, 0.7, 0.3, 0.4, -0.9, 0.5, 0.2, 0.6, -0.8), 3, byrow = TRUE,
              dimnames = list(c("A", "B", "C"), c("A", "B", "C")))
  panel <- simulatePanel(Q, 120, function() cumsum(c(0, stats::runif(6, 0.3, 2))))
  fit <- ctmcFitPanel(panel)
  G <- fit$estimate@generator
  ll <- function(G) markovchain:::.ctmcPanelLogLikRcpp(unname(G), fit$intervals$lengths,
                                                        fit$intervals$counts, fit$intervals$exact)
  expect_equal(ll(G), fit$logLik)
  # the numerical gradient vanishes at the estimate (relative to its scale)
  for (k in which(row(G) != col(G))) {
    h <- 1e-5 * G[k]
    up <- dn <- G
    up[k] <- G[k] + h
    dn[k] <- G[k] - h
    diag(up) <- diag(dn) <- 0
    diag(up) <- -rowSums(up)
    diag(dn) <- -rowSums(dn)
    expect_lt(abs(ll(up) - ll(dn)) / (2 * h) * G[k], 1e-3)
  }
  expect_s3_class(logLik(fit), "logLik")
  expect_equal(attr(logLik(fit), "df"), 6)
  expect_equal(AIC(fit), -2 * fit$logLik + 12)
  expect_equal(names(coef(fit))[1], "B->A")
  expect_equal(dim(vcov(fit)), c(6, 6))
  expect_true(all(is.na(diag(fit$se))))
})

test_that("ctmcFitPanel agrees with msm", {
  skip_if_not_installed("msm")
  set.seed(12)
  Q <- matrix(c(-0.3, 0.2, 0.1,
                0.1, -0.4, 0.3,
                0, 0, 0), 3, byrow = TRUE,
              dimnames = list(c("H", "I", "D"), c("H", "I", "D")))
  panel <- simulatePanel(Q, 200, function() cumsum(c(0, stats::runif(5, 0.3, 2))))
  fit <- ctmcFitPanel(panel, states = rownames(Q), allowed = Q > 0)
  panel$code <- match(panel$state, rownames(Q))
  m <- suppressWarnings(msm::msm(code ~ time, subject = subject, data = panel,
                                 qmatrix = (Q > 0) * 0.1,
                                 control = list(fnscale = 1000, reltol = 1e-12, maxit = 10000)))
  qm <- msm::qmatrix.msm(m, ci = "delta")
  free <- which(Q > 0)
  expect_equal(fit$logLik, -m$minus2loglik / 2, tolerance = 1e-8)
  expect_equal(unname(fit$estimate@generator[free]), unname(qm$estimates[free]), tolerance = 1e-3)
  expect_equal(unname(fit$se[free]), unname(qm$SE[free]), tolerance = 1e-3)
  # the absorbing state keeps a zero row
  expect_true(all(fit$estimate@generator["D", ] == 0))
})

test_that("input layouts, ordering and errors", {
  set.seed(13)
  Q <- matrix(c(-1, 1, 2, -2), 2, byrow = TRUE, dimnames = list(c("x", "y"), c("x", "y")))
  panel <- simulatePanel(Q, 30, function() cumsum(c(0, stats::runif(4, 0.2, 1))))
  fit <- ctmcFitPanel(panel, se = FALSE)
  # shuffled rows and the list layout give the same fit
  shuffled <- panel[sample(nrow(panel)), ]
  expect_equal(ctmcFitPanel(shuffled, se = FALSE)$estimate@generator, fit$estimate@generator)
  lst <- lapply(split(panel, panel$subject), function(p) list(p$state, p$time))
  expect_equal(ctmcFitPanel(lst, se = FALSE)$estimate@generator, fit$estimate@generator)
  # other column names
  names(panel) <- c("id", "t", "s")
  expect_equal(ctmcFitPanel(panel, subject = "id", time = "t", state = "s", se = FALSE)$logLik,
               fit$logLik)
  # an extra state never observed, declared absorbing
  allowed <- matrix(c(FALSE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE), 3, byrow = TRUE)
  fit3 <- ctmcFitPanel(lst, states = c("x", "y", "z"), allowed = allowed, se = FALSE)
  expect_true(all(fit3$estimate@generator["z", ] == 0))
  expect_true(all(fit3$estimate@generator[, "z"] >= 0))
  expect_error(ctmcFitPanel(list(list(c("x", "y"), c(0, 0)))), "same time")
  expect_error(ctmcFitPanel(list(list("x", 0), list("y", 1))), "single observation")
  expect_error(ctmcFitPanel(lst, allowed = matrix(c(FALSE, TRUE, FALSE, FALSE), 2)),
               "impossible")
  expect_error(ctmcFitPanel(data.frame(a = 1)), "no column")
  expect_error(ctmcFitPanel(lst, states = "x"), "every observed state")
})

test_that("exact death times agree with msm's deathexact on the cav data", {
  skip_if_not_installed("msm")
  cav <- msm::cav
  Q0 <- rbind(c(0, 0.25, 0, 0.25), c(0.166, 0, 0.166, 0.166),
              c(0, 0.25, 0, 0.25), c(0, 0, 0, 0))
  states <- c("1", "2", "3", "4")
  allowed <- Q0 > 0
  dimnames(allowed) <- list(states, states)
  fit <- ctmcFitPanel(cav, subject = "PTNUM", time = "years", state = "state",
                      states = states, allowed = allowed, deathExact = "4")
  m <- msm::msm(state ~ years, subject = PTNUM, data = cav, qmatrix = Q0, deathexact = 4,
                control = list(fnscale = 4000, reltol = 1e-12, maxit = 10000))
  qm <- msm::qmatrix.msm(m, ci = "delta")
  free <- which(allowed)
  expect_true(fit$converged)
  expect_identical(fit$deathExact, "4")
  expect_equal(fit$logLik, -m$minus2loglik / 2, tolerance = 1e-8)
  expect_equal(unname(fit$estimate@generator[free]), unname(qm$estimates[free]), tolerance = 1e-3)
  expect_equal(unname(fit$se[free]), unname(qm$SE[free]), tolerance = 1e-3)
  # TRUE selects the absorbing states, here the same state 4
  fitTrue <- ctmcFitPanel(cav, subject = "PTNUM", time = "years", state = "state",
                          states = states, allowed = allowed, deathExact = TRUE, se = FALSE)
  expect_equal(fitTrue$logLik, fit$logLik)
  # without the option the fit is the ordinary panel fit, as msm without deathexact
  fit0 <- ctmcFitPanel(cav, subject = "PTNUM", time = "years", state = "state",
                       states = states, allowed = allowed, se = FALSE)
  m0 <- msm::msm(state ~ years, subject = PTNUM, data = cav, qmatrix = Q0,
                 control = list(fnscale = 4000, reltol = 1e-12, maxit = 10000))
  expect_equal(fit0$logLik, -m0$minus2loglik / 2, tolerance = 1e-8)
  expect_true(all(fit0$intervals$exact == 0))
  expect_length(fit0$deathExact, 0)
})

test_that("exact death times: likelihood and EM fixed point", {
  set.seed(14)
  Q <- matrix(c(-0.5, 0.3, 0.2,
                0.2, -0.6, 0.4,
                0, 0, 0), 3, byrow = TRUE,
              dimnames = list(c("H", "I", "D"), c("H", "I", "D")))
  panel <- simulatePanel(Q, 150, function() cumsum(c(0, stats::runif(5, 0.3, 2))))
  # move the first visit in D back by a random amount, as if the time of
  # death were recorded
  first <- panel$state == "D" & !duplicated(panel[c("subject", "state")])
  panel$time[first] <- panel$time[first] - stats::runif(sum(first), 0, 0.25)
  fit <- ctmcFitPanel(panel, states = rownames(Q), allowed = Q > 0, deathExact = "D")
  G <- fit$estimate@generator
  # the log likelihood, computed directly: P(d)[a, b] for the panel
  # intervals, sum over k != D of P(d)[a, k] q[k, D] for the deaths
  direct <- function(G) {
    sum(unlist(lapply(split(panel, panel$subject), function(p) {
      vapply(seq_len(nrow(p) - 1L), function(r) {
        a <- p$state[r]
        b <- p$state[r + 1L]
        P <- expm::expm(G * (p$time[r + 1L] - p$time[r]))
        if (b == "D" && a != "D") log(sum(P[a, c("H", "I")] * G[c("H", "I"), "D"]))
        else log(P[a, b])
      }, numeric(1))
    })))
  }
  expect_equal(fit$logLik, direct(G), tolerance = 1e-8)
  expect_equal(sum(fit$intervals$exact), sum(first))
  # the numerical gradient vanishes at the estimate
  ll <- function(G) markovchain:::.ctmcPanelLogLikRcpp(unname(G), fit$intervals$lengths,
                                                        fit$intervals$counts, fit$intervals$exact)
  for (k in which(Q > 0)) {
    h <- 1e-5 * G[k]
    up <- dn <- G
    up[k] <- G[k] + h
    dn[k] <- G[k] - h
    diag(up) <- diag(dn) <- 0
    diag(up) <- -rowSums(up)
    diag(dn) <- -rowSums(dn)
    expect_lt(abs(ll(up) - ll(dn)) / (2 * h) * G[k], 1e-3)
  }
  expect_output(print(fit), "Exact times of entry into: D")
  # errors
  expect_error(ctmcFitPanel(panel, deathExact = TRUE), "no state is absorbing")
  expect_error(ctmcFitPanel(panel, states = rownames(Q), allowed = Q > 0, deathExact = "I"),
               "must be absorbing")
  expect_error(ctmcFitPanel(panel, states = rownames(Q), allowed = Q > 0, deathExact = "Z"),
               "unknown state")
  expect_error(ctmcFitPanel(panel, states = rownames(Q), allowed = Q > 0, deathExact = 3),
               "character vector")
})
