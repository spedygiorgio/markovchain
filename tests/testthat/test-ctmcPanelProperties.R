# Panel data of an illness-death chain: N subjects observed at irregular visits.
panelIllnessDeath <- function(N, seed) {
  Q <- matrix(c(-0.3, 0.2, 0.1,
                 0.1, -0.4, 0.3,
                 0,    0,   0), 3, byrow = TRUE,
              dimnames = list(c("healthy", "ill", "dead"), c("healthy", "ill", "dead")))
  set.seed(seed)
  panel <- do.call(rbind, lapply(seq_len(N), function(id) {
    t <- cumsum(c(0, runif(5, 0.5, 2)))
    s <- character(length(t))
    s[1] <- "healthy"
    for (k in seq_along(t)[-1]) {
      P <- expm::expm(Q * (t[k] - t[k - 1]))
      s[k] <- sample(colnames(Q), 1, prob = P[s[k - 1], ])
    }
    data.frame(subject = id, time = t, state = s)
  }))
  list(panel = panel, Q = Q)
}

test_that("the delta method for the mean absorption time of a two state chain is closed form", {
  # A -> D at rate q: the mean absorption time from A is 1 / q, so its
  # standard error is se(q) / q^2 (delta method with the derivative -1 / q^2).
  set.seed(3)
  q <- 0.4
  panel <- do.call(rbind, lapply(1:300, function(id) {
    t <- c(0, 1, 2, 3)
    dead <- rexp(1, q)
    data.frame(subject = id, time = t, state = ifelse(t < dead, "A", "D"))
  }))
  fit <- ctmcFitPanel(panel, states = c("A", "D"), allowed = rbind(c(FALSE, TRUE), c(FALSE, FALSE)))
  qhat <- fit$estimate@generator["A", "D"]
  res <- ctmcPanelProperties(fit)
  expect_s3_class(res, "ctmcPanelProperties")
  expect_equal(unname(res$estimate), 1 / qhat, tolerance = 1e-8)
  expect_equal(unname(res$se), unname(fit$se["A", "D"]) / qhat^2, tolerance = 1e-6)
  expect_equal(unname(res$ci[1, ]), unname(res$estimate + c(-1, 1) * qnorm(0.975) * res$se),
               tolerance = 1e-10)
  # the log transform gives the interval exp(log(x) +- z se / x)
  lg <- ctmcPanelProperties(fit, transform = "log")
  expect_equal(unname(lg$ci[1, ]),
               unname(exp(log(res$estimate) + c(-1, 1) * qnorm(0.975) * res$se / res$estimate)),
               tolerance = 1e-10)
})

test_that("the analytic and the numerical Jacobians agree and match a direct delta method", {
  d <- panelIllnessDeath(150, 5)
  fit <- ctmcFitPanel(d$panel, states = colnames(d$Q), allowed = d$Q > 0)
  ana <- ctmcPanelProperties(fit, "meanAbsorptionTime")
  num <- ctmcPanelProperties(fit, list(mat = function(C) meanAbsorptionTime(C)))
  expect_equal(unname(num$estimate), unname(ana$estimate), tolerance = 1e-10)
  expect_equal(unname(num$se), unname(ana$se), tolerance = 1e-5)
  # a direct computation: central differences in the free rates, fit$vcov
  free <- which(fit$allowed)
  Q <- fit$estimate@generator
  J <- sapply(seq_along(free), function(k) {
    h <- 1e-6
    up <- down <- Q
    up[free[k]] <- Q[free[k]] + h
    down[free[k]] <- Q[free[k]] - h
    for (G in c("up", "down")) {
      g <- get(G)
      diag(g) <- 0
      diag(g) <- -rowSums(g)
      assign(G, g)
    }
    f <- function(G) meanAbsorptionTime(new("ctmc", states = rownames(G), byrow = TRUE,
                                            generator = G))
    (f(up) - f(down)) / (2 * h)
  })
  expect_equal(unname(sqrt(diag(J %*% fit$vcov %*% t(J)))), unname(ana$se), tolerance = 1e-5)
  expect_equal(unname(ana$vcov), unname(J %*% fit$vcov %*% t(J)), tolerance = 1e-5)
})

test_that("the mean absorption times and their intervals agree with msm on the cav data", {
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
  res <- ctmcPanelProperties(fit)
  expect_equal(unname(res$estimate), unname(msm::efpt.msm(m, tostate = 4, ci = "none")[1:3]),
               tolerance = 1e-3)
  expect_true(all(res$se > 0 & is.finite(res$se)))
  expect_true(all(res$ci[, 1] < res$estimate & res$estimate < res$ci[, 2]))
})

test_that("the bootstrap over subjects is reproducible and close to the delta method", {
  d <- panelIllnessDeath(150, 5)
  fit <- ctmcFitPanel(d$panel, states = colnames(d$Q), allowed = d$Q > 0)
  set.seed(77)
  before <- .Random.seed
  b1 <- ctmcPanelProperties(fit, "meanAbsorptionTime", method = "bootstrap", data = d$panel,
                            nboot = 40, seed = 9)
  expect_identical(.Random.seed, before)   # the caller's random stream is untouched
  b2 <- ctmcPanelProperties(fit, "meanAbsorptionTime", method = "bootstrap", data = d$panel,
                            nboot = 40, seed = 9)
  expect_identical(b1$replicates, b2$replicates)
  expect_identical(b1$method, "bootstrap")
  expect_equal(dim(b1$replicates), c(40L, 2L))
  expect_equal(unname(b1$failures), c(0, 0))
  del <- ctmcPanelProperties(fit, "meanAbsorptionTime")
  expect_equal(unname(b1$estimate), unname(del$estimate))
  ratio <- unname(b1$se / del$se)
  expect_true(all(ratio > 0.5 & ratio < 2))
  expect_equal(unname(b1$ci[, 1]),
               unname(apply(b1$replicates, 2, quantile, probs = 0.025, names = FALSE)))
  expect_output(print(b1), "Bootstrap")
  expect_output(print(del), "Delta method")
})

test_that("a bootstrap with deathExact refits with the same option", {
  d <- panelIllnessDeath(80, 11)
  fit <- ctmcFitPanel(d$panel, states = colnames(d$Q), allowed = d$Q > 0, deathExact = TRUE)
  b <- ctmcPanelProperties(fit, method = "bootstrap", data = d$panel, nboot = 5, seed = 1)
  expect_equal(nrow(b$replicates), 5L)
  expect_true(all(is.finite(b$replicates)))
})

test_that("rates on the boundary are held fixed with a warning, and bad input is refused", {
  d <- panelIllnessDeath(100, 2)
  fit <- ctmcFitPanel(d$panel, states = colnames(d$Q), allowed = d$Q > 0)
  fit2 <- fit
  fit2$vcov[1, ] <- NA
  fit2$vcov[, 1] <- NA
  expect_warning(res <- ctmcPanelProperties(fit2), "boundary")
  expect_true(all(res$se <= ctmcPanelProperties(fit)$se + 1e-12))
  expect_error(ctmcPanelProperties(list()), "ctmcFitPanel")
  expect_error(ctmcPanelProperties(fit, method = "bootstrap"), "data")
  expect_error(ctmcPanelProperties(fit, method = "bootstrap", data = d$panel, nboot = 1), "nboot")
  expect_error(ctmcPanelProperties(fit, level = 1.2), "level")
  expect_error(ctmcPanelProperties(fit, "nonsense"), "unknown statistics")
  nose <- ctmcFitPanel(d$panel, states = colnames(d$Q), allowed = d$Q > 0, se = FALSE)
  expect_error(ctmcPanelProperties(nose), "covariance")
})
