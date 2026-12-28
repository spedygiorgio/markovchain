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

test_that("a state left without exits by the estimate is not taken as one more death", {
  st <- c("well", "ill", "dead")
  allowed <- matrix(FALSE, 3, 3, dimnames = list(st, st))
  allowed[1, 2] <- allowed[2, 3] <- TRUE
  # only patient 4 is seen to die: without that patient nobody leaves "ill"
  path <- function(id, state) data.frame(subject = id, time = 0:2, state = state)
  d <- rbind(path(1, c("well", "ill", "ill")), path(2, c("well", "ill", "ill")),
             path(3, c("well", "well", "well")), path(4, c("well", "ill", "dead")),
             path(5, c("well", "well", "ill")))
  statistics <- list(life = function(x) meanAbsorptionTime(x)[["well"]],
                     p1 = function(x) probabilityatT(x, 1)["well", "well"])
  chain <- new("ctmc", states = st, byrow = TRUE,
               generator = matrix(c(-1, 1, 0, 0, 0, 0, 0, 0, 0), 3, byrow = TRUE,
                                  dimnames = list(st, st)))
  expect_identical(.closedByEstimate(chain@generator, allowed, c(5, 5, 5)), "ill")
  value <- vapply(statistics, function(f) f(chain), 0)
  expect_equal(value[["life"]], 1)            # the time to ill or dead
  expect_identical(unname(.jumpsAtZero(chain, allowed, "ill", value, statistics, c(life = 1L, p1 = 1L))),
                   c(TRUE, FALSE))

  fit <- ctmcFitPanel(d, states = st, allowed = allowed)
  expect_warning(b <- ctmcPanelProperties(fit, statistics, method = "bootstrap", data = d,
                                          nboot = 60, seed = 1), "estimated at zero")
  expect_gt(b$closed, 0)
  expect_true(anyNA(b$replicates[, "life"]))
  # the probability is defined whatever the exits of that state are
  expect_lt(sum(is.na(b$replicates[, "p1"])), sum(is.na(b$replicates[, "life"])))

  # without patient 4 the fit itself says so, and so do its properties
  expect_silent(ctmcFitPanel(d, states = st, allowed = allowed))
  expect_warning(noDeath <- ctmcFitPanel(d[d$subject != 4, ], states = st, allowed = allowed),
                 "leaving ill was estimated at zero")
  expect_identical(absorbingStates(noDeath$estimate), c("ill", "dead"))
  expect_equal(absorptionProbabilities(noDeath$estimate)["well", "dead"], 0)
  warned <- capture_warnings(p <- ctmcPanelProperties(noDeath))
  expect_match(warned, "one more absorbing state", all = FALSE)
})

test_that("a state whose exit rate stops just above zero counts as left without exits", {
  st <- c("a", "b", "c", "d")
  allowed <- matrix(FALSE, 4, 4, dimnames = list(st, st))
  allowed[cbind(c(1, 1, 2, 2, 3), c(2, 4, 1, 3, 2))] <- TRUE
  # nobody is seen leaving c, but an exit and a return between two visits are possible,
  # so the EM algorithm only gets close to zero
  seen <- c("aabaab", "abbccc", "aaad", "abaabb", "bbcccc", "aabad", "abbbcc", "baaaab",
            "aabbab", "abad", "bbabcc", "aaabba", "abccccc", "babaad", "aabbbc")
  d <- data.frame(subject = rep(seq_along(seen), nchar(seen)), time = sequence(nchar(seen)),
                  state = unlist(strsplit(seen, "")))
  expect_warning(fit <- ctmcFitPanel(d, states = st, allowed = allowed),
                 "leaving c was estimated at zero up to the tolerance")
  expect_identical(fit$closed, "c")
  exit <- -diag(fit$estimate@generator)[["c"]]
  expect_gt(exit, 0)
  statistics <- list(life = function(x) meanAbsorptionTime(x)[["a"]],
                     p1 = function(x) probabilityatT(x, 1)["a", "a"])
  warned <- capture_warnings(b <- ctmcPanelProperties(fit, statistics, method = "bootstrap",
                                                      data = d, nboot = 30, seed = 1))
  expect_match(warned, "The value left is arbitrary, and so are: life", all = FALSE)
  expect_match(warned, "in [0-9]+ of 30 refits", all = FALSE)
  expect_gt(b$closed, 0)
  # no interval made of arbitrary values, and the other statistic keeps its own
  expect_true(all(is.na(b$ci["life", ])))
  expect_true(is.na(b$se[["life"]]))
  expect_true(b$ci["p1", 1] < b$estimate[["p1"]] && b$estimate[["p1"]] < b$ci["p1", 2])
})

test_that("a slow rate with observed exits is not taken as zero", {
  Q <- matrix(c(-10, 10, 1e-5, -1e-5), 2, byrow = TRUE, dimnames = list(c("a", "b"), c("a", "b")))
  allowed <- Q > 0
  expect_identical(.closedByEstimate(Q, allowed, c(10, 1e5)), character(0))   # one exit
  expect_identical(.closedByEstimate(Q, allowed, c(10, 10)), "b")             # no evidence of any
  # hardly ever visited, but its rate is not small
  expect_identical(.closedByEstimate(Q, allowed, c(1e-9, 1e5)), character(0))
})

test_that("the estimates and the intervals do not depend on the unit of time", {
  d <- panelIllnessDeath(80, 11)
  fit <- ctmcFitPanel(d$panel, states = colnames(d$Q), allowed = d$Q > 0, deathExact = TRUE)
  days <- d$panel
  days$time <- days$time * 365
  fitDays <- ctmcFitPanel(days, states = colnames(d$Q), allowed = d$Q > 0, deathExact = TRUE)
  expect_equal(coef(fitDays) * 365, coef(fit), tolerance = 1e-3)
  # the density of each exact time of death is per unit of time
  deaths <- length(unique(d$panel$subject[d$panel$state == "dead"]))
  expect_equal(as.numeric(logLik(fitDays)) + deaths * log(365), as.numeric(logLik(fit)), tolerance = 1e-6)
  a <- ctmcPanelProperties(fit)
  b <- ctmcPanelProperties(fitDays)
  expect_equal(b$estimate / 365, a$estimate, tolerance = 1e-3)
  expect_equal(b$ci / 365, a$ci, tolerance = 1e-3)
})

test_that("the bootstrap can move a rate that was estimated at zero", {
  st <- c("well", "ill", "dead")
  allowed <- matrix(FALSE, 3, 3, dimnames = list(st, st))
  allowed[1, 2:3] <- allowed[2, 3] <- TRUE
  zero <- new("ctmc", states = st, byrow = TRUE,
              generator = matrix(c(-0.5, 0.5, 0, 0, -0.4, 0.4, 0, 0, 0), 3, byrow = TRUE,
                                 dimnames = list(st, st)))
  # deaths straight from well, which that generator makes unlikely
  d <- data.frame(subject = rep(1:20, each = 2), time = rep(c(0, 0.1), 20),
                  state = c(rbind("well", rep(c("dead", "well", "ill", "well"), 5))))
  start <- .awayFromZero(zero, allowed)
  expect_true(all(start[allowed] > 0))
  expect_equal(unname(rowSums(start)), c(0, 0, 0))
  best <- ctmcFitPanel(d, states = st, allowed = allowed, se = FALSE)
  moved <- ctmcFitPanel(d, states = st, allowed = allowed, init = start, se = FALSE)
  expect_equal(as.numeric(logLik(moved)), as.numeric(logLik(best)), tolerance = 1e-6)
  expect_gt(coef(moved)[["well->dead"]], 1)
})

test_that("the refits of the bootstrap do not stop below the maximum near a rate at zero", {
  # 30 simulated patients seen every two years (1 well, 2 mild, 3 severe, 4 dead),
  # with exact times of death. Some rate is estimated at zero. Refits that started
  # from that estimate missed the second probability by up to 0.12.
  seen <- c("111111", "111111", "121111", "14", "14", "11114", "124", "134", "14",
            "133221", "112223", "111111", "111111", "112211", "111111", "111112",
            "13334", "111111", "123333", "111111", "111132", "111111", "111111",
            "111223", "111134", "1114", "112111", "111111", "14", "1114")
  death <- c(0.76, 0.28, 7.42, 3.84, 2.61, 0.15, 7.41, 8.17, 5.32, 1.63, 5.5)
  st <- as.character(1:4)
  allowed <- matrix(FALSE, 4, 4, dimnames = list(st, st))
  allowed[cbind(c(1, 1, 2, 2, 2, 3, 3), c(2, 4, 1, 3, 4, 2, 4))] <- TRUE
  dead <- endsWith(seen, "4")
  time <- lapply(nchar(seen), function(n) 2 * (seq_len(n) - 1))
  time[dead] <- Map(function(t, last) c(t[-length(t)], last), time[dead], death)
  d <- data.frame(subject = rep(seq_along(seen), nchar(seen)), time = unlist(time),
                  state = unlist(strsplit(seen, "")))
  fit <- ctmcFitPanel(d, states = st, allowed = allowed, deathExact = "4")
  expect_true(anyNA(diag(vcov(fit))))
  dies <- list(well = function(x) probabilityatT(x, 5)["1", "4"],
               mild = function(x) probabilityatT(x, 5)["2", "4"])
  b <- suppressWarnings(ctmcPanelProperties(fit, dies, method = "bootstrap", data = d, nboot = 10, seed = 1))
  # the same samples, each fitted from the default start and to a finer tolerance
  set.seed(1)
  paths <- split(d, d$subject)
  direct <- t(vapply(1:10, function(i) {
    sample <- paths[sample.int(30, 30, replace = TRUE)]
    again <- do.call(rbind, Map(function(p, id) { p$subject <- id; p }, sample, 1:30))
    f <- suppressWarnings(ctmcFitPanel(again, states = st, allowed = allowed, deathExact = "4", tol = 1e-10, se = FALSE))
    vapply(dies, function(g) g(f$estimate), 0)
  }, c(well = 0, mild = 0)))
  expect_lt(max(abs(b$replicates - direct)), 0.005)
})
