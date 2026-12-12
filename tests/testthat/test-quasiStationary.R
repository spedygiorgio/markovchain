# Quasi-stationary distributions of discrete and continuous time absorbing chains.

test_that("discrete time: Perron eigenvector, conditional limit and Q-process", {
  P <- matrix(c(0.5, 0.3, 0.1, 0.1,
                0.2, 0.6, 0.1, 0.1,
                0, 0, 1, 0,
                0, 0, 0, 1), 4, byrow = TRUE)
  mc <- new("markovchain", states = c("a", "b", "x", "y"), transitionMatrix = P)
  q <- quasiStationary(mc)
  Tm <- P[1:2, 1:2]
  # u T = rho u
  expect_equal(as.numeric(q$distribution %*% Tm), q$survival * as.numeric(q$distribution))
  expect_equal(sum(q$distribution), 1)
  # closed form for 2 x 2: the largest eigenvalue
  tr <- sum(diag(Tm)); dt <- det(Tm)
  expect_equal(q$survival, (tr + sqrt(tr^2 - 4 * dt)) / 2)
  expect_equal(q$meanAbsorptionTime, 1 / (1 - q$survival))
  # conditional distribution given survival converges to the quasi-stationary one
  Pn <- diag(4)
  for (i in 1:200) Pn <- Pn %*% P
  cond <- Pn[1, 1:2] / sum(Pn[1, 1:2])
  expect_equal(unname(cond), unname(q$distribution), tolerance = 1e-10)
  # doubly limiting: P(X_n = j | T > n + m), n and m large
  Pm <- diag(4)
  for (i in 1:100) Pm <- Pm %*% P
  survive <- rowSums(Pm[1:2, 1:2])
  joint <- Pm[1, 1:2] * survive   # with n = m = 100, from state a
  expect_equal(unname(joint / sum(joint)), unname(q$qProcess), tolerance = 1e-8)
  # absorption from the quasi-stationary distribution: proportional to u R
  flow <- as.numeric(q$distribution %*% P[1:2, 3:4])
  expect_equal(unname(q$absorption), flow / sum(flow))
  expect_null(q$decayRate)
})

test_that("from the quasi-stationary distribution the time to absorption is geometric", {
  ruin <- gamblersRuin(6, 0.45)
  q <- quasiStationary(ruin)
  ph <- phaseType(ruin, initial = q$distribution)
  k <- 0:10
  expect_equal(pphasetype(k, ph), 1 - q$survival^k)
  expect_equal(mean(ph), q$meanAbsorptionTime)
})

test_that("continuous time: logistic SIS epidemic", {
  N <- 20
  k <- 0:(N - 1)
  sis <- birthDeathCTMC(lambda = 2 * k * (N - k) / N, mu = 1:N)
  q <- quasiStationary(sis)
  expect_equal(names(q$distribution), as.character(1:N))
  Q <- sis@generator
  # u Q_T = -theta u
  expect_equal(as.numeric(q$distribution %*% Q[-1, -1]), -q$decayRate * as.numeric(q$distribution))
  # the rate of extinction from quasi-stationarity is u_1 times the recovery rate of one infected
  expect_equal(q$decayRate, unname(q$distribution["1"]) * 1)
  expect_equal(q$absorption, c("0" = 1))
  # conditional limit, with the matrix exponential
  Pt <- probabilityatT(sis, 60)
  cond <- Pt["5", -1] / sum(Pt["5", -1])
  expect_equal(unname(cond), unname(q$distribution), tolerance = 1e-8)
  # exponential time to extinction from it
  ph <- phaseType(sis, initial = q$distribution)
  expect_equal(pphasetype(c(1, 50, 200), ph), pexp(c(1, 50, 200), q$decayRate), tolerance = 1e-10)
  expect_equal(q$meanAbsorptionTime, sum(q$distribution * meanAbsorptionTime(sis)))
  # a generator given by columns gives the same result
  sisCol <- new("ctmc", states = sis@states, byrow = FALSE, generator = t(Q))
  expect_equal(quasiStationary(sisCol), q)
})

test_that("quasiStationary() checks its input", {
  expect_error(quasiStationary(new("markovchain", states = c("a", "b"),
                                   transitionMatrix = matrix(c(0.5, 0.5, 0.5, 0.5), 2))),
               "no transient states")
  # two transient classes
  P <- matrix(c(0.5, 0, 0.5, 0, 0.5, 0.5, 0, 0, 1), 3, byrow = TRUE)
  expect_error(quasiStationary(new("markovchain", states = c("a", "b", "z"), transitionMatrix = P)),
               "single communicating class")
  expect_error(quasiStationary(matrix(1)), "markovchain or a ctmc")
})
