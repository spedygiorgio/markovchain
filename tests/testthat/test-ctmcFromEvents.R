# ctmcFromEvents(): generators of multidimensional CTMCs from events

test_that("a one-dimensional queue gives the birth-death generator", {
  K <- 5
  ch <- ctmcFromEvents(data.frame(n = 0:K), list(
    arrival = list(change = 1, rate = function(s) if (s[["n"]] < K) 2 else 0),
    service = list(change = -1, rate = function(s) 3 * min(s[["n"]], 2))))
  Q <- matrix(0, K + 1, K + 1)
  for (i in 0:K) {
    if (i < K) Q[i + 1, i + 2] <- 2
    if (i > 0) Q[i + 1, i] <- 3 * min(i, 2)
  }
  diag(Q) <- -rowSums(Q)
  expect_equal(unname(ch@generator), Q)
  expect_equal(ch@states, as.character(0:K))
  expect_true(ch@byrow)
})

test_that("the Recreovia exam model matches its generator written cell by cell", {
  # Dancers (i) and resting people (j) in a zone of capacity N; arrivals at
  # rate lambda a minute, each dancer leaves at mu per hour and gets tired at
  # gamma a minute, a rest lasts beta minutes on average and is followed by
  # dancing again or leaving with probability 1/2 (Modelos Probabilisticos,
  # Universidad de los Andes, 2019).
  N <- 6; lambda <- 1.5; mu <- 12; gamma <- 0.1; beta <- 8
  space <- subset(expand.grid(i = 0:N, j = 0:N), i + j <= N)
  ch <- ctmcFromEvents(space, list(
    arrive = list(change = c(i = 1, j = 0), rate = function(s) if (sum(s) < N) lambda else 0),
    leave  = list(change = c(i = -1, j = 0), rate = function(s) mu / 60 * s[["i"]]),
    tired  = list(change = c(i = -1, j = 1), rate = function(s) gamma * s[["i"]]),
    back   = list(change = c(i = 1, j = -1), rate = function(s) s[["j"]] / (2 * beta)),
    home   = list(change = c(i = 0, j = -1), rate = function(s) s[["j"]] / (2 * beta))))
  key <- paste(space$i, space$j, sep = ",")
  Q <- matrix(0, nrow(space), nrow(space), dimnames = list(key, key))
  for (a in seq_len(nrow(space))) for (b in seq_len(nrow(space))) {
    i <- space$i[a]; j <- space$j[a]; k <- space$i[b]; l <- space$j[b]
    if (k == i + 1 && l == j && i + j < N) Q[a, b] <- lambda
    if (k == i - 1 && l == j && i > 0) Q[a, b] <- mu / 60 * i
    if (k == i && l == j - 1 && j > 0) Q[a, b] <- j / (2 * beta)
    if (k == i + 1 && l == j - 1 && j > 0) Q[a, b] <- j / (2 * beta)
    if (k == i - 1 && l == j + 1 && i > 0) Q[a, b] <- gamma * i
  }
  diag(Q) <- -rowSums(Q)
  expect_equal(ch@generator, Q)
  expect_equal(nrow(Q), (N + 1) * (N + 2) / 2)
  # mean occupation at 9:00 starting empty at 8:00, as in part (b)
  alpha <- as.numeric(ch@states == "0,0")
  occ <- sum((alpha %*% probabilityatT(ch, 60, useRCpp = FALSE)) * (space$i + space$j))
  expect_true(occ > 0 && occ < N)
})

test_that("state-dependent changes and truncation: the airport exam model", {
  # Bags under inspection (x) and waiting for transport (y); passengers
  # arrive at rate lambda with a bags with probability p[a]; inspection at
  # rate gamma, a fraction q of the bags is discarded; a vehicle arrives at
  # rate mu and takes min(y, m) bags. The infinite space is truncated.
  lambda <- 2; p <- c(0.5, 0.3, 0.2); gamma <- 4; q <- 0.1; mu <- 1; m <- 3; L <- 8
  space <- expand.grid(x = 0:L, y = 0:L)
  events <- list(
    inspectedOk = list(change = c(-1, 1), rate = function(s) if (s[["x"]] > 0) gamma * (1 - q) else 0),
    discarded   = list(change = c(-1, 0), rate = function(s) if (s[["x"]] > 0) gamma * q else 0),
    vehicle     = list(change = function(s) c(0, -min(s[["y"]], m)), rate = mu))
  for (a in 1:3) {
    events[[paste0("arrival", a)]] <- local({
      aa <- a
      list(change = c(aa, 0), rate = lambda * p[aa])
    })
  }
  expect_error(ctmcFromEvents(space, events), "not in space")
  ch <- ctmcFromEvents(space, events, outside = "drop")
  key <- function(x, y) paste(x, y, sep = ",")
  Q <- ch@generator
  expect_equal(Q[key(2, 5), key(4, 5)], lambda * p[2])
  expect_equal(Q[key(2, 5), key(1, 6)], gamma * (1 - q))
  expect_equal(Q[key(2, 5), key(1, 5)], gamma * q)
  expect_equal(Q[key(2, 5), key(2, 2)], mu)
  expect_equal(Q[key(2, 2), key(2, 0)], mu)
  # a vehicle at an empty platform changes nothing; arrivals beyond L are blocked
  expect_equal(-Q[key(0, 0), key(0, 0)], lambda)
  expect_equal(-Q[key(L, 0), key(L, 0)], gamma)
  expect_equal(-Q[key(L - 1, 0), key(L - 1, 0)], lambda * p[1] + gamma)
  expect_equal(unname(rowSums(Q)), rep(0, nrow(space)))
})

test_that("two independent queues have a product-form stationary distribution", {
  K1 <- 3; K2 <- 4
  space <- expand.grid(a = 0:K1, b = 0:K2)
  ch <- ctmcFromEvents(space, list(
    inA  = list(change = c(1, 0), rate = function(s) if (s[["a"]] < K1) 1 else 0),
    outA = list(change = c(-1, 0), rate = function(s) if (s[["a"]] > 0) 2 else 0),
    inB  = list(change = c(0, 1), rate = function(s) if (s[["b"]] < K2) 3 else 0),
    outB = list(change = c(0, -1), rate = function(s) if (s[["b"]] > 0) 2 else 0)))
  pi <- as.numeric(steadyStates(ch))
  pa <- (1 / 2)^(0:K1); pa <- pa / sum(pa)
  pb <- (3 / 2)^(0:K2); pb <- pb / sum(pb)
  expect_equal(pi, as.vector(outer(pa, pb)), tolerance = 1e-10)
})

test_that("rates of events with the same destination add up; constant rates and matrices", {
  space <- matrix(c(0, 1), ncol = 1, dimnames = list(NULL, "on"))
  ch <- ctmcFromEvents(space, list(
    e1 = list(change = 1, rate = function(s) if (s[["on"]] == 0) 1 else 0),
    e2 = list(change = 1, rate = function(s) if (s[["on"]] == 0) 2 else 0),
    off = list(change = -1, rate = function(s) if (s[["on"]] == 1) 5 else 0)),
    sep = "-", name = "switch")
  expect_equal(unname(ch@generator), matrix(c(-3, 3, 5, -5), 2, byrow = TRUE))
  expect_equal(ch@name, "switch")
  ch2 <- ctmcFromEvents(data.frame(x = 0:1, y = c(5, 5)), list(
    up = list(change = c(y = 0, x = 1), rate = 0.5),
    down = list(change = c(-1, 0), rate = 0.25)), outside = "drop", sep = ";")
  expect_equal(ch2@states, c("0;5", "1;5"))
  expect_equal(unname(ch2@generator), matrix(c(-0.5, 0.5, 0.25, -0.25), 2, byrow = TRUE))
})

test_that("ctmcFromEvents rejects invalid input", {
  sp <- data.frame(x = 0:2)
  ok <- list(up = list(change = 1, rate = function(s) if (s[["x"]] < 2) 1 else 0))
  expect_error(ctmcFromEvents(1:3, ok), "data frame")
  expect_error(ctmcFromEvents(matrix(0:2, ncol = 1), ok), "names")
  expect_error(ctmcFromEvents(data.frame(x = c(0, 1, 1)), ok), "repeated")
  expect_error(ctmcFromEvents(data.frame(x = c(0, NA)), ok), "finite")
  expect_error(ctmcFromEvents(sp, list(list(change = 1, rate = 1))), "names")
  expect_error(ctmcFromEvents(sp, list(up = list(rate = 1))), "'change' and 'rate'")
  expect_error(ctmcFromEvents(sp, list(up = list(change = c(1, 0), rate = 1))), "one element per variable")
  expect_error(ctmcFromEvents(sp, list(up = list(change = c(y = 1), rate = 1))), "names of the change")
  expect_error(ctmcFromEvents(sp, list(up = list(change = 1, rate = -1))), "non-negative")
  expect_error(ctmcFromEvents(sp, list(up = list(change = 1, rate = function(s) NA))), "non-negative")
  expect_error(ctmcFromEvents(sp, list(up = list(change = 1, rate = 1))), "not in space")
  expect_error(ctmcFromEvents(sp, ok, sep = ""), "sep")
  expect_error(ctmcFromEvents(sp, ok, outside = "wrap"), "should be one of")
})

test_that("ctmcFromEvents checks the name", {
  sp <- data.frame(x = 0:2)
  ok <- list(up = list(change = 1, rate = function(s) if (s[["x"]] < 2) 1 else 0))
  expect_error(ctmcFromEvents(sp, ok, name = 1), "name")
  expect_error(ctmcFromEvents(sp, ok, name = c("a", "b")), "name")
})
