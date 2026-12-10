# dtmcFromEvents(): discrete time chains from events with probabilities per step

test_that("a one-dimensional queue gives the birth-death matrix", {
  K <- 4; p <- 0.3; q <- 0.5
  ch <- dtmcFromEvents(data.frame(n = 0:K), list(
    arrival = list(change = 1, prob = function(s) if (s[["n"]] < K) p else 0),
    service = list(change = -1, prob = function(s) if (s[["n"]] > 0) q else 0)))
  P <- matrix(0, K + 1, K + 1)
  for (i in 0:K) {
    if (i < K) P[i + 1, i + 2] <- p
    if (i > 0) P[i + 1, i] <- q
    P[i + 1, i + 1] <- 1 - sum(P[i + 1, ])
  }
  expect_equal(unname(ch@transitionMatrix), P)
  expect_equal(ch@states, as.character(0:K))
  expect_s4_class(ch, "markovchain")
})

test_that("two machines and one repairman match the matrix written by hand", {
  f <- 0.1; r <- 0.6
  space <- expand.grid(m1 = 0:1, m2 = 0:1)
  ch <- dtmcFromEvents(space, list(
    fail1 = list(change = c(-1, 0), prob = function(s) f * s[["m1"]]),
    fail2 = list(change = c(0, -1), prob = function(s) f * s[["m2"]]),
    repair1 = list(change = c(1, 0), prob = function(s) if (s[["m1"]] == 0) r else 0),
    repair2 = list(change = c(m2 = 1, m1 = 0),
                   prob = function(s) if (s[["m2"]] == 0 && s[["m1"]] == 1) r else 0)))
  st <- c("0,0", "1,0", "0,1", "1,1")
  P <- matrix(0, 4, 4, dimnames = list(st, st))
  P["0,0", "1,0"] <- r
  P["1,0", "0,0"] <- f; P["1,0", "1,1"] <- r
  P["0,1", "0,0"] <- f; P["0,1", "1,1"] <- r
  P["1,1", "0,1"] <- f; P["1,1", "1,0"] <- f
  diag(P) <- 1 - rowSums(P)
  expect_equal(ch@transitionMatrix, P)
})

test_that("with probabilities rate / L it is the uniformization of ctmcFromEvents", {
  N <- 4
  space <- subset(expand.grid(x = 0:N, y = 0:N), x + y <= N)
  rates <- list(
    arrival = list(change = c(1, 0), rate = function(s) if (sum(s) < N) 1 else 0),
    leave   = list(change = c(-1, 0), rate = function(s) 0.2 * s[["x"]]),
    tired   = list(change = c(-1, 1), rate = function(s) 0.5 * s[["x"]]),
    back    = list(change = c(1, -1), rate = function(s) 0.5 * s[["y"]]),
    goHome  = list(change = c(0, -1), rate = function(s) 0.5 * s[["y"]]))
  Q <- ctmcFromEvents(space, rates)@generator
  L <- max(-diag(Q)) * 1.1
  probs <- lapply(rates, function(ev) list(change = ev$change, prob = function(s) ev$rate(s) / L))
  P <- dtmcFromEvents(space, probs)@transitionMatrix
  expect_equal(P, diag(nrow(Q)) + Q / L, check.attributes = FALSE)
  expect_equal(dimnames(P), dimnames(Q))
  # the same stationary distribution
  expect_equal(as.numeric(steadyStates(new("markovchain", transitionMatrix = P))),
               as.numeric(Re(steadyStates(new("ctmc", states = rownames(Q), byrow = TRUE,
                                                  generator = Q)))), tolerance = 1e-10)
})

test_that("outside = error, drop and clamp at the boundaries", {
  sp <- data.frame(units = 0:3)
  ev <- list(sale = list(change = -1, prob = 0.3), order = list(change = 2, prob = 0.2))
  expect_error(dtmcFromEvents(sp, ev), "not in space")
  drop <- dtmcFromEvents(sp, ev, outside = "drop")@transitionMatrix
  expect_equal(unname(drop), matrix(c(0.8, 0,   0.2, 0,
                                      0.3, 0.5, 0,   0.2,
                                      0,   0.3, 0.7, 0,
                                      0,   0,   0.3, 0.7), 4, byrow = TRUE))
  clamp <- dtmcFromEvents(sp, ev, outside = "clamp")@transitionMatrix
  expect_equal(unname(clamp), matrix(c(0.8, 0,   0.2, 0,
                                       0.3, 0.5, 0,   0.2,
                                       0,   0.3, 0.5, 0.2,
                                       0,   0,   0.3, 0.7), 4, byrow = TRUE))
  # clamping to a state that is not in space is still an error
  tri <- subset(expand.grid(x = 0:2, y = 0:2), x + y <= 2)
  expect_error(dtmcFromEvents(tri, list(up = list(change = c(1, 1), prob = 0.5)),
                              outside = "clamp"), "not in space")
})

test_that("state-dependent changes and named results", {
  # bags waiting (y) for a vehicle that takes up to 2 bags with probability 0.4
  # per period; one bag arrives with probability 0.5 (exclusive events)
  sp <- data.frame(y = 0:4)
  ch <- dtmcFromEvents(sp, list(
    bag = list(change = 1, prob = function(s) if (s[["y"]] < 4) 0.5 else 0),
    vehicle = list(change = function(s) -min(s[["y"]], 2), prob = 0.4)),
    sep = ";", name = "platform")
  P <- ch@transitionMatrix
  expect_equal(ch@name, "platform")
  expect_equal(P["3", "1"], 0.4)
  expect_equal(P["1", "0"], 0.4)
  expect_equal(P["0", "0"], 0.5)   # the vehicle at an empty platform changes nothing
  expect_equal(P["4", "4"], 0.6)
  expect_equal(unname(rowSums(P)), rep(1, 5))
})

test_that("dtmcFromEvents rejects invalid input", {
  sp <- data.frame(x = 0:2)
  expect_error(dtmcFromEvents(sp, list(up = list(change = 1, rate = 0.2))), "'change' and 'prob'")
  expect_error(dtmcFromEvents(sp, list(up = list(change = 1, prob = 1.5))), "number in \\[0, 1\\]")
  expect_error(dtmcFromEvents(sp, list(up = list(change = 1, prob = function(s) NA))),
               "number in \\[0, 1\\]")
  expect_error(dtmcFromEvents(sp, list(
    a = list(change = 1, prob = function(s) if (s[["x"]] < 2) 0.7 else 0),
    b = list(change = -1, prob = function(s) if (s[["x"]] > 0) 0.6 else 0))), "more than 1: 1")
  expect_error(dtmcFromEvents(sp, list(up = list(change = c(1, 1), prob = 0.1))),
               "one element per variable")
  expect_error(dtmcFromEvents(1:3, list(up = list(change = 1, prob = 0.1))), "data frame")
  expect_error(dtmcFromEvents(sp, list(up = list(change = 1, prob = 0.1)), outside = "wrap"),
               "should be one of")
  expect_error(dtmcFromEvents(sp, list(up = list(change = 1, prob = 0.1)), name = 1), "name")
})
