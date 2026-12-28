library(markovchain)

context("Checking that ExpectedTime function works as expected; it depends on ctmcd")
# Example from the book Markovchains, J. R. Norris, Cambridge University Press
states <- c("a","b","c","d")
byRow <- TRUE
gen <- matrix(data = c(-1, 1/2, 1/2, 0, 1/4, -1/2, 0, 1/4, 1/6, 0, -1/3, 1/6, 0, 0, 0, 0),
                  nrow = 4,byrow = byRow, dimnames = list(states,states))
ctmc <- new("ctmc",states = states, byrow = byRow, generator = gen, name = "testctmc")

test_that("Check Expected hitting time from one state to another",{
  # Skip the test if the ctmcd package is not available
  if (!requireNamespace("ctmcd", quietly = TRUE)) {
    skip("The ctmcd package is not available")
  }
  
  expect_equal(ExpectedTime(ctmc,1,4),7)
  expect_equal(ExpectedTime(ctmc,2,4),5.5)
})




context("Checking that probabilityatT function works as expected")
# TESTS for probabilityatT function
# Example taken from the book INTRODUCTION TO STOCHASTIC PROCESSES WITH R, ROBERT P. DOBROW, Wiley



states <- c("a","b","c","d","e")


# taken exactly from book
ansMatrix <- matrix(data = c(0.610, 0.290, 0.081, 0.016, 0.003,
                              0.232, 0.443, 0.238, 0.071, 0.017,
                              0.052, 0.190, 0.435, 0.238, 0.085,
                              0.008, 0.045, 0.191, 0.446, 0.310,
                              0.001, 0.008, 0.054, 0.248, 0.688),nrow = 5,byrow = T,dimnames = list(states,states))

byRow <- TRUE
gen <- matrix(c(-1/4,1/4,0,0,0,1/5,-9/20,1/4,0,0,0,1/5,-9/20,1/4,0,0,0,1/5,-9/20,1/4,0,0,0,1/5,-1/5),
              nrow=5,byrow=byRow, dimnames = list(states,states))

ctmc <- new("ctmc",states = states, byrow = byRow, generator = gen, name = "testctmc")

test_that("Check probabilityatT using a ctmc object:",{
  if (!requireNamespace("ctmcd", quietly = TRUE)) {
    skip("The ctmcd package is not available")
  }
  expect_equal(round(probabilityatT(ctmc,2.5),3),ansMatrix)
})


### Adds tests for impreciseprobabilityatT function
context("Checking that impreciseprobabilityatT function works as expected:")
states <- c("n","y")
Q <- matrix(c(-1,1,1,-1),nrow = 2,byrow = T,dimnames = list(states,states))
range <- matrix(c(1/52,3/52,1/2,2),nrow = 2,byrow = 2)
name <- "testictmc"
ictmc <- new("ictmc",states = states,Q = Q,range = range,name = name)


test_that("Check impreciseProbabilityatT function using an ictmc object:",{
  if (!requireNamespace("ctmcd", quietly = TRUE)) {
    skip("The ctmcd package is not available")
  }
  expect_equal(round(impreciseProbabilityatT(ictmc,2,0,1,error = 10^-3),4),c(0.0083,0.1410))
})


### Adds tests for freq2Generator function

sample <- matrix(c(150,2,1,1,1,200,2,1,2,1,175,1,1,1,1,150),nrow = 4,byrow = TRUE)
sample_rel = rbind((sample/rowSums(sample))[1:dim(sample)[1]-1,],c(rep(0,dim(sample)[1]-1),1)) 

# log(sample_rel) is already a valid generator, so every method returns it,
# default rates included (ctmcd 1.4.4 used to set the last column to zero)
answer <- matrix(c(
  -0.026,  0.013,  0.007, 0.007,
   0.005, -0.020,  0.010, 0.005,
   0.011,  0.006, -0.023, 0.006,
   0.000,  0.000,  0.000, 0.000
),nrow = 4,byrow = TRUE)

test_that("freq2Generator returns log(P) when it is already a generator", {
  expect_equal(round(freq2Generator(sample_rel,1),3),answer)
})

### tests for is.CTMCirreducible fcuntion

energyStates <- c("sigma", "sigma_star")
byRow <- TRUE
gen <- matrix(data = c(-3, 3,
                       1, -1), nrow = 2,
              byrow = byRow, dimnames = list(energyStates, energyStates))
molecularCTMC <- new("ctmc", states = energyStates, 
                     byrow = byRow, generator = gen, 
                     name = "Molecular Transition Model")

test_that("is.CTMCirreducible works", {
  if (!requireNamespace("ctmcd", quietly = TRUE)) {
    skip("The ctmcd package is not available")
  }
  expect_equal(is.CTMCirreducible(molecularCTMC),TRUE)
})


### tests for is.TimeReversible function

energyStates <- c("sigma", "sigma_star")
byRow <- TRUE
gen <- matrix(data = c(-3, 3,
                       1, -1), nrow = 2,
              byrow = byRow, dimnames = list(energyStates, energyStates))
molecularCTMC <- new("ctmc", states = energyStates, 
                     byrow = byRow, generator = gen, 
                     name = "Molecular Transition Model")

test_that("is.TimeReversible works", {
  if (!requireNamespace("ctmcd", quietly = TRUE)) {
    skip("The ctmcd package is not available")
  }
  expect_equal(is.TimeReversible(molecularCTMC),TRUE)
})



test_that("is.TimeReversible() tolerates rounding and checks detailed balance", {
  s <- c("a", "b", "c")
  # a birth-death chain is reversible; before 1.2.1 the exact comparison of
  # pi_i Q_ij with pi_j Q_ji rejected it
  bd <- matrix(c(-0.3, 0.3, 0, 0.1, -0.5, 0.4, 0, 0.7, -0.7), 3, byrow = TRUE,
               dimnames = list(s, s))
  # Kolmogorov's criterion fails: q_ab q_bc q_ca = 0.35, q_ac q_cb q_ba = 0.6
  nr <- matrix(c(-3, 1, 2, 1, -1.5, 0.5, 0.7, 0.3, -1), 3, byrow = TRUE,
               dimnames = list(s, s))
  for (byrow in c(TRUE, FALSE)) {
    mk <- function(G) new("ctmc", states = s, byrow = byrow, generator = if (byrow) G else t(G))
    expect_true(is.TimeReversible(mk(bd)))
    expect_false(is.TimeReversible(mk(nr)))
  }
})

test_that("rctmc() reads a generator stored by columns correctly", {
  s <- c("a", "b", "c")
  Q <- matrix(c(-3, 1, 2, 1, -1.5, 0.5, 0.7, 0.3, -1), 3, byrow = TRUE,
              dimnames = list(s, s))
  set.seed(1)
  byRows <- rctmc(200, new("ctmc", states = s, byrow = TRUE, generator = Q),
                  initDist = c(1, 0, 0))
  set.seed(1)
  byCols <- rctmc(200, new("ctmc", states = s, byrow = FALSE, generator = t(Q)),
                  initDist = c(1, 0, 0))
  expect_identical(byCols, byRows)
})

test_that("impreciseProbabilityatT() with degenerate intervals is a column of exp(sQ)", {
  st <- c("n", "y")
  Q <- matrix(c(-1, 1, 2, -2), 2, byrow = TRUE, dimnames = list(st, st))
  ic <- new("ictmc", states = st, Q = Q, range = matrix(1, 2, 2))
  expect_equal(impreciseProbabilityatT(ic, 2, 0, 1, 1e-4), unname(expm::expm(Q)[, 2]),
               tolerance = 1e-3)
})

test_that("impreciseProbabilityatT(): the R code agrees with the C++ code for every state", {
  st <- c("a", "b", "c")
  Q <- matrix(c(-1, 0.4, 0.6, 1, -2, 1, 0.5, 0.2, -0.7), 3, byrow = TRUE, dimnames = list(st, st))
  ic <- new("ictmc", states = st, Q = Q, range = matrix(c(0.5, 0.8, 1, 1.5, 1.2, 2), 3))
  # the R code used to return the probabilities of the last state whatever i
  for (i in 1:3) {
    expect_equal(impreciseProbabilityatT(ic, i, 0, 1, 1e-2, useRCpp = FALSE),
                 impreciseProbabilityatT(ic, i, 0, 1, 1e-2), tolerance = 1e-6)
  }
})

test_that("impreciseProbabilityatT() accepts times that are not whole numbers", {
  st <- c("n", "y")
  Q <- matrix(c(-1, 1, 2, -2), 2, byrow = TRUE, dimnames = list(st, st))
  exact <- new("ictmc", states = st, Q = Q, range = matrix(1, 2, 2))
  # degenerate intervals: a column of exp((s - t) Q)
  expect_equal(impreciseProbabilityatT(exact, 2, 0.2, 0.95, 1e-4),
               unname(expm::expm(0.75 * Q)[, 2]), tolerance = 1e-3)
  ic <- new("ictmc", states = st, Q = Q, range = matrix(c(0.5, 0.8, 1.2, 2), 2))
  for (i in 1:2) {
    expect_equal(impreciseProbabilityatT(ic, i, 0.25, 1.5, 1e-3),
                 impreciseProbabilityatT(ic, i, 0.25, 1.5, 1e-3, useRCpp = FALSE),
                 tolerance = 1e-6)
  }
  # only the length of the interval matters
  expect_equal(impreciseProbabilityatT(ic, 1, 0.5, 1.5), impreciseProbabilityatT(ic, 1, 0, 1))
})

test_that("probabilityatT() accepts the initial state by name", {
  s <- c("a", "b", "c")
  Q <- matrix(c(-3, 1, 2, 2, -2.5, 0.5, 1, 1, -2), 3, byrow = TRUE, dimnames = list(s, s))
  for (byrow in c(TRUE, FALSE)) {
    ch <- new("ctmc", states = s, byrow = byrow, generator = if (byrow) Q else t(Q))
    for (method in c("expm", "uniformization")) {
      for (k in 1:3) {
        expect_identical(probabilityatT(ch, 0.7, s[k], method = method),
                         probabilityatT(ch, 0.7, k, method = method))
      }
    }
    expect_identical(probabilityatT(ch, 0.7, "b", useRCpp = FALSE),
                     probabilityatT(ch, 0.7, 2, useRCpp = FALSE))
  }
  # a name is a name, also when the states are numbers
  ch <- new("ctmc", states = c("3", "1", "2"), generator = unname(Q))
  expect_identical(probabilityatT(ch, 0.7, "3"), probabilityatT(ch, 0.7, 1))
  expect_error(probabilityatT(ch, 1, "z"), "not correct")
  expect_error(probabilityatT(ch, 1, c("1", "2")), "not correct")
  expect_error(probabilityatT(ch, 1, 4), "not correct")
})

test_that("rctmc() gives an empty data frame when there is no jump before T", {
  s <- c("a", "b")
  absorbed <- new("ctmc", states = s, generator =
                    matrix(c(-1, 1, 0, 0), 2, byrow = TRUE, dimnames = list(s, s)))
  empty <- rctmc(Inf, absorbed, initDist = c(0, 1), T = 1, include.T0 = FALSE, out.type = "df")
  expect_identical(dim(empty), c(0L, 2L))
  expect_named(empty, c("states", "time"))
})

test_that("plot() works for a ctmc stored by columns", {
  s <- c("a", "b")
  g <- matrix(c(-3, 3, 1, -1), 2, byrow = TRUE, dimnames = list(s, s))
  pdf(NULL)
  on.exit(dev.off())
  # before 1.2.1 this failed with "argument is not a matrix"
  expect_no_warning(plot(new("ctmc", states = s, byrow = FALSE, generator = t(g))))
  expect_no_warning(plot(new("ctmc", states = s, byrow = TRUE, generator = g)))
})
