cavChain <- function(byrow = TRUE) {
  s <- c("well", "mild", "severe", "dead")
  Q <- matrix(c(-0.17, 0.13, 0, 0.04,
                 0.23, -0.61, 0.34, 0.04,
                 0, 0.13, -0.44, 0.31,
                 0, 0, 0, 0), 4, byrow = TRUE, dimnames = list(s, s))
  new("ctmc", states = s, byrow = byrow, generator = if (byrow) Q else t(Q), name = "CAV")
}

test_that("show() prints the name, the states, the orientation and the generator", {
  out <- capture.output(show(cavChain()))
  expect_match(out[1], "CAV")
  expect_true(any(grepl("4 - dimensional continuous time Markov chain", out, fixed = TRUE)))
  expect_true(any(grepl("well, mild, severe, dead", out, fixed = TRUE)))
  expect_true(any(grepl("(by rows)", out, fixed = TRUE)))
  expect_true(any(grepl("-0.61", out, fixed = TRUE)))
  expect_true(any(grepl("(by cols)", capture.output(show(cavChain(FALSE))), fixed = TRUE)))
  # print() of an S4 object calls show()
  expect_identical(capture.output(print(cavChain())), out)
})

test_that("summary() of a chain with an absorbing state gives its classes and absorption times", {
  chain <- cavChain()
  printed <- capture.output(res <- summary(chain))
  expect_identical(res$absorbingStates, "dead")
  expect_false(res$irreducible)
  expect_equal(sort(unlist(res$recurrentClasses)), "dead")
  expect_equal(sort(unlist(res$transientClasses)), c("mild", "severe", "well"))
  expect_equal(res$meanAbsorptionTime, meanAbsorptionTime(chain))
  expect_null(res$steadyStates)
  expect_true(any(grepl("The chain is not irreducible", printed, fixed = TRUE)))
  expect_true(any(grepl("expected times to absorption", printed, fixed = TRUE)))
  # a generator by columns gives the same summary
  invisible(capture.output(resCols <- summary(cavChain(FALSE))))
  expect_equal(resCols$meanAbsorptionTime, res$meanAbsorptionTime)
})

test_that("summary() of an irreducible chain gives its stationary distribution", {
  mm1k <- birthDeathCTMC(rep(2, 5), rep(3, 5), as.character(0:5))
  printed <- capture.output(res <- summary(mm1k))
  expect_true(res$irreducible)
  expect_length(res$absorbingStates, 0)
  expect_equal(as.numeric(res$steadyStates), as.numeric(steadyStates(mm1k)))
  expect_null(res$meanAbsorptionTime)
  expect_true(any(grepl("The chain is irreducible", printed, fixed = TRUE)))
  expect_true(any(grepl("The absorbing states are: NONE", printed, fixed = TRUE)))
})

test_that("rctmc(out.type = 'df') has character states and numeric times, as the list output", {
  chain <- cavChain()
  set.seed(7)
  df <- rctmc(5, chain, initDist = c(1, 0, 0, 0), out.type = "df")
  set.seed(7)
  lst <- rctmc(5, chain, initDist = c(1, 0, 0, 0))
  expect_s3_class(df, "data.frame")
  expect_named(df, c("states", "time"))
  expect_type(df$states, "character")
  expect_type(df$time, "double")
  expect_identical(df$states, lst[[1]])
  expect_identical(df$time, lst[[2]])
  # an absorbing initial state gives a single row
  set.seed(1)
  one <- rctmc(5, chain, initDist = c(0, 0, 0, 1), out.type = "df")
  expect_equal(nrow(one), 1L)
  expect_identical(one$states, "dead")
  expect_identical(one$time, 0)
})
