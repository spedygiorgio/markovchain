test_that("censoring contributes time, never a jump", {
  path <- list(c("a", "b", "a"), c(0, 1, 3))
  fit <- ctmcFit(path, endTime = 6)
  expect_equal(fit$holdingTimes, c(a = 4, b = 2))
  expect_equal(sum(fit$counts), 2)
  expect_equal(fit$estimate@generator[1, 2], .25)
  expect_equal(ctmcFit(path, FALSE, endTime = 6)$estimate@generator,
               t(fit$estimate@generator))
  expect_equal(ctmcFit(list("a", 0), endTime = 4)$holdingTimes, c(a = 4))
  for (end in list(2, NA_real_, Inf, c(3, 4), "6"))
    expect_error(ctmcFit(path, endTime = end), "endTime")
  expect_error(ctmcFit(data.frame(state = letters[1:2], time = 0:1)), "panel")
})

test_that("ctmcFit with right censoring counts the censored sojourn as exposure", {
  f <- ctmcFit(list(c("a", "b", "a", "b"), c(0, 2, 3, 7)), endTime = 10)
  expect_equal(f$estimate@generator["a", "b"], 2 / 6, tolerance = 1e-12)  # 2 jumps / exposure 6
  expect_equal(f$estimate@generator["b", "a"], 1 / 4, tolerance = 1e-12)  # 1 jump / exposure 1 + 3
})
