# Run with Rscript from a writable directory after installing this branch.
library(markovchain)
set.seed(271828)
M <- 200L
B <- 199L
trial <- function(scenario) {
  if (scenario <= 3) {
    n <- c(15, 100, 300)[scenario]
    a <- c(.3, .02, .01)[scenario]
    b <- c(.4, .25, .01)[scenario]
    x <- integer(n + 1)
    for (i in seq_len(n)) x[i + 1] <- as.integer(runif(1) < if (x[i]) 1 - b else a)
    stat <- if (scenario == 3) function(m) {
      p <- m@transitionMatrix
      p[1, 2] / (p[1, 2] + p[2, 1])
    } else function(m) m@transitionMatrix[1, 2]
    args <- list(data = as.character(x), possibleStates = c("0", "1"),
                 statistics = list(target = stat))
    truth <- if (scenario == 3) .5 else a
    transform <- "logit"
  } else {
    horizon <- if (scenario == 4) 5 else .5
    paths <- lapply(seq_len(30), function(i) {
      t <- rexp(1)
      if (t > horizon) list("S", 0, endTime = horizon)
      else list(c("S", if (runif(1) < .25) "A" else "B"), c(0, t), endTime = horizon)
    })
    stat <- if (scenario == 4) function(m) {
      q <- m@generator
      q["S", "A"] / -q["S", "S"]
    } else function(m) -m@generator["S", "S"]
    args <- list(data = paths, statistics = list(target = stat), model = "ctmc",
                 possibleStates = c("S", "A", "B"), absorbing = c("A", "B"))
    truth <- if (scenario == 4) .25 else 1
    transform <- if (scenario == 4) "logit" else "log"
  }
  do.call(rbind, lapply(c("identity", transform, "bootstrap"), function(method) {
    start <- proc.time()[3]
    boot <- method == "bootstrap"
    fit <- tryCatch(suppressWarnings(if (boot)
      do.call(bootstrapProperties, c(args, list(method = "parametric", nboot = B)))
      else do.call(deltaMethodProperties, c(args, list(transform = method)))),
      error = function(e) NULL)
    elapsed <- proc.time()[3] - start
    ci <- if (is.null(fit)) rep(NA_real_, 2) else as.numeric(fit$ci)
    data.frame(scenario = c("small", "rare", "near-reducible", "competing", "censored")[scenario],
      method, covered = ci[1] <= truth & truth <= ci[2], width = diff(ci),
      error = if (is.null(fit)) NA_real_ else fit$estimate - truth,
      ms = 1000 * elapsed, drawFailure = if (boot && !is.null(fit)) fit$failures / B else NA_real_)
  }))
}
raw <- do.call(rbind, lapply(1:5, function(i) do.call(rbind, replicate(M, trial(i), simplify = FALSE))))
results <- do.call(rbind, lapply(split(raw, list(raw$scenario, raw$method), drop = TRUE), function(d) {
  n <- sum(is.finite(d$width))
  avg <- function(x) mean(x, na.rm = TRUE)
  p <- avg(d$covered)
  bounds <- if (n) binom.test(sum(d$covered, na.rm = TRUE), n)$conf.int else c(NA, NA)
  data.frame(d[1, 1:2], n, coverage = p, mcse = sqrt(p * (1 - p) / n),
             mcLower = bounds[1], mcUpper = bounds[2], width = avg(d$width), bias = avg(d$error), rmse = sqrt(avg(d$error^2)),
             ms = avg(d$ms), failure = 1 - n / M, drawFailure = avg(d$drawFailure))
}))
write.csv(results, "inference.csv", row.names = FALSE)
