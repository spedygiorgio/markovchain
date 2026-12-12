# Run from the repository root through support/delta-bench.py.
args <- commandArgs(TRUE)
scope <- args[1]
model <- args[2]
shape <- args[3]
n <- as.integer(args[4])
dense <- args[5] == "dense"
set.seed(902 + n)
states <- paste0("s", seq_len(n))
N <- matrix(sample.int(50, n*n, replace = TRUE), n, n, dimnames = list(states, states))
if (shape == "sparse") N[!((col(N) - row(N)) %% n %in% 1:2)] <- 0
Tt <- setNames(runif(n, 5, 100), states)
if (model == "ctmc") diag(N) <- 0
free <- which(N > 0)
origin <- row(N)[free]
totals <- rowSums(N)
theta <- if (model == "dtmc") N[free] / totals[origin] else N[free] / Tt[origin]
p <- length(free)
J <- matrix(rnorm(4*p), 4)
# Reproduce 09f545e's outer/diag allocations and general matrix products.
original <- function() {
  S <- if (model == "dtmc") {
    outer(seq_len(p), seq_len(p), function(a, b) {
      same <- origin[a] == origin[b]
      ifelse(same, (ifelse(a == b, theta[a], 0) - theta[a]*theta[b]) / totals[origin[a]], 0)
    })
  } else diag(N[free] / Tt[origin]^2, nrow = p)
  J %*% S %*% t(J)
}
if (scope == "kernel") {
  source("R/deltaMethodProperties.R")
  run <- if (dense) original else if (model == "dtmc") {
    function() .deltaRowCov(J, theta, origin, totals, numeric(n))
  } else function() .deltaRateCov(J, theta, N[free])
} else {
  # Use the installed branch for shared helpers and compiled classes.
  suppressPackageStartupMessages(library(markovchain))
  env <- new.env(parent = asNamespace("markovchain"))
  if (dense) {
    code <- system2("git", c("show", "09f545e:R/deltaMethodProperties.R"), stdout = TRUE)
    eval(parse(text = code), env)
  } else sys.source("R/deltaMethodProperties.R", env)
  input <- if (model == "dtmc") N else list(transitions = N, holdingTimes = Tt)
  stat <- if (model == "dtmc") function(x) x@transitionMatrix[1:2, 2:3] else
    function(x) x@generator[1:2, 2:3]
  run <- function() suppressWarnings(env$deltaMethodProperties(input, list(entries = stat), model)$vcov)
}
value <- run()
if (args[6] == "memory") {
  cat(p, sprintf("%.17g", value), "\n")
  quit(save = "no")
}
batch <- if (scope == "full" || (dense && p > 500)) 1L else if (dense && p > 100) 10L else 100L
elapsed <- replicate(3, {
  gc()
  start <- Sys.time()
  for (i in seq_len(batch)) run()
  as.numeric(difftime(Sys.time(), start, units = "secs")) * 1000 / batch
})
cat(p, median(elapsed), sprintf("%.17g", value), "\n")
