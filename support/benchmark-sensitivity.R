# Run with Rscript against an installed feature build.
library(markovchain)
set.seed(84)
for (n in c(5, 10, 20)) {
  s <- paste0("s", seq_len(n))
  counts <- matrix(sample.int(100, n*n, replace = TRUE), n, dimnames = list(s,s))
  run <- function(method) deltaMethodProperties(counts, "steadyStates", jacobianMethod=method)
  stopifnot(isTRUE(all.equal(run("analytic")$jacobian, run("numeric")$jacobian,
                             tolerance=1e-6)))
  for (method in c("analytic","numeric")) {
    elapsed <- replicate(5, system.time(run(method))[["elapsed"]])
    cat(n, method, median(elapsed), "seconds\n")
  }
}
