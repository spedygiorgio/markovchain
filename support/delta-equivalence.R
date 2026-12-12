# Compare the actual upstream and current functions on random irreducible chains.
# Run after installing this branch, from the root of a checkout containing 09f545e.
library(markovchain)
old <- new.env(parent = asNamespace("markovchain"))
eval(parse(text = system2("git", c("show", "09f545e:R/deltaMethodProperties.R"),
                          stdout = TRUE)), old)
set.seed(5908)
fields <- c("estimate", "jacobian", "vcov", "se", "ci")
errors <- matrix(0, 0, length(fields), dimnames = list(NULL, fields))
for (model in c("dtmc", "ctmc")) {
  for (sparse in c(FALSE, TRUE)) {
    for (n in sample(3:7, 10, replace = TRUE)) {
      states <- paste0("s", seq_len(n))
      N <- matrix(sample.int(100, n*n, replace = TRUE), n, n,
                  dimnames = list(states, states))
      if (sparse) {
        N[runif(n*n) < 0.7] <- 0
        N[cbind(seq_len(n), c(2:n, 1L))] <- 10
        N[cbind(seq_len(n), c(3:n, 1:2))] <- 5
      }
      if (model == "ctmc") {
        diag(N) <- 0
        input <- list(transitions = N, holdingTimes = setNames(runif(n, 1, 20), states))
      } else input <- N
      before <- old$deltaMethodProperties(input, model = model)
      after <- deltaMethodProperties(input, model = model, structuralZeros = N == 0)
      err <- vapply(fields, function(key) {
        x <- before[[key]]
        y <- after[[key]]
        stopifnot(identical(dim(x), dim(y)), all(is.finite(y)),
                  all(abs(x-y) <= 1e-12 + 1e-9 * abs(x)))
        max(abs(x-y))
      }, numeric(1))
      errors <- rbind(errors, err)
    }
  }
}
cat(nrow(errors), "fits passed. Maximum absolute differences\n")
print(apply(errors, 2, max))
