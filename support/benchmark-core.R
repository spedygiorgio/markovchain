# Run once per installed version with Rscript benchmark-core.R results.rds
suppressPackageStartupMessages(library(markovchain))
set.seed(23)
path <- sample(letters[1:12], 50000, TRUE)
ph <- phaseType(matrix(c(.94,.04,.01,.97),2,byrow=TRUE),initial=c(1,0),type="discrete")
cases <- list(
 assessStationarity=list(path,10,verbose=FALSE),
 thinningChain=list(.65,function(x) ppois(x,3),200),
 tauchen=list(0,1,.9,300),
 embeddedQueueChain=list("M/G/1",1,1,500),
 embeddedQueueChain=list("GI/M/1",1,1,500),
 dphasetype=list(sample(1:1500,10000,TRUE),ph),
 pphasetype=list(0:1500,ph))
results <- lapply(seq_along(cases), function(i) {
  run <- function() do.call(names(cases)[i], cases[[i]])
  value <- run()
  elapsed <- replicate(7, {
    start <- proc.time()[3]
    for (j in 1:5) run()
    (proc.time()[3] - start) * 1000 / 5
  })
  list(value = value, ms = median(elapsed))
})
names(results) <- make.unique(names(cases))
saveRDS(results, commandArgs(TRUE)[1])
print(vapply(results, function(r) r$ms, numeric(1)))
