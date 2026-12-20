# Reference implementation of the simulation loop of rctmc(): the R loop used
# before it moved to C++ (.rctmcRcpp in src/rctmc.cpp). The tests check that
# the C++ code gives exactly the same path for the same seed.
# `generator` is the generator by rows and `trans` its embedded jump chain.
.rctmcReference <- function(ctmc, state, generator, trans, n, T, include.T0) {
  states <- c()
  time <- c()
  if (include.T0) {
    states <- c(states, state)
    time <- c(time, 0)
  }
  
  # Step 4: simulation loop. `t` = current time; a state with zero exit rate is absorbing.
  t <- 0
  i <- 1
  while (i <= n){
    idx <- which(ctmc@states == state)
    if (generator[idx, idx] == 0) {
      # absorbing state; stay here forever
      t <- Inf
    } else {
      # Holding time in the current state: exponential with rate -Q[idx, idx].
      t <- t + rexp(1, -generator[idx, idx])
    }
    
    # Stop if the time limit T has been exceeded (or the chain is stuck in an absorbing state).
    if((T > 0 & t > T) | (is.infinite(t)))
      break
    
    # Next state: drawn with the jump probabilities of the current state.
    state <- ctmc@states[sample(1:dim(ctmc), 1, prob = trans[idx, ])]
    states <- c(states, state)
    time <- c(time, t)
    i <- i + 1
  }
  
  list(states, time)
}
