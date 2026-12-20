// rctmc.cpp: the simulation loop of rctmc() (R/ctmcProbabilistic.R).
//
// The loop used to be written in R and grew two vectors with c() at every
// jump, so its cost grew with the square of the number of jumps (100,000
// jumps took 53 s). Here the vectors are preallocated and grown by doubling.
//
// Reproducibility. For a given seed the jumps must be exactly those of the R
// loop, so every random number is drawn in the same order and with the same
// arithmetic:
//  * the holding time in a state with generator entry q = Q[i, i] is
//    R::rexp(1 / (-q)), the call that rexp(1, rate = -q) makes in R;
//  * the next state is drawn from the row of the embedded jump chain with the
//    algorithm of sample(): sampleLikeR() (src/sampleLikeR.h);
//  * a state with Q[i, i] exactly 0 is absorbing: no number is drawn and the
//    simulation stops. A rate that is not 0 but below the tolerance of
//    generatorToTransitionMatrix() (1e-10) still gets its holding time, and
//    its embedded row is "stay with probability 1", as in the R loop.
// The tests (tests/testthat/test-rctmc-cpp.R) compare it with a copy of the R
// loop on several generators and seeds.
//
// [[Rcpp::depends(RcppArmadillo)]]
#include <Rcpp.h>
#include "sampleLikeR.h"

// Simulate the chain with generator `Q` (by rows) from the 0-based state
// `start`. `trans` is the transition matrix of the embedded chain
// (generatorToTransitionMatrix(Q)). The simulation stops after `n` jumps
// (n may be Inf), at the first jump after the time horizon `horizon` (when
// horizon > 0), or in an absorbing state. When `includeStart` the initial
// state at time 0 is the first element of the result. Returns the visited
// states (1-based) and the times at which they were entered.
// [[Rcpp::export(.rctmcRcpp)]]
Rcpp::List rctmcRcpp(const Rcpp::NumericMatrix& Q, const Rcpp::NumericMatrix& trans, int start,
                     double n, double horizon, bool includeStart) {
  const int k = Q.nrow();
  if (Q.ncol() != k || trans.nrow() != k || trans.ncol() != k) {
    Rcpp::stop("Q and trans must be square matrices of the same size.");
  }
  if (start < 0 || start >= k) Rcpp::stop("invalid initial state.");
  std::vector<int> states;
  std::vector<double> times;
  if (std::isfinite(n)) {
    // at most n + 1 entries, but do not reserve an absurd amount up front
    const double expected = std::min(n + 1.0, 1048576.0);
    states.reserve(static_cast<size_t>(expected));
    times.reserve(static_cast<size_t>(expected));
  }
  int idx = start;
  if (includeStart) {
    states.push_back(idx + 1);
    times.push_back(0.0);
  }
  std::vector<double> weights(k), p(k);
  std::vector<int> perm(k);
  double t = 0.0;
  for (double i = 1.0; i <= n; i += 1.0) {
    if (static_cast<long long>(i) % 100000 == 0) Rcpp::checkUserInterrupt();
    const double q = Q(idx, idx);
    if (q == 0.0) {
      t = R_PosInf;               // absorbing state: it is never left
    } else {
      t += R::rexp(1.0 / (-q));   // rexp(1, rate = -q) in R
    }
    // stop after the time horizon, or when stuck in an absorbing state
    if ((horizon > 0.0 && t > horizon) || std::isinf(t)) break;
    for (int j = 0; j < k; ++j) weights[j] = trans(idx, j);
    idx = sampleLikeR(weights.data(), k, p, perm);
    states.push_back(idx + 1);
    times.push_back(t);
  }
  return Rcpp::List::create(Rcpp::Named("states") = Rcpp::wrap(states),
                            Rcpp::Named("time") = Rcpp::wrap(times));
}
