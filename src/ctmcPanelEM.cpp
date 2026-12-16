// ctmcPanelEM.cpp: E-step of the EM algorithm for a continuous time Markov
// chain observed only at discrete times (panel data), used by ctmcFitPanel()
// in R/ctmcFitPanel.R.
//
// The model. A chain with generator Q is observed in state a at time t and in
// state b at time t + d, with nothing known in between. Over all the
// observed intervals the log likelihood is
//   sum over intervals of log P(d)[a, b],   P(d) = exp(Q d),
// conditional on the first observation of each subject, as in the msm
// package. With complete paths the maximum likelihood estimate would be
// q_ij = N_ij / T_i (N_ij jumps from i to j, T_i total time in i); the EM
// algorithm of Bladt and Sorensen (2005) replaces N_ij and T_i by their
// expectations given the observations and the current Q, and iterates.
//
// The expectations. For one interval a -> b of length d,
//   E[T_i | a, b] = I_ii[a, b] / P[a, b],
//   E[N_ij | a, b] = q_ij I_ij[a, b] / P[a, b],
// with I_ij = integral over [0, d] of exp(Q u) e_i e_j' exp(Q (d - u)) du.
// Summed over all the intervals of the same length d with weights
// W[a, b] = n_ab / P[a, b] (n_ab = number of intervals a -> b), and by the
// cyclic property of the trace,
//   sum_ab W[a, b] I_ij[a, b] = M[j, i],
//   M = integral over [0, d] of exp(Q (d - u)) W' exp(Q u) du,
// so that a single matrix M gives every expectation. M is the upper right
// block of one matrix exponential of order 2n (Van Loan 1978):
//   exp([Q, W'; 0, Q] d) = [exp(Q d), M; 0, exp(Q d)].
// One exponential per distinct interval length, instead of one per pair
// (i, j), as in the E-step of fitPhaseType() (src/phaseTypeEM.cpp).
//
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>

// Q: current generator (by rows). lengths: the K distinct interval lengths.
// counts: n x n x K array, counts(a, b, k) = number of intervals of length
// lengths[k] from state a to state b. Returns the expected jump counts
// `jumps` (n x n, zero diagonal), the expected times `times` (length n) and
// the log likelihood `logLik` at Q (-Inf if some observed transition has
// probability zero under Q).
// [[Rcpp::export(.ctmcPanelEStepRcpp)]]
Rcpp::List ctmcPanelEStepRcpp(const arma::mat& Q, const arma::vec& lengths,
                              const arma::cube& counts) {
  const arma::uword n = Q.n_rows;
  if (Q.n_cols != n || counts.n_rows != n || counts.n_cols != n ||
      counts.n_slices != lengths.n_elem) {
    Rcpp::stop("inconsistent dimensions");
  }
  arma::mat jumps(n, n, arma::fill::zeros);
  arma::vec times(n, arma::fill::zeros);
  double loglik = 0.0;
  arma::mat block(2 * n, 2 * n, arma::fill::zeros);
  block.submat(0, 0, n - 1, n - 1) = Q;
  block.submat(n, n, 2 * n - 1, 2 * n - 1) = Q;
  for (arma::uword k = 0; k < lengths.n_elem; ++k) {
    if (k % 16 == 0) Rcpp::checkUserInterrupt();
    const arma::mat& N = counts.slice(k);
    const arma::mat P = arma::expmat(Q * lengths[k]);
    // W = N / P on the observed transitions (0 elsewhere), and the log likelihood
    arma::mat W(n, n, arma::fill::zeros);
    for (arma::uword a = 0; a < n; ++a) {
      for (arma::uword b = 0; b < n; ++b) {
        if (N(a, b) == 0) continue;
        // rounding can leave a tiny negative entry in exp(Qd); a transition
        // that is impossible under Q gives a zero likelihood
        if (!(P(a, b) > 0) || !std::isfinite(P(a, b))) {
          return Rcpp::List::create(Rcpp::Named("logLik") = R_NegInf);
        }
        W(a, b) = N(a, b) / P(a, b);
        loglik += N(a, b) * std::log(P(a, b));
      }
    }
    block.submat(0, n, n - 1, 2 * n - 1) = W.t();
    const arma::mat E = arma::expmat(block * lengths[k]);
    const arma::mat M = E.submat(0, n, n - 1, 2 * n - 1);
    times += M.diag();                       // E[T_i] = M[i, i]
    jumps += Q % M.t();                      // E[N_ij] = q_ij M[j, i]
  }
  jumps.diag().zeros();
  return Rcpp::List::create(Rcpp::Named("jumps") = jumps, Rcpp::Named("times") = times,
                            Rcpp::Named("logLik") = loglik);
}

// Log likelihood only (for the standard errors, computed by numerical
// differentiation in R): sum over k, a, b of counts(a, b, k) log P(d_k)[a, b].
// [[Rcpp::export(.ctmcPanelLogLikRcpp)]]
double ctmcPanelLogLikRcpp(const arma::mat& Q, const arma::vec& lengths,
                           const arma::cube& counts) {
  const arma::uword n = Q.n_rows;
  double loglik = 0.0;
  for (arma::uword k = 0; k < lengths.n_elem; ++k) {
    const arma::mat P = arma::expmat(Q * lengths[k]);
    for (arma::uword a = 0; a < n; ++a) {
      for (arma::uword b = 0; b < n; ++b) {
        const double c = counts(a, b, k);
        if (c == 0) continue;
        if (!(P(a, b) > 0)) return R_NegInf;
        loglik += c * std::log(P(a, b));
      }
    }
  }
  return loglik;
}
