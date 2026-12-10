// E-step of the EM algorithm of Asmussen, Nerman and Olsson (1996) for continuous phase-type
// distributions, with right-censored observations as in Olsson (1996).
//
// For a phase-type law with initial distribution alpha (a row) and sub-generator S, exit rates
// s = -S 1, an exact observation y contributes the density alpha exp(Sy) s, and a right-censored one
// the survival function alpha exp(Sy) 1. The conditional expectations of the sufficient statistics
// (starts in each phase, total time in each phase, jumps between phases, exits from each phase) need,
// besides exp(Sy), the matrix integral C(y) = int_0^y exp(S(y-u)) v alpha exp(Su) du, with v = s for an
// exact observation and v = 1 for a censored one. Both are blocks of one matrix exponential (Van Loan
// 1978):
//   exp([S, v alpha; 0, S] y) = [exp(Sy), C(y); 0, exp(Sy)].

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

// [[Rcpp::export(.phaseTypeEStepRcpp)]]
Rcpp::List phaseTypeEStepRcpp(const arma::rowvec& alpha, const arma::mat& S, const arma::vec& y,
                              const arma::vec& w, const arma::uvec& censored) {
  const arma::uword p = S.n_rows;
  const arma::vec s = -arma::sum(S, 1);
  const arma::vec ones(p, arma::fill::ones);

  // the two block matrices, for exact and for censored observations
  arma::mat exact(2 * p, 2 * p, arma::fill::zeros), cens(2 * p, 2 * p, arma::fill::zeros);
  exact.submat(0, 0, p - 1, p - 1) = S;
  exact.submat(p, p, 2 * p - 1, 2 * p - 1) = S;
  cens = exact;
  exact.submat(0, p, p - 1, 2 * p - 1) = s * alpha;
  cens.submat(0, p, p - 1, 2 * p - 1) = ones * alpha;

  arma::vec starts(p, arma::fill::zeros), time(p, arma::fill::zeros), exits(p, arma::fill::zeros);
  arma::mat jumps(p, p, arma::fill::zeros);
  double loglik = 0.0;

  for (arma::uword k = 0; k < y.n_elem; ++k) {
    const bool isCensored = censored[k] != 0;
    const arma::mat E = arma::expmat((isCensored ? cens : exact) * y[k]);
    const arma::mat eSy = E.submat(0, 0, p - 1, p - 1);
    const arma::mat C = E.submat(0, p, p - 1, 2 * p - 1);
    const arma::vec b = eSy * (isCensored ? ones : s);      // exp(Sy) v
    const double denom = arma::dot(alpha, b);               // density or survival at y
    if (!(denom > 0.0) || !std::isfinite(denom)) {
      return Rcpp::List::create(Rcpp::Named("logLik") = R_NegInf);
    }
    const double wk = w[k] / denom;
    loglik += w[k] * std::log(denom);
    starts += wk * (alpha.t() % b);
    time += wk * C.diag();
    jumps += wk * (S % C.t());                              // jumps(i, j) = S(i, j) C(j, i)
    if (!isCensored) {
      const arma::rowvec a = alpha * eSy;
      exits += wk * (a.t() % s);
    }
  }
  return Rcpp::List::create(Rcpp::Named("starts") = starts, Rcpp::Named("time") = time,
                            Rcpp::Named("jumps") = jumps, Rcpp::Named("exits") = exits,
                            Rcpp::Named("logLik") = loglik);
}
