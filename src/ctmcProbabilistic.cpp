#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
#include <armadillo>
#include <Rcpp.h>
#include <cmath>
#include <limits>
using namespace Rcpp;
using namespace RcppArmadillo;
using namespace arma;
using namespace std;



// Solves the linear system T x = c with Armadillo (used by ExpectedTime in R: expected hitting times).
// [[Rcpp::export(.ExpectedTimeRCpp)]]
NumericVector ExpectedTimeRcpp(NumericMatrix x, NumericVector y) {
  // Copy the R matrix/vector into Armadillo objects (arma::mat / arma::vec): Armadillo offers
  // fast linear algebra (solve, expmat, ...).
  NumericVector out;
  int size = x.nrow();
  arma::mat T = arma::zeros(size, size);

  for (int i = 0; i < size; i++)
    for (int j = 0; j < size; j++)
      T(i, j) = x(i, j);
    
  arma::vec c = arma::zeros(size);
  
  for (int i = 0; i < size; i++)
    c[i] = y[i];

  out = wrap(solve(T,c));

  return out;
}


// Matrix exponential exp(Y): with Y = t*Q it gives the transition matrix P(t) of a continuous time chain.
// [[Rcpp::export(.probabilityatTRCpp)]]
NumericMatrix probabilityatTRCpp(NumericMatrix y) {
  
  int size = y.nrow();
  NumericMatrix out(size,size);

  arma::mat T = arma::zeros(size, size);
  for (int i = 0; i < size; i++)
    for (int j = 0; j < size; j++)
      T(i, j) = y(i, j);

  T = expmat(T);

  for (int i = 0; i < size; i++)
    for (int j = 0; j < size; j++)
      out(i, j) = T(i, j);

  return out;
}



// Lower expectation for an imprecise continuous time chain (see impreciseProbabilityatT in R):
// small Euler steps  g <- g + delta * lower(Q g), where `lower` takes, for each state, the least favourable
// of the two ends of the rate interval.
// [[Rcpp::export(.impreciseProbabilityatTRCpp)]]
NumericVector impreciseProbabilityatTRCpp(S4 C, int i, double t, double s, double error) {
  if (!std::isfinite(error) || error <= 0.0)
    stop("error must be finite and positive");
  if (!std::isfinite(t) || !std::isfinite(s)) stop("t and s must be finite");
  if (s <= t) stop("s must be greater than t");
  CharacterVector states = C.slot("states");
  int noOfstates = states.size();
  
  NumericMatrix non_Q = C.slot("Q");
  NumericMatrix non_range = C.slot("range");
  
  // Validate: Rcpp/Armadillo operator[] do NOT check bounds, so we check the sizes explicitly.
  // Rcpp and arma vector operator[] are not bounds checked
  if (non_Q.nrow() != noOfstates || non_Q.ncol() != noOfstates ||
      non_range.nrow() != noOfstates || non_range.ncol() < 2)
    stop("Q and range must be consistent with the number of states");
  if (i < 1 || i > noOfstates)
    stop("i must be between 1 and the number of states");
  
  arma::mat Q = arma::zeros(noOfstates, noOfstates);
  arma::mat range = arma::zeros(noOfstates, 2);
  
  // initialises armadillo matrices
  for (int p = 0; p < noOfstates; p++)
    for (int q = 0; q < noOfstates; q++)
      Q(p, q) = non_Q(p, q);
  
  // initialises armadillo matrices
  for (int p = 0; p < noOfstates; p++)
    for (int q = 0; q < 2; q++)
      range(p, q) = non_range(p, q);
  
  // Norm of the operator Q = max over rows of (sum |Q_ij|) * upper range.
  // initialses value of norm of Q
  double QNorm = -1.0;
  
  // calculates norm of Q
  for (int p =0; p < noOfstates; p++) {
    float sum = 0.0;
    
    for (int q = 0; q < noOfstates; q++) {
      if (Q(p, q) >= 0)
        sum = sum + Q(p, q);
      else
        sum = sum + -Q(p, q);
    }
    
    if (sum * range(p, 1) > QNorm)
      QNorm = sum * range(p, 1);
  }
  
  // Number of steps n needed for the requested precision; checked before converting to int.
  // Calculate the number of iterations in floating point, validate it before
  // conversion to int, and guarantee at least one iteration.
  const double horizon = s - t;
  const double candidate = std::max(
    horizon * QNorm,
    horizon * horizon * QNorm * QNorm / (2.0 * error));
  if (!std::isfinite(candidate) ||
      candidate > static_cast<double>(std::numeric_limits<int>::max()))
    stop("requested accuracy requires too many iterations");
  const int n = std::max(1, static_cast<int>(std::ceil(candidate)));
  
  // sets delta value
  const double delta = horizon / static_cast<double>(n);
  
  // Ii = indicator vector of the state i.
  // declares and initialises initial f
  arma::vec Ii(noOfstates);
  
  for (int p = 0; p < noOfstates; p++)
    Ii[p] = 0;
  
  Ii[i-1] = 1;
  
  
  // First step, then the loop of the remaining n - 1 steps.
  // calculation of Qgx vector
  arma::vec values =  Q * Ii;
  arma::vec Qgx(noOfstates);
  
  for (int p = 0; p < noOfstates; p++)
    Qgx[p] = 0;
  
  for (int p = 0; p < noOfstates; p++) {
    if (values[p] * range(p, 0) < values[p] * range(p, 1))
      Qgx[p] = values[p] * range(p,0);
    else
      Qgx[p] = values[p] * range(p,1);
  }
  
  Qgx = delta * Qgx;
  
  // runs n-1 iterations according to the algorithm
  // Qgx_i = Qgx_{i-1} + delta*Q*Qgx_{i-1}
  Qgx = Qgx + Ii;
  
  // Remaining steps: g <- g + delta * lower(Q g).
  for (int iter = 0; iter < n - 1; iter++) {
    // n can be large for a small `error`: let the user interrupt
    if ((iter & 0x3FFF) == 0) checkUserInterrupt();
    arma::vec temp = Qgx;
    values = Q * Qgx;
    
    for (int p = 0; p < noOfstates; p++) {
      // calculating keeping in mind the lower opertaotr values
      if (values[p] * range(p,0) < values[p] * range(p,1))
        Qgx[p] = values[p] * range(p,0);
      else
        Qgx[p] = values[p] * range(p,1);
    }
    
    Qgx = delta * Qgx;
    Qgx = temp + Qgx;
  }
  
  NumericVector out;
  
  for (int p = 0; p < noOfstates; p++)
    out.push_back(Qgx[p]);
  
  return out;
}


