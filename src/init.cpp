#include <Rcpp.h>

// Called by R_init_markovchain() in RcppExports.cpp, after the registration of the native routines. With it
// .Call() accepts only the registered symbols, not their names as strings: R CMD check asks for it in
// R-devel ("Please ensure forceSymbols = TRUE"). The symbols are used everywhere in the package.
// [[Rcpp::init]]
void markovchainForceSymbols(DllInfo* dll) {
  R_forceSymbols(dll, TRUE);
}
