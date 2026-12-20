// sampleLikeR.h: one draw of sample.int(n, 1, prob = w) exactly as R makes it,
// shared by the C++ simulators of continuous time chains (the bootstrap of
// bootstrapProperties(model = "ctmc") in bootstrapProperties.cpp and rctmc()
// in rctmc.cpp), so that they reproduce, for a given seed, the numbers of the
// R loops they replaced.
//
// With size 1 and without replacement R uses ProbSampleNoReplace()
// (src/main/random.c): normalize the weights by their sum (FixupProb()), sort
// the probabilities in decreasing order with revsort() (part of R's public
// API, R_ext/Utils.h) carrying their labels along, draw one uniform number
// and return the first label whose cumulative probability reaches it.
// (Walker's alias method is used by R only when sampling with replacement.)
#ifndef SAMPLE_LIKE_R_H
#define SAMPLE_LIKE_R_H

#include <Rcpp.h>
#include <R_ext/Utils.h>   // revsort()
#include <vector>

// `w` holds n non-negative weights, not all zero; `p` and `perm` are work
// buffers of length n. Returns a 0-based index.
inline int sampleLikeR(const double* w, int n, std::vector<double>& p, std::vector<int>& perm) {
  // FixupProb(): the sum runs over the positive weights in index order.
  double sum = 0.0;
  for (int k = 0; k < n; ++k) {
    if (w[k] > 0.0) sum += w[k];
  }
  for (int k = 0; k < n; ++k) {
    p[k] = w[k] / sum;
    perm[k] = k + 1;   // revsort() permutes these labels along with p
  }
  // ProbSampleNoReplace() with nans = 1: total mass 1, n - 1 comparisons.
  revsort(p.data(), perm.data(), n);
  const double rT = 1.0 * unif_rand();   // R: totalmass * unif_rand(), totalmass = 1
  double mass = 0.0;
  int j;
  for (j = 0; j < n - 1; ++j) {
    mass += p[j];
    if (rT <= mass) break;
  }
  return perm[j] - 1;
}

#endif
