// this performs the forward-backward algorithm on the MOSAIC HMM
#include <vector>
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
NumericVector cppforback(int maxdonors, bool THIN, int NUMP, int L, int G, IntegerVector ndonors, IntegerVector donates, NumericVector fors, NumericVector backs)
{
  const int offset = (THIN ? maxdonors : 0); // setting offset=0 for maxdonors==NUMP => use single vector of donors
  const int NNL2 = maxdonors * L;
  IntegerVector dim(2);
  dim[0] = G;
  dim[1] = NUMP * L;
  Dimension d(dim);
  NumericVector kforbacks(d);

  const int* ndonors_ptr = INTEGER(ndonors);
  const int* donates_ptr = INTEGER(donates);
  const double* fors_ptr = REAL(fors);
  const double* backs_ptr = REAL(backs);
  double* kfb_ptr = REAL(kforbacks);

  for (int g = 0; g < G; g++) {
    double invsum = 0.0;
    const int nd = ndonors_ptr[g];
    const int g_off = g * offset;
    const int g_base = g * NNL2;
    for (int l = 0; l < L; l++) {
      const int l_nump = l * NUMP;
      const int l_maxd = g_base + l * maxdonors;
      for (int n = 0; n < nd; n++) {
        const int ln = l_nump + donates_ptr[g_off + n];
        const double val = fors_ptr[l_maxd + n] * backs_ptr[l_maxd + n];
        kfb_ptr[ln * G + g] = val;
        invsum += val;
      }
    }
    if (invsum < 1.0e-32) invsum = 1.0e-32;
    invsum = 1.0 / invsum;
    for (int l = 0; l < L; l++) {
      const int l_nump = l * NUMP;
      for (int n = 0; n < nd; n++) {
        const int ln = l_nump + donates_ptr[g_off + n];
        kfb_ptr[ln * G + g] *= invsum;
      }
    }
  }
  return wrap(kforbacks);
}

// [[Rcpp::export]]
NumericVector cppgforback(int maxdonors, int THIN, int kLL, int NUMP, IntegerVector label, int L, int G, IntegerVector ndonors, IntegerVector donates,
    NumericVector fors, NumericVector backs)
{
  const int offset = (THIN ? maxdonors : 0); // setting offset=0 for maxdonors==NUMP => use single vector of donors
  const int NNL2 = maxdonors * L;
  IntegerVector dim(2);
  dim[0] = G;
  dim[1] = kLL * L;
  Dimension d(dim);
  NumericVector kforbacks(d);

  // Local 0-indexed copy of label to avoid mutating caller's R vector
  std::vector<int> lbl(NUMP);
  const int* label_ptr = INTEGER(label);
  for (int lk = 0; lk < NUMP; lk++) {
    lbl[lk] = label_ptr[lk] - 1;
  }

  const int* ndonors_ptr = INTEGER(ndonors);
  const int* donates_ptr = INTEGER(donates);
  const double* fors_ptr = REAL(fors);
  const double* backs_ptr = REAL(backs);
  double* kfb_ptr = REAL(kforbacks);

  for (int g = 0; g < G; g++) {
    double invsum = 0.0;
    const int nd = ndonors_ptr[g];
    const int g_off = g * offset;
    const int g_base = g * NNL2;
    for (int l = 0; l < L; l++) {
      const int l_kll = l * kLL;
      const int l_maxd = g_base + l * maxdonors;
      for (int n = 0; n < nd; n++) {
        const int ln = l_kll + lbl[donates_ptr[g_off + n]];
        const double tmp = fors_ptr[l_maxd + n] * backs_ptr[l_maxd + n];
        kfb_ptr[ln * G + g] += tmp;
        invsum += tmp;
      }
    }
    if (invsum < 1.0e-32) invsum = 1.0e-32;
    invsum = 1.0 / invsum;
    for (int l = 0; l < L; l++) {
      const int l_kll = l * kLL;
      for (int n = 0; n < kLL; n++) {
        kfb_ptr[(l_kll + n) * G + g] *= invsum;
      }
    }
  }
  return wrap(kforbacks);
}
