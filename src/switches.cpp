// code to calculate expected numbers of various switch types for use in estimating top (most useful) donors in donates.R
#include <vector>
#include <algorithm>
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
List cppswitches(int k, int NUMA, int maxdonors, bool THIN, int NUMP, int G, IntegerVector NL, IntegerVector label, NumericVector sumfors,
    NumericVector backs, NumericVector transitions, IntegerVector flips, NumericVector mutmat, int maxmiss, List UMATCH, int max_umatch_size, List dw, List tw,
    IntegerVector gobs, IntegerVector kndonors, IntegerVector donates)
{
  (void)NUMA;
  (void)NL;
  (void)max_umatch_size;
  const int offset = (THIN ? maxdonors : 0); // setting offset=0 for maxdonors==NUMP => use single vector of donors
  const int maxmiss1 = maxmiss + 1;          // the +1 is to make room for the zero

  IntegerVector dim(2);
  dim[0] = G;
  dim[1] = NUMP;
  Dimension d(dim);
  NumericVector switches(d); // scaled probs definitely switching i.e. to other hap

  int otherh = ((k % 2) ? k + 1 : k - 1);
  k = k - 1;
  otherh = otherh - 1; // move to c++ indexing

  List ldw_w = as<List>(dw["w"]);
  List ltw_w = as<List>(tw["w"]);
  const int* dw_size_ptr = INTEGER(dw["size"]);

  // Local 0-indexed copy of label to avoid mutating caller's R vector
  std::vector<int> lbl(NUMP);
  const int* label_ptr = INTEGER(label);
  for (int jk = 0; jk < NUMP; jk++) {
    lbl[jk] = label_ptr[jk] - 1;
  }

  const double* sumfors_ptr = REAL(sumfors);
  const double* backs_ptr = REAL(backs);
  const double* trans_ptr = REAL(transitions);
  const double* mutmat_ptr = REAL(mutmat);
  const int* flips_ptr = INTEGER(flips);
  const int* gobs_ptr = INTEGER(gobs);
  const int* kndonors_ptr = INTEGER(kndonors);
  const int* donates_ptr = INTEGER(donates);
  double* switches_ptr = REAL(switches);

  std::vector<double> unscaled_row(maxdonors);

  for (int g = 1; g < G; g++) {
    const int gobsg = gobs_ptr[g];
    const int* dw_ptr = nullptr;
    const int* tw_ptr = nullptr;
    const int* umatch_ptr = nullptr;
    int dw_sz = 0;
    if (gobsg > 0) {
      dw_ptr = INTEGER(VECTOR_ELT(ldw_w, g));
      tw_ptr = INTEGER(VECTOR_ELT(ltw_w, g));
      umatch_ptr = INTEGER(VECTOR_ELT(UMATCH, g));
      dw_sz = dw_size_ptr[g];
    }

    const int h = (flips_ptr[g] ? otherh : k);
    const int tw_h_offset = (gobsg > 0) ? (tw_ptr[h] * dw_sz) : 0;
    const int ndonors = kndonors_ptr[g];
    const int g_off = g * offset;
    const double sf_prev = sumfors_ptr[g - 1];
    double invsum = 0.0;

    for (int djk = 0; djk < ndonors; djk++) {
      const int jk = donates_ptr[g_off + djk];
      const int jl = lbl[jk];
      double tmp = sf_prev * backs_ptr[g * maxdonors + djk] * trans_ptr[jl * 2];
      if (gobsg > 0) {
        const int glk = umatch_ptr[tw_h_offset + dw_ptr[jk]];
        tmp *= mutmat_ptr[maxmiss1 * glk + (gobsg - glk)];
      }
      unscaled_row[djk] = tmp;
      invsum += tmp;
    }

    if (invsum < 1.0e-32) invsum = 1.0e-32;
    invsum = 1.0 / invsum;
    double* sw_row = switches_ptr + g * NUMP;
    for (int djk = 0; djk < ndonors; djk++) {
      const int jk = donates_ptr[g_off + djk];
      sw_row[jk] += unscaled_row[djk] * invsum;
    }
  }

  List ret;
  ret["switches"] = switches;
  return wrap(ret);
}
