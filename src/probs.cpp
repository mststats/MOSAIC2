// calculate the probability of various switch types along the genome based on MOSAIC fit
#include <vector>
#include <algorithm>
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
List cppprobs(int k, int NUMA, int maxdonors, bool THIN, int L, int kLL, int NN, int NUMP, int G, IntegerVector label, NumericVector fors,
    NumericVector sumfors, NumericVector backs, NumericVector transitions, IntegerVector flips, NumericVector mutmat, int maxmiss,
    List UMATCH, int max_umatch_size, List dw, List tw, IntegerVector gobs, IntegerVector kndonors, IntegerVector donates, IntegerVector donatesl)
{
  (void)NUMA;
  (void)NN;
  (void)max_umatch_size;
  const int offset = (THIN ? maxdonors : 0); // setting offset=0 for maxdonors==NUMP => use single vector of donors
  const int maxmiss1 = maxmiss + 1;          // the +1 is to make room for the zero
  const int stride_g = maxdonors * L;

  IntegerVector dim(3);
  dim[0] = L;
  dim[1] = kLL;
  dim[2] = L;
  Dimension d(dim);
  NumericVector switches(d); // scaled probs definitely switching i.e. to other hap
  NumericVector errors(L);   // counts of errors in copying
  NumericVector hits(L);     // counts of hits in copying

  IntegerVector dims(2);
  dims[0] = NUMP;
  dims[1] = L;
  Dimension ds(dims);
  NumericVector self(ds); // scaled probs perhaps switching i.e. same hap and anc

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

  const double* fors_ptr = REAL(fors);
  const double* sumfors_ptr = REAL(sumfors);
  const double* backs_ptr = REAL(backs);
  const double* trans_ptr = REAL(transitions);
  const double* mutmat_ptr = REAL(mutmat);
  const int* flips_ptr = INTEGER(flips);
  const int* gobs_ptr = INTEGER(gobs);
  const int* kndonors_ptr = INTEGER(kndonors);
  const int* donates_ptr = INTEGER(donates);
  const int* donatesl_ptr = INTEGER(donatesl);

  double* switches_ptr = REAL(switches);
  double* self_ptr = REAL(self);
  double* errors_ptr = REAL(errors);
  double* hits_ptr = REAL(hits);

  std::vector<double> unscaledswitches(L * kLL * L);
  std::vector<double> unscaledself_djk(L * maxdonors);
  std::vector<double> be_g(L * maxdonors);
  std::vector<double> panel_be(kLL * L);
  std::vector<int> glk_g(maxdonors);
  std::vector<double> tmperrors(L);
  std::vector<double> tmphits(L);

  // Include g = 0 emissions in errors and hits for exact theta EM updates
  if (G > 0 && gobs_ptr[0] > 0) {
    const int gobsg = gobs_ptr[0];
    const int* dw_ptr = INTEGER(VECTOR_ELT(ldw_w, 0));
    const int* tw_ptr = INTEGER(VECTOR_ELT(ltw_w, 0));
    const int* umatch_ptr = INTEGER(VECTOR_ELT(UMATCH, 0));
    const int dw_sz = dw_size_ptr[0];
    const int h = (flips_ptr[0] ? otherh : k);
    const int tw_h_offset = tw_ptr[h] * dw_sz;
    const int ndonors = kndonors_ptr[0];

    std::fill(tmperrors.begin(), tmperrors.end(), 0.0);
    std::fill(tmphits.begin(), tmphits.end(), 0.0);
    double ginvsum = 0.0;
    for (int djk = 0; djk < ndonors; djk++) {
      const int jk = donates_ptr[djk];
      const int glk = umatch_ptr[tw_h_offset + dw_ptr[jk]];
      for (int ia = 0; ia < L; ia++) {
        const double post = fors_ptr[ia * maxdonors + djk] * backs_ptr[ia * maxdonors + djk];
        ginvsum += post;
        tmperrors[ia] += post * (gobsg - glk);
        tmphits[ia] += post * glk;
      }
    }
    if (ginvsum < 1.0e-32) ginvsum = 1.0e-32;
    ginvsum = 1.0 / ginvsum;
    for (int ia = 0; ia < L; ia++) {
      errors_ptr[ia] += tmperrors[ia] * ginvsum;
      hits_ptr[ia] += tmphits[ia] * ginvsum;
    }
  }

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
    const int prev_ndonors = kndonors_ptr[g - 1];
    const int gm = g * stride_g;
    const int prev_gm = gm - stride_g;
    const int g_off = g * offset;
    const double* prev_sumfors = sumfors_ptr + (g - 1) * L;

    // Step 1: O(ndonors * L) compute backs * emissions and aggregate by (panel, dest ancestry)
    std::fill(panel_be.begin(), panel_be.end(), 0.0);
    for (int djk = 0; djk < ndonors; djk++) {
      const int jk = donates_ptr[g_off + djk];
      const int jl = lbl[jk];
      int glk = 0;
      int mut_base = 0;
      if (gobsg > 0) {
        glk = umatch_ptr[tw_h_offset + dw_ptr[jk]];
        glk_g[djk] = glk;
        mut_base = maxmiss1 * L * glk + L * (gobsg - glk);
      }
      double* pbe = panel_be.data() + jl * L;
      for (int ja = 0; ja < L; ja++) {
        const double em = (gobsg > 0) ? mutmat_ptr[mut_base + ja] : 1.0;
        const double be = backs_ptr[gm + ja * maxdonors + djk] * em;
        be_g[ja * maxdonors + djk] = be;
        pbe[ja] += be;
      }
    }

    // Step 2: O(kLL * L^2) switch probabilities (includes switch-to-self, removed below)
    double invsum = 0.0;
    for (int ja = 0; ja < L; ja++) {
      for (int jl = 0; jl < kLL; jl++) {
        const double pbe = panel_be[jl * L + ja];
        const int t_base = jl * L * 2 * L + ja * 2 * L;
        const int sw_base = ja * kLL * L + jl * L;
        for (int ia = 0; ia < L; ia++) {
          const double val = prev_sumfors[ia] * pbe * trans_ptr[t_base + ia];
          unscaledswitches[sw_base + ia] = val;
          invsum += val;
        }
      }
    }

    // Step 3: O(ndonors * L) self transitions + emission posterior counts
    double ginvsum = 0.0;
    std::fill(tmperrors.begin(), tmperrors.end(), 0.0);
    std::fill(tmphits.begin(), tmphits.end(), 0.0);
    for (int djk = 0; djk < ndonors; djk++) {
      const int dg = g_off + djk;
      const int jk = donates_ptr[dg];
      const int jl = lbl[jk];
      const int jk2 = donatesl_ptr[dg];
      const bool has_same = (jk2 != -1 && jk2 < prev_ndonors);
      const int glk = (gobsg > 0) ? glk_g[djk] : 0;

      for (int ia = 0; ia < L; ia++) {
        if (has_same) {
          const double tmp_self = fors_ptr[prev_gm + ia * maxdonors + jk2] * be_g[ia * maxdonors + djk];
          const int t_idx = jl * L * 2 * L + ia * 2 * L + ia;
          const double sw_self = tmp_self * trans_ptr[t_idx];
          const double stay_self = tmp_self * trans_ptr[t_idx + L];
          unscaledswitches[ia * kLL * L + jl * L + ia] -= sw_self;
          invsum -= sw_self;
          unscaledself_djk[ia * maxdonors + djk] = stay_self;
          invsum += stay_self;
        } else {
          unscaledself_djk[ia * maxdonors + djk] = 0.0;
        }
        const double post = fors_ptr[gm + ia * maxdonors + djk] * backs_ptr[gm + ia * maxdonors + djk];
        ginvsum += post;
        if (gobsg > 0) {
          tmperrors[ia] += post * (gobsg - glk);
          tmphits[ia] += post * glk;
        }
      }
    }

    if (invsum < 1.0e-32) invsum = 1.0e-32;
    if (ginvsum < 1.0e-32) ginvsum = 1.0e-32;
    invsum = 1.0 / invsum;
    ginvsum = 1.0 / ginvsum;

    const int n_sw = L * kLL * L;
    for (int idx = 0; idx < n_sw; idx++) {
      switches_ptr[idx] += unscaledswitches[idx] * invsum;
    }
    for (int ia = 0; ia < L; ia++) {
      double* self_ia = self_ptr + ia * NUMP;
      const double* uself_ia = unscaledself_djk.data() + ia * maxdonors;
      for (int djk = 0; djk < ndonors; djk++) {
        const int jk = donates_ptr[g_off + djk];
        self_ia[jk] += uself_ia[djk] * invsum;
      }
      errors_ptr[ia] += tmperrors[ia] * ginvsum;
      hits_ptr[ia] += tmphits[ia] * ginvsum;
    }
  }

  List ret;
  ret["switches"] = switches;
  ret["self"] = self;
  ret["errors"] = errors;
  ret["hits"] = hits;
  return wrap(ret);
}
