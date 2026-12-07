// this performs the backward algorithm on the MOSAIC HMM
#include <vector>
#include <algorithm>
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
void cppbackward(int k, int NUMA, int maxdonors, bool THIN, int NUMP, int L, int gl, int gu,
    int G, NumericVector transitions, List UMATCH, int max_umatch_size, List dw, List tw, IntegerVector gobs, NumericVector mutmat, int maxmiss,
    IntegerVector label, IntegerVector kndonors, IntegerVector donates, IntegerVector donatesr,
    IntegerVector flips, NumericVector backs, NumericVector scalefactor)
{
  (void)NUMA;
  (void)max_umatch_size;
  const int offset = (THIN ? maxdonors : 0); // setting offset=0 for maxdonors==NUMP => use single vector of donors
  const int maxmiss1 = maxmiss + 1;          // the +1 is to make room for the zero
  const int stride_g = maxdonors * L;
  const int NNL = NUMP * L;
  const int kLL = static_cast<int>(transitions.size() / (2 * L * L));

  int otherh = ((k % 2) ? k + 1 : k - 1);
  k = k - 1;
  otherh = otherh - 1; // move to c++ indexing

  List ldw_w = as<List>(dw["w"]);
  List ltw_w = as<List>(tw["w"]);
  const int* dw_size_ptr = INTEGER(dw["size"]);

  // Local 0-indexed copy of label to avoid mutating caller's R vector
  std::vector<int> lbl(NUMP);
  const int* label_ptr = INTEGER(label);
  for (int lk = 0; lk < NUMP; lk++) {
    lbl[lk] = label_ptr[lk] - 1;
  }

  const double* trans_ptr = REAL(transitions);
  const double* mutmat_ptr = REAL(mutmat);
  const int* gobs_ptr = INTEGER(gobs);
  const int* kndonors_ptr = INTEGER(kndonors);
  const int* donates_ptr = INTEGER(donates);
  const int* donatesr_ptr = INTEGER(donatesr);
  const int* flips_ptr = INTEGER(flips);
  double* backs_ptr = REAL(backs);
  double* scale_ptr = REAL(scalefactor);

  std::vector<double> em_g(L * maxdonors);
  std::vector<double> panel_be(kLL * L);
  std::vector<double> row_switch_sum(L);

  if (gu == G) {
    const int g = gu - 1;
    const int gm = g * stride_g;
    const int ndonors = kndonors_ptr[g];
    std::fill(backs_ptr + gm, backs_ptr + gm + stride_g, 0.0);
    for (int l = 0; l < L; l++) {
      double* bl = backs_ptr + gm + l * maxdonors;
      for (int dlk = 0; dlk < ndonors; dlk++) {
        bl[dlk] = 1.0;
      }
    }
    scale_ptr[g] = 1.0 / static_cast<double>(NNL);
  }

  for (int g = gu - 1; g > gl; g--) {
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

    const int gm = g * stride_g;
    const int prev_gm = gm - stride_g;
    const int next_ndonors = kndonors_ptr[g];
    const int prev_ndonors = kndonors_ptr[g - 1];
    const int h = (flips_ptr[g] ? otherh : k);
    const int tw_h_offset = (gobsg > 0) ? (tw_ptr[h] * dw_sz) : 0;
    const int g_off = g * offset;

    std::fill(panel_be.begin(), panel_be.end(), 0.0);

    // Step 1: O(next_ndonors * L) accumulation of backs * emissions per (panel, dest ancestry)
    for (int dlk = 0; dlk < next_ndonors; dlk++) {
      const int lk = donates_ptr[g_off + dlk];
      const int llk = lbl[lk];
      int glk = 0;
      int mut_base = 0;
      if (gobsg > 0) {
        glk = umatch_ptr[tw_h_offset + dw_ptr[lk]];
        mut_base = maxmiss1 * L * glk + L * (gobsg - glk);
      }
      double* pbe = panel_be.data() + llk * L;
      for (int i = 0; i < L; i++) {
        const double em = (gobsg == 0) ? 1.0 : mutmat_ptr[mut_base + i];
        em_g[i * maxdonors + dlk] = em;
        pbe[i] += backs_ptr[gm + i * maxdonors + dlk] * em;
      }
    }

    // Step 2: O(kLL * L^2) total switch contribution per source ancestry l
    for (int l = 0; l < L; l++) {
      double rsw = 0.0;
      for (int llk = 0; llk < kLL; llk++) {
        const double* pbe = panel_be.data() + llk * L;
        for (int i = 0; i < L; i++) {
          rsw += pbe[i] * trans_ptr[2 * L * (llk * L + i) + l];
        }
      }
      row_switch_sum[l] = rsw;
    }

    // Ensure unused donor slots stay zeroed
    if (prev_ndonors < maxdonors) {
      for (int l = 0; l < L; l++) {
        std::fill(backs_ptr + prev_gm + l * maxdonors + prev_ndonors,
                  backs_ptr + prev_gm + (l + 1) * maxdonors, 0.0);
      }
    }

    // Step 3: O(prev_ndonors * L) update for g - 1
    double tmpsum = 0.0;
    const int prev_g_off = (g - 1) * offset;
    for (int dlk = 0; dlk < prev_ndonors; dlk++) {
      const int dg = prev_g_off + dlk;
      const int lk = donates_ptr[dg];
      const int llk = lbl[lk];
      const int lk2 = donatesr_ptr[dg];
      const bool has_same = (lk2 != -1 && lk2 < next_ndonors);

      for (int l = 0; l < L; l++) {
        double tmpsum2 = row_switch_sum[l];
        if (has_same) {
          // For i != l, transitions[l, TRUE, i, llk] == transitions[l, FALSE, i, llk],
          // so only i == l has a non-zero same-haplotype adjustment.
          const int ilk = 2 * L * (llk * L + l) + l;
          tmpsum2 += backs_ptr[gm + l * maxdonors + lk2] *
                     (trans_ptr[ilk + L] - trans_ptr[ilk]) *
                     em_g[l * maxdonors + lk2];
        }
        if (tmpsum2 < 1.0e-32) tmpsum2 = 1.0e-32;
        backs_ptr[prev_gm + l * maxdonors + dlk] = tmpsum2;
        tmpsum += tmpsum2;
      }
    }

    const double sf = (tmpsum > 0.0) ? (1.0 / tmpsum) : 1.0;
    scale_ptr[g - 1] = sf;
    for (int l = 0; l < L; l++) {
      double* bl = backs_ptr + prev_gm + l * maxdonors;
      for (int dlk = 0; dlk < prev_ndonors; dlk++) {
        bl[dlk] *= sf;
      }
    }
  }
}
