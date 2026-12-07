// this performs the forward algorithm on the MOSAIC HMM
#include <vector>
#include <algorithm>
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
void cppforward(int k, int NUMA, int maxdonors, bool THIN, int NUMP, int kLL, int L, int gl, int gu,
    int G, NumericVector transitions, List UMATCH, int max_umatch_size, List dw, List tw, IntegerVector gobs, NumericVector mutmat, int maxmiss,
    NumericVector initProb, IntegerVector label, IntegerVector kndonors, IntegerVector donates, IntegerVector donatesl,
    IntegerVector flips, NumericVector fors, NumericVector sumfors, NumericVector scalefactor)
{
  (void)NUMA;
  (void)max_umatch_size;
  (void)G;
  const int offset = (THIN ? maxdonors : 0); // setting offset=0 for maxdonors==NUMP => use single vector of donors
  const int maxmiss1 = maxmiss + 1;          // the +1 is to make room for the zero
  const int stride_g = maxdonors * L;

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
  const double* init_ptr = REAL(initProb);
  const int* gobs_ptr = INTEGER(gobs);
  const int* kndonors_ptr = INTEGER(kndonors);
  const int* donates_ptr = INTEGER(donates);
  const int* donatesl_ptr = INTEGER(donatesl);
  const int* flips_ptr = INTEGER(flips);
  double* fors_ptr = REAL(fors);
  double* sumfors_ptr = REAL(sumfors);
  double* scale_ptr = REAL(scalefactor);

  // Precomputed switch contribution per (panel, dest ancestry) at each gridpoint
  std::vector<double> switch_sum(kLL * L);

  if (gl == 0) {
    const int h = (flips_ptr[0] ? otherh : k);
    const int gobsg = gobs_ptr[0];
    const int* dw_ptr = nullptr;
    const int* tw_ptr = nullptr;
    const int* umatch_ptr = nullptr;
    int dw_sz = 0;
    if (gobsg > 0) {
      dw_ptr = INTEGER(VECTOR_ELT(ldw_w, 0));
      tw_ptr = INTEGER(VECTOR_ELT(ltw_w, 0));
      umatch_ptr = INTEGER(VECTOR_ELT(UMATCH, 0));
      dw_sz = dw_size_ptr[0];
    }
    const int ndonors = kndonors_ptr[0];
    std::fill(fors_ptr, fors_ptr + stride_g, 0.0);

    double tmpsum = 0.0;
    const int tw_h_offset = (gobsg > 0) ? (tw_ptr[h] * dw_sz) : 0;
    for (int dlk = 0; dlk < ndonors; dlk++) {
      const int lk = donates_ptr[dlk];
      const int llk = lbl[lk];
      int glk = 0;
      int mut_base = 0;
      if (gobsg > 0) {
        glk = umatch_ptr[tw_h_offset + dw_ptr[lk]];
        mut_base = maxmiss1 * L * glk + L * (gobsg - glk);
      }
      for (int l = 0; l < L; l++) {
        double val = init_ptr[l * kLL + llk];
        if (gobsg > 0) {
          val *= mutmat_ptr[mut_base + l];
        }
        fors_ptr[l * maxdonors + dlk] = val;
        tmpsum += val;
      }
    }
    const double sf = (tmpsum > 0.0) ? (1.0 / tmpsum) : 1.0;
    scale_ptr[0] = sf;
    for (int l = 0; l < L; l++) {
      double s_l = 0.0;
      double* fl = fors_ptr + l * maxdonors;
      for (int dlk = 0; dlk < ndonors; dlk++) {
        fl[dlk] *= sf;
        s_l += fl[dlk];
      }
      sumfors_ptr[l] = s_l;
    }
    gl = 1;
  }

  for (int g = gl; g < gu; g++) {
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

    const int prev_ndonors = kndonors_ptr[g - 1];
    const int ndonors = kndonors_ptr[g];
    const int gm = g * stride_g;
    const int prev_gm = gm - stride_g;
    const int h = (flips_ptr[g] ? otherh : k);
    const double* prev_sumfors = sumfors_ptr + (g - 1) * L;

    // Precompute O(kLL * L^2) switch term once per gridpoint
    for (int llk = 0; llk < kLL; llk++) {
      for (int l = 0; l < L; l++) {
        const int lkl = 2 * L * (llk * L + l);
        double sw = 0.0;
        for (int i = 0; i < L; i++) {
          sw += prev_sumfors[i] * trans_ptr[lkl + i];
        }
        switch_sum[llk * L + l] = sw;
      }
    }

    // Ensure unused donor slots stay zeroed (critical if fors is reused in place)
    if (ndonors < maxdonors) {
      for (int l = 0; l < L; l++) {
        std::fill(fors_ptr + gm + l * maxdonors + ndonors,
                  fors_ptr + gm + (l + 1) * maxdonors, 0.0);
      }
    }

    double tmpsum = 0.0;
    const int tw_h_offset = (gobsg > 0) ? (tw_ptr[h] * dw_sz) : 0;
    const int g_off = g * offset;

    for (int dlk = 0; dlk < ndonors; dlk++) {
      const int dg = g_off + dlk;
      const int lk = donates_ptr[dg];
      const int llk = lbl[lk];
      const int lk2 = donatesl_ptr[dg];
      const bool has_same = (lk2 != -1 && lk2 < prev_ndonors);

      int glk = 0;
      int mut_base = 0;
      if (gobsg > 0) {
        glk = umatch_ptr[tw_h_offset + dw_ptr[lk]];
        mut_base = maxmiss1 * L * glk + L * (gobsg - glk);
      }

      const double* sw_panel = switch_sum.data() + llk * L;
      for (int l = 0; l < L; l++) {
        double tmpsum2 = sw_panel[l];
        if (has_same) {
          // For i != l, transitions[i, TRUE, l, llk] == transitions[i, FALSE, l, llk],
          // so only i == l has a non-zero same-haplotype adjustment.
          const int ilk = 2 * L * (llk * L + l) + l;
          tmpsum2 += fors_ptr[prev_gm + l * maxdonors + lk2] *
                     (trans_ptr[ilk + L] - trans_ptr[ilk]);
        }
        if (gobsg > 0) {
          tmpsum2 *= mutmat_ptr[mut_base + l];
        }
        if (tmpsum2 < 1.0e-32) tmpsum2 = 1.0e-32;
        fors_ptr[gm + l * maxdonors + dlk] = tmpsum2;
        tmpsum += tmpsum2;
      }
    }

    const double sf = (tmpsum > 0.0) ? (1.0 / tmpsum) : 1.0;
    scale_ptr[g] = sf;
    double* cur_sumfors = sumfors_ptr + g * L;
    for (int l = 0; l < L; l++) {
      double s_l = 0.0;
      double* fl = fors_ptr + gm + l * maxdonors;
      for (int dlk = 0; dlk < ndonors; dlk++) {
        fl[dlk] *= sf;
        s_l += fl[dlk];
      }
      cur_sumfors[l] = s_l;
    }
  }
}
