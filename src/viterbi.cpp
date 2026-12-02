// this performs the Viterbi algorithm on the MOSAIC HMM
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
List cppviterbi(int k, int NUMA, int maxdonors, bool THIN, int NUMP, int kLL, int L,
    int G, NumericVector transitions, List UMATCH, int max_umatch_size, List dw, List tw,
    IntegerVector gobs, NumericVector mutmat, int maxmiss, NumericVector initProb,
    IntegerVector label, IntegerVector kndonors, IntegerVector donates,
    IntegerVector donatesl, IntegerVector flips)
{
  (void)NUMA;
  (void)max_umatch_size;
  if (G <= 0) {
    List empty_ret;
    empty_ret["anc"] = IntegerVector(0);
    empty_ret["donor"] = IntegerVector(0);
    empty_ret["panel"] = IntegerVector(0);
    empty_ret["logprob"] = NA_REAL;
    return wrap(empty_ret);
  }

  const double NEG_INF = -std::numeric_limits<double>::infinity();
  int offset = (THIN ? maxdonors : 0); // setting offset=0 for maxdonors==NUMP => use single vector of donors
  int maxmiss1 = maxmiss + 1; // the +1 is to make room for the zero
  int S = L * maxdonors;

  int otherh = ((k % 2) ? k + 1 : k - 1);
  k = k - 1;
  otherh = otherh - 1; // move to c++ indexing

  List ldw_w = as<List>(dw["w"]);
  List ltw_w = as<List>(tw["w"]);
  IntegerVector dw_size = as<IntegerVector>(dw["size"]);
  IntegerVector dw_w;
  IntegerVector tw_w;
  IntegerVector umatch;

  // local 0-indexed copy of label to avoid mutating caller's R vector
  std::vector<int> lbl(NUMP);
  for (int lk = 0; lk < NUMP; lk++) {
    lbl[lk] = label[lk] - 1;
  }

  // precompute log probabilities for transitions, emissions, and initial distribution
  std::vector<double> log_trans(transitions.size());
  for (R_xlen_t idx = 0; idx < transitions.size(); idx++) {
    double p = transitions[idx];
    log_trans[idx] = (p > 0.0) ? std::log(p) : NEG_INF;
  }
  std::vector<double> log_mutmat(mutmat.size());
  for (R_xlen_t idx = 0; idx < mutmat.size(); idx++) {
    double p = mutmat[idx];
    log_mutmat[idx] = (p > 0.0) ? std::log(p) : NEG_INF;
  }
  std::vector<double> log_init(initProb.size());
  for (R_xlen_t idx = 0; idx < initProb.size(); idx++) {
    double p = initProb[idx];
    log_init[idx] = (p > 0.0) ? std::log(p) : NEG_INF;
  }

  std::vector<double> prev_score(S, NEG_INF);
  std::vector<double> curr_score(S, NEG_INF);
  std::vector<int> backptr(static_cast<std::size_t>(G) * static_cast<std::size_t>(S), -1);

  std::vector<double> best1_val(L);
  std::vector<double> best2_val(L);
  std::vector<int> best1_dlk(L);
  std::vector<int> best2_dlk(L);

  // initialization at g = 0
  int h = (flips[0] ? otherh : k);
  int ndonors = kndonors[0];
  int gobs0 = gobs[0];
  if (gobs0 > 0) {
    dw_w = as<IntegerVector>(ldw_w[0]);
    tw_w = as<IntegerVector>(ltw_w[0]);
    umatch = as<IntegerVector>(UMATCH[0]);
  }
  for (int dlk = 0; dlk < ndonors; dlk++) {
    int lk = donates[dlk];
    int llk = lbl[lk];
    int glk = 0;
    if (gobs0 > 0) {
      int gum = (tw_w[h]) * dw_size[0] + dw_w[lk];
      glk = umatch[gum];
    }
    for (int l = 0; l < L; l++) {
      double score = log_init[l * kLL + llk];
      if (gobs0 > 0 && score > NEG_INF) {
        score += log_mutmat[maxmiss1 * L * glk + L * (gobs0 - glk) + l];
      }
      prev_score[l * maxdonors + dlk] = score;
    }
  }

  // recursion for g = 1 .. G-1
  for (int g = 1; g < G; g++) {
    int prev_ndonors = kndonors[g - 1];
    // find top-2 previous donor scores per ancestry for O(L * ndonors) exact max over switches
    for (int i = 0; i < L; i++) {
      double b1 = NEG_INF, b2 = NEG_INF;
      int d1 = -1, d2 = -1;
      int im = i * maxdonors;
      for (int d = 0; d < prev_ndonors; d++) {
        double val = prev_score[im + d];
        if (val > b1) {
          b2 = b1; d2 = d1;
          b1 = val; d1 = d;
        } else if (val > b2) {
          b2 = val; d2 = d;
        }
      }
      best1_val[i] = b1; best1_dlk[i] = d1;
      best2_val[i] = b2; best2_dlk[i] = d2;
    }

    h = (flips[g] ? otherh : k);
    ndonors = kndonors[g];
    int gobsg = gobs[g];
    if (gobsg > 0) {
      dw_w = as<IntegerVector>(ldw_w[g]);
      tw_w = as<IntegerVector>(ltw_w[g]);
      umatch = as<IntegerVector>(UMATCH[g]);
    }
    std::fill(curr_score.begin(), curr_score.end(), NEG_INF);
    std::size_t g_base = static_cast<std::size_t>(g) * static_cast<std::size_t>(S);

    for (int dlk = 0; dlk < ndonors; dlk++) {
      int dg = g * offset + dlk;
      int lk = donates[dg];
      int llk = lbl[lk];
      int lk2 = donatesl[dg];
      bool has_same = (lk2 != -1 && lk2 < prev_ndonors);
      int glk = 0;
      if (gobsg > 0) {
        int gum = (tw_w[h]) * dw_size[g] + dw_w[lk];
        glk = umatch[gum];
      }
      for (int l = 0; l < L; l++) {
        int lkl = 2 * L * (llk * L + l); // transition index
        double best_val = NEG_INF;
        int best_prev = -1;
        for (int i = 0; i < L; i++) {
          int ilk = lkl + i; // switch transition index (kn=0)
          int sw_dlk = (best1_dlk[i] != lk2) ? best1_dlk[i] : best2_dlk[i];
          if (sw_dlk != -1) {
            double sw_prev = (best1_dlk[i] != lk2) ? best1_val[i] : best2_val[i];
            double cand = sw_prev + log_trans[ilk];
            if (cand > best_val) {
              best_val = cand;
              best_prev = i * maxdonors + sw_dlk;
            }
          }
          if (has_same) {
            double same_prev = prev_score[i * maxdonors + lk2];
            if (same_prev > NEG_INF) {
              double cand = same_prev + log_trans[ilk + L]; // same-hap transition index (kn=1)
              if (cand > best_val) {
                best_val = cand;
                best_prev = i * maxdonors + lk2;
              }
            }
          }
        }
        if (gobsg > 0 && best_val > NEG_INF) {
          best_val += log_mutmat[maxmiss1 * L * glk + L * (gobsg - glk) + l];
        }
        int state = l * maxdonors + dlk;
        curr_score[state] = best_val;
        backptr[g_base + static_cast<std::size_t>(state)] = best_prev;
      }
    }
    prev_score.swap(curr_score);
  }

  // termination at g = G - 1
  int last_ndonors = kndonors[G - 1];
  double best_logprob = NEG_INF;
  int best_state = 0;
  for (int l = 0; l < L; l++) {
    int lm = l * maxdonors;
    for (int dlk = 0; dlk < last_ndonors; dlk++) {
      double val = prev_score[lm + dlk];
      if (val > best_logprob) {
        best_logprob = val;
        best_state = lm + dlk;
      }
    }
  }

  // backtracking from g = G - 1 down to 0
  IntegerVector anc(G);
  IntegerVector donor(G);
  IntegerVector panel(G);
  int state = best_state;
  for (int g = G - 1; g >= 0; g--) {
    int l = state / maxdonors;
    int dlk = state % maxdonors;
    int lk = donates[g * offset + dlk];
    anc[g] = l + 1;        // 1-indexed for R
    donor[g] = lk + 1;     // 1-indexed for R
    panel[g] = lbl[lk] + 1; // 1-indexed for R
    if (g > 0) {
      int prev_state = backptr[static_cast<std::size_t>(g) * static_cast<std::size_t>(S) + static_cast<std::size_t>(state)];
      state = (prev_state >= 0) ? prev_state : 0;
    }
  }

  List ret;
  ret["anc"] = anc;
  ret["donor"] = donor;
  ret["panel"] = panel;
  ret["logprob"] = best_logprob;
  return wrap(ret);
}
