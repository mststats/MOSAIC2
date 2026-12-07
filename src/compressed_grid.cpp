// Functions to read genotype files, compress genomes to an evenly spaced (in genetic distance) grid,
// and compute unique haplotype match matrices without 32-bit overflow or missing-data hash collisions.
#include <cstddef>
#include <fstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
IntegerMatrix cpp_read_genofile(std::string filename, IntegerVector locs, int col_start = 1, int max_cols = -1)
{
  std::ifstream infile(filename.c_str());
  if (!infile.is_open()) {
    stop("Cannot open genotype file: " + filename);
  }

  std::vector<std::string> lines;
  std::string line;
  while (std::getline(infile, line)) {
    while (!line.empty() && (line.back() == '\r' || line.back() == '\n' || line.back() == ' ' || line.back() == '\t')) {
      line.pop_back();
    }
    if (!line.empty()) {
      lines.push_back(std::move(line));
    }
  }
  infile.close();

  const std::size_t total_rows = lines.size();
  if (total_rows == 0) {
    return IntegerMatrix(0, 0);
  }

  const int total_cols = static_cast<int>(lines[0].size());
  const int c0 = (col_start > 1) ? (col_start - 1) : 0;
  if (c0 >= total_cols) {
    stop("col_start exceeds number of haplotypes in file: " + filename);
  }
  int ncols = total_cols - c0;
  if (max_cols >= 0 && max_cols < ncols) {
    ncols = max_cols;
  }

  const bool use_all = (locs.size() == 0);
  const std::size_t nrows = use_all ? total_rows : static_cast<std::size_t>(locs.size());
  IntegerMatrix out(static_cast<int>(nrows), ncols);
  int* out_ptr = INTEGER(out);
  const int* locs_ptr = use_all ? nullptr : INTEGER(locs);

  for (std::size_t r = 0; r < nrows; r++) {
    const std::size_t src_r = use_all ? r : static_cast<std::size_t>(locs_ptr[r] - 1);
    if (src_r >= total_rows) {
      stop("SNP index out of bounds while reading: " + filename);
    }
    const std::string& row_str = lines[src_r];
    if (static_cast<int>(row_str.size()) < c0 + ncols) {
      stop("Inconsistent line width in genotype file: " + filename);
    }
    for (int j = 0; j < ncols; j++) {
      const char ch = row_str[static_cast<std::size_t>(c0 + j)];
      int val = NA_INTEGER;
      if (ch == '0') val = 0;
      else if (ch == '1') val = 1;
      out_ptr[static_cast<std::size_t>(j) * nrows + r] = val;
    }
  }
  return out;
}

// [[Rcpp::export]]
List cpp_unique_haps_mat(IntegerMatrix H, int G, IntegerVector gmap)
{
  const int S = H.nrow();
  const int N = H.ncol();
  const int* H_ptr = INTEGER(H);
  const int* gmap_ptr = INTEGER(gmap);

  std::vector<std::vector<int>> g_snps(G);
  for (int s = 0; s < S; s++) {
    const int g = gmap_ptr[s];
    if (g >= 0 && g < G) {
      g_snps[g].push_back(s);
    }
  }

  List w(G);
  List u(G);
  IntegerVector size(G);
  std::string key;

  for (int g = 0; g < G; g++) {
    const std::vector<int>& snps_g = g_snps[g];
    const int nobs = static_cast<int>(snps_g.size());
    if (nobs == 0) {
      IntegerVector wg(N, 0);
      List ug(1);
      ug[0] = IntegerVector(0);
      w[g] = wg;
      u[g] = ug;
      size[g] = 1;
    } else {
      std::unordered_map<std::string, int> seen;
      seen.reserve(static_cast<std::size_t>(N));
      IntegerVector wg(N);
      int* wg_ptr = INTEGER(wg);
      std::vector<IntegerVector> ug_vec;
      key.resize(static_cast<std::size_t>(nobs));

      for (int j = 0; j < N; j++) {
        const int* col = H_ptr + static_cast<std::size_t>(j) * static_cast<std::size_t>(S);
        for (int m = 0; m < nobs; m++) {
          const int v = col[snps_g[m]];
          key[static_cast<std::size_t>(m)] = (v == 0) ? '0' : ((v == 1) ? '1' : '?');
        }
        auto it = seen.find(key);
        if (it != seen.end()) {
          wg_ptr[j] = it->second;
        } else {
          const int id = static_cast<int>(ug_vec.size());
          seen.emplace(key, id);
          IntegerVector obs(nobs);
          int* obs_ptr = INTEGER(obs);
          for (int m = 0; m < nobs; m++) {
            obs_ptr[m] = col[snps_g[m]];
          }
          ug_vec.push_back(obs);
          wg_ptr[j] = id;
        }
      }

      const int nu = static_cast<int>(ug_vec.size());
      List ug(nu);
      for (int i = 0; i < nu; i++) {
        ug[i] = ug_vec[i];
      }
      w[g] = wg;
      u[g] = ug;
      size[g] = nu;
    }
  }

  List ret;
  ret["w"] = w;
  ret["u"] = u;
  ret["size"] = size;
  return ret;
}

// [[Rcpp::export]]
List cpp_create_umatch(List dw_u, List tw_u, int G)
{
  List res(G);
  for (int g = 0; g < G; g++) {
    List du = as<List>(dw_u[g]);
    List tu = as<List>(tw_u[g]);
    const int nd = du.size();
    const int nt = tu.size();
    if (nd == 0 || nt == 0) {
      res[g] = IntegerMatrix(1, 1);
      continue;
    }
    const int nobs = as<IntegerVector>(du[0]).size();
    if (nobs == 0) {
      res[g] = IntegerMatrix(1, 1);
      continue;
    }

    std::vector<const int*> d_ptrs(nd);
    std::vector<const int*> t_ptrs(nt);
    for (int i = 0; i < nd; i++) d_ptrs[i] = INTEGER(VECTOR_ELT(du, i));
    for (int j = 0; j < nt; j++) t_ptrs[j] = INTEGER(VECTOR_ELT(tu, j));

    IntegerMatrix mat(nd, nt);
    int* mat_ptr = INTEGER(mat);
    for (int j = 0; j < nt; j++) {
      const int* tp = t_ptrs[j];
      int* col_ptr = mat_ptr + j * nd;
      for (int i = 0; i < nd; i++) {
        const int* dp = d_ptrs[i];
        int matches = 0;
        for (int s = 0; s < nobs; s++) {
          const int dv = dp[s];
          const int tv = tp[s];
          if (dv != NA_INTEGER && tv != NA_INTEGER && dv == tv) {
            matches++;
          }
        }
        col_ptr[i] = matches;
      }
    }
    res[g] = mat;
  }
  return res;
}

// Backwards-compatible incremental haplotype compression using exact string keys
// (fixes 32-bit int overflow for >= 31 SNPs/gridpoint and NA_INTEGER hash collisions).
// [[Rcpp::export]]
List cpp_unique_haps(IntegerVector Y, int k, int S, int G, IntegerVector gmap, int maxgmap, List uhaps)
{
  (void)maxgmap;
  const int* Y_ptr = INTEGER(Y);
  const int* gmap_ptr = INTEGER(gmap);

  std::vector<std::vector<int>> g_snps(G);
  for (int s = 0; s < S; s++) {
    const int g = gmap_ptr[s];
    if (g >= 0 && g < G) {
      g_snps[g].push_back(s);
    }
  }

  List u;
  List w;
  List du;
  IntegerVector size;
  std::string key;

  if (k == 1) {
    u = List(G);
    w = List(G);
    du = List(G);
    size = IntegerVector(G);
    for (int g = 0; g < G; g++) {
      const std::vector<int>& snps_g = g_snps[g];
      const int nobs = static_cast<int>(snps_g.size());
      IntegerVector obs(nobs);
      key.resize(static_cast<std::size_t>(nobs));
      for (int m = 0; m < nobs; m++) {
        const int v = Y_ptr[snps_g[m]];
        obs[m] = v;
        key[static_cast<std::size_t>(m)] = (v == 0) ? '0' : ((v == 1) ? '1' : '?');
      }
      List ug(1);
      ug[0] = obs;
      u[g] = ug;
      w[g] = IntegerVector::create(0);
      du[g] = CharacterVector::create(key);
      size[g] = 1;
    }
  } else {
    u = as<List>(uhaps["u"]);
    w = as<List>(uhaps["w"]);
    du = as<List>(uhaps["du"]);
    size = as<IntegerVector>(uhaps["size"]);
    for (int g = 0; g < G; g++) {
      const std::vector<int>& snps_g = g_snps[g];
      const int nobs = static_cast<int>(snps_g.size());
      if (nobs > 0) {
        key.resize(static_cast<std::size_t>(nobs));
        for (int m = 0; m < nobs; m++) {
          const int v = Y_ptr[snps_g[m]];
          key[static_cast<std::size_t>(m)] = (v == 0) ? '0' : ((v == 1) ? '1' : '?');
        }
        CharacterVector du_g = as<CharacterVector>(du[g]);
        int match_idx = -1;
        const int cur_sz = size[g];
        for (int l = 0; l < cur_sz; l++) {
          if (std::string(CHAR(STRING_ELT(du_g, l))) == key) {
            match_idx = l;
            break;
          }
        }
        IntegerVector prev_w = as<IntegerVector>(w[g]);
        IntegerVector next_w(k);
        for (int i = 0; i < k - 1; i++) next_w[i] = prev_w[i];

        if (match_idx >= 0) {
          next_w[k - 1] = match_idx;
        } else {
          const int new_sz = cur_sz + 1;
          size[g] = new_sz;
          List prev_u = as<List>(u[g]);
          List next_u(new_sz);
          CharacterVector next_du(new_sz);
          for (int i = 0; i < cur_sz; i++) {
            next_u[i] = prev_u[i];
            next_du[i] = du_g[i];
          }
          IntegerVector obs(nobs);
          for (int m = 0; m < nobs; m++) obs[m] = Y_ptr[snps_g[m]];
          next_u[cur_sz] = obs;
          next_du[cur_sz] = key;
          u[g] = next_u;
          du[g] = next_du;
          next_w[k - 1] = cur_sz;
        }
        w[g] = next_w;
      }
    }
  }

  List ret;
  ret["w"] = w;
  ret["u"] = u;
  ret["du"] = du;
  ret["size"] = size;
  return ret;
}
