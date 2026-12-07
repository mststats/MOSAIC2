// Fast C++ calculation of per-chromosome, per-unit sufficient statistics for coancestry curves
// and chromosomal bootstrapping.
#include <cstddef>
#include <vector>
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
List cpp_coancs_chr(NumericVector localanc_ch, int A, int NUMA, int G, IntegerVector drange, bool diploid)
{
  const int U = diploid ? (NUMA / 2) : NUMA;
  const int D = drange.size();
  const double* la_ptr = REAL(localanc_ch);
  const int* dr_ptr = INTEGER(drange);

  // Dimensions:
  // prod_sum: A x A x U x D (symmetric in i, j; off-diag stores prod(i,j)+prod(j,i), diag stores prod(i,i))
  // left_sum: A x U x D
  // right_sum: A x U x D
  // anc_sum: A x U
  // len_vec: D
  IntegerVector dim_prod = IntegerVector::create(A, A, U, D);
  Dimension d_prod(dim_prod);
  NumericVector prod_sum(d_prod);
  NumericVector left_sum(Dimension(A, U, D));
  NumericVector right_sum(Dimension(A, U, D));
  NumericMatrix anc_sum(A, U);
  IntegerVector len_vec(D);

  double* ps_ptr = REAL(prod_sum);
  double* ls_ptr = REAL(left_sum);
  double* rs_ptr = REAL(right_sum);
  double* as_ptr = REAL(anc_sum);
  int* len_ptr = INTEGER(len_vec);

  for (int d = 0; d < D; d++) {
    len_ptr[d] = G - dr_ptr[d];
  }

  std::vector<double> X(static_cast<std::size_t>(A) * static_cast<std::size_t>(G));
  std::vector<double> pref(static_cast<std::size_t>(A) * static_cast<std::size_t>(G + 1));

  const std::size_t stride_g = static_cast<std::size_t>(A) * static_cast<std::size_t>(NUMA);

  for (int u = 0; u < U; u++) {
    // Extract unit ancestry series into cache-friendly layout X[a * G + g]
    if (diploid) {
      const int h1 = 2 * u;
      const int h2 = 2 * u + 1;
      for (int g = 0; g < G; g++) {
        const double* g_base = la_ptr + static_cast<std::size_t>(g) * stride_g;
        const double* p1 = g_base + h1 * A;
        const double* p2 = g_base + h2 * A;
        for (int a = 0; a < A; a++) {
          X[static_cast<std::size_t>(a) * G + g] = p1[a] + p2[a];
        }
      }
    } else {
      for (int g = 0; g < G; g++) {
        const double* p = la_ptr + static_cast<std::size_t>(g) * stride_g + u * A;
        for (int a = 0; a < A; a++) {
          X[static_cast<std::size_t>(a) * G + g] = p[a];
        }
      }
    }

    // Prefix sums for O(1) left/right totals per lag
    for (int a = 0; a < A; a++) {
      const double* xa = X.data() + static_cast<std::size_t>(a) * G;
      double* pa = pref.data() + static_cast<std::size_t>(a) * (G + 1);
      pa[0] = 0.0;
      double acc = 0.0;
      for (int g = 0; g < G; g++) {
        acc += xa[g];
        pa[g + 1] = acc;
      }
      as_ptr[u * A + a] = acc;
    }

    // Compute lagged dot products and prefix-summed marginals for each lag d
    for (int d = 0; d < D; d++) {
      const int lag = dr_ptr[d];
      const int len = G - lag;
      const std::size_t lr_base = static_cast<std::size_t>(d) * U * A + static_cast<std::size_t>(u) * A;
      for (int a = 0; a < A; a++) {
        const double* pa = pref.data() + static_cast<std::size_t>(a) * (G + 1);
        ls_ptr[lr_base + a] = pa[len];
        rs_ptr[lr_base + a] = pa[G] - pa[lag];
      }

      const std::size_t p_base = (static_cast<std::size_t>(d) * U + u) * A * A;
      for (int i = 0; i < A; i++) {
        const double* xi = X.data() + static_cast<std::size_t>(i) * G;
        // Diagonal i == i
        double s_ii = 0.0;
        const double* xi_shift = xi + lag;
        for (int g = 0; g < len; g++) {
          s_ii += xi[g] * xi_shift[g];
        }
        ps_ptr[p_base + i * A + i] = s_ii;

        // Off-diagonal j > i: store prod(i, j) + prod(j, i) symmetrically
        for (int j = i + 1; j < A; j++) {
          const double* xj = X.data() + static_cast<std::size_t>(j) * G;
          const double* xj_shift = xj + lag;
          double s_ij = 0.0;
          for (int g = 0; g < len; g++) {
            s_ij += xi[g] * xj_shift[g] + xj[g] * xi_shift[g];
          }
          ps_ptr[p_base + j * A + i] = s_ij;
          ps_ptr[p_base + i * A + j] = s_ij;
        }
      }
    }
  }

  List ret;
  ret["prod_sum"] = prod_sum;
  ret["left_sum"] = left_sum;
  ret["right_sum"] = right_sum;
  ret["anc_sum"] = anc_sum;
  ret["len"] = len_vec;
  ret["G"] = G;
  return ret;
}
