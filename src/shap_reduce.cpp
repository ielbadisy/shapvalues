// Compiled parts of the sampling (permutation) SHAP estimator: permutations,
// columns of the coalition rows, and the parallel reduction of predictions.
//
// Layout for a block of `n` explained rows, `nsim` permutations and `K` steps:
//   row (i * nsim + m) * K + (k - 1)   has the first k features of permutation m
//   (m = 0 .. nsim - 1, k = 1 .. K) from explained row i, the others from the
//   background row of permutation m.
// K = p - 1: steps 0 (background row) and p (explained row) do not depend on the
// permutation and are predicted once, outside the block. K = p when some columns
// are not explained, because step p then still depends on the background row.

#include <Rcpp.h>
#include <RcppParallel.h>

using namespace Rcpp;
using namespace RcppParallel;

// Uniform random permutations of 0 .. p-1, one per column (p x n_perm), with the random
// number stream of R. With `antithetic`, columns come in pairs (order, reversed order).
// [[Rcpp::export]]
IntegerMatrix shap_perms_cpp(int n_perm, int p, bool antithetic) {
  IntegerMatrix out(p, n_perm);
  std::vector<int> x(p);
  for (int c = 0; c < n_perm; c += antithetic ? 2 : 1) {
    for (int k = 0; k < p; ++k) x[k] = k;
    for (int k = 0, left = p; k < p; ++k) {
      const int j = static_cast<int>(R_unif_index(left));
      out(k, c) = x[j];
      if (antithetic) out(p - 1 - k, c + 1) = x[j];
      x[j] = x[--left];
    }
  }
  return out;
}

// Step (1 .. p) at which each feature enters, same shape as `perm`.
// [[Rcpp::export]]
IntegerMatrix shap_steps_cpp(IntegerMatrix perm) {
  IntegerMatrix out(perm.nrow(), perm.ncol());
  for (int c = 0; c < perm.ncol(); ++c)
    for (int k = 0; k < perm.nrow(); ++k) out(perm(k, c), c) = k + 1;
  return out;
}

template <int RTYPE>
SEXP fill_column(const Vector<RTYPE>& x, const Vector<RTYPE>& b, const IntegerMatrix& step,
                 int j, const IntegerVector& bg_row, int first, int n, int K) {
  const int nsim = bg_row.size();
  Vector<RTYPE> out(no_init(static_cast<R_xlen_t>(n) * nsim * K));
  R_xlen_t r = 0;
  for (int i = 0; i < n; ++i) {
    for (int m = 0; m < nsim; ++m) {
      const int s = j < 0 ? K + 1 : step(j, i * nsim + m);   // j < 0: column not explained
      for (int k = 1; k <= K; ++k, ++r) {
        if (k >= s) out[r] = x[first + i]; else out[r] = b[bg_row[m]];
      }
    }
  }
  return out;
}

// One column of the coalition rows. `x` and `b` have the same type; indices are 0-based.
// [[Rcpp::export]]
SEXP shap_column_cpp(SEXP x, SEXP b, IntegerMatrix step, int j, IntegerVector bg_row,
                     int first, int n, int K) {
  SEXP out = R_NilValue;
  switch (TYPEOF(x)) {
    case REALSXP: out = fill_column<REALSXP>(x, b, step, j, bg_row, first, n, K); break;
    case INTSXP:  out = fill_column<INTSXP>(x, b, step, j, bg_row, first, n, K); break;
    case LGLSXP:  out = fill_column<LGLSXP>(x, b, step, j, bg_row, first, n, K); break;
    case STRSXP:  out = fill_column<STRSXP>(x, b, step, j, bg_row, first, n, K); break;
    default: stop("unsupported column type");
  }
  return out;
}

struct ShapReducer : public Worker {
  const RMatrix<double> mid, f0, f1;
  const RMatrix<int> perm;
  const RVector<int> bg_row;
  const std::size_t first, n, N, nsim, p, K, n_out;
  RVector<double> phi;             // N x p x n_out, column-major

  ShapReducer(const NumericMatrix mid, const NumericMatrix f0, const NumericMatrix f1,
              const IntegerMatrix perm, const IntegerVector bg_row, std::size_t first,
              std::size_t n, std::size_t N, std::size_t K, NumericVector phi)
    : mid(mid), f0(f0), f1(f1), perm(perm), bg_row(bg_row), first(first), n(n), N(N),
      nsim(bg_row.size()), p(perm.nrow()), K(K), n_out(f0.ncol()), phi(phi) {}

  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t o = 0; o < n_out; ++o) {
      for (std::size_t i = begin; i < end; ++i) {
        for (std::size_t m = 0; m < nsim; ++m) {
          const std::size_t row0 = (i * nsim + m) * K;
          double lo = f0(bg_row[m], o);
          for (std::size_t k = 1; k <= p; ++k) {
            const double hi = k <= K ? mid(row0 + k - 1, o) : f1(first + i, o);
            phi[first + i + N * (perm(k - 1, i * nsim + m) + p * o)] += (hi - lo) / nsim;
            lo = hi;
          }
        }
      }
    }
  }
};

// Adds the attributions of one block to `phi` in place (allocated by the caller).
// [[Rcpp::export]]
void shap_reduce_cpp(NumericVector phi, NumericMatrix mid, NumericMatrix f0, NumericMatrix f1,
                     IntegerMatrix perm, IntegerVector bg_row, int first, int n, int N, int K, int threads) {
  ShapReducer worker(mid, f0, f1, perm, bg_row, first, n, N, K, phi);
  parallelFor(0, static_cast<std::size_t>(n), worker, 1, threads);
}

// Exact values: one column of the rows for units u0 .. u0 + nu - 1, where unit
// i * B + b is explained row i with background row b. Each unit has the subsets
// 1 .. M, coded as bit masks of the features (bit j: feature j taken from x).
template <int RTYPE>
SEXP fill_exact(const Vector<RTYPE>& x, const Vector<RTYPE>& b, int j, int B, double u0, int nu, int M) {
  Vector<RTYPE> out(no_init(static_cast<R_xlen_t>(nu) * M));
  R_xlen_t r = 0;
  for (int u = 0; u < nu; ++u) {
    const R_xlen_t unit = static_cast<R_xlen_t>(u0) + u, i = unit / B, k = unit % B;
    for (int S = 1; S <= M; ++S, ++r) {
      if (j >= 0 && (S >> j) & 1) out[r] = x[i]; else out[r] = b[k];
    }
  }
  return out;
}

// [[Rcpp::export]]
SEXP shap_exact_column_cpp(SEXP x, SEXP b, int j, int B, double u0, int nu, int M) {
  SEXP out = R_NilValue;
  switch (TYPEOF(x)) {
    case REALSXP: out = fill_exact<REALSXP>(x, b, j, B, u0, nu, M); break;
    case INTSXP:  out = fill_exact<INTSXP>(x, b, j, B, u0, nu, M); break;
    case LGLSXP:  out = fill_exact<LGLSXP>(x, b, j, B, u0, nu, M); break;
    case STRSXP:  out = fill_exact<STRSXP>(x, b, j, B, u0, nu, M); break;
    default: stop("unsupported column type");
  }
  return out;
}

// Adds the contribution of these units to `phi` (N x p x n_out) in place. The Shapley
// value is linear in the value function: subset S has weight (|S|-1)! (p-|S|)! / p! for
// the features in S, and -|S|! (p-|S|-1)! / p! for the others.
// [[Rcpp::export]]
void shap_exact_reduce_cpp(NumericVector phi, NumericMatrix mid, NumericMatrix f0, NumericMatrix f1,
                           int p, int N, int B, double u0, int nu, int M) {
  std::vector<double> in(p + 1), no(p + 1);
  for (int s = 0; s <= p; ++s) {
    in[s] = s ? std::exp(R::lgammafn(s) + R::lgammafn(p - s + 1) - R::lgammafn(p + 1)) : 0;
    no[s] = s < p ? -std::exp(R::lgammafn(s + 1) + R::lgammafn(p - s) - R::lgammafn(p + 1)) : 0;
  }
  const int full = (1 << p) - 1;
  for (int o = 0; o < f0.ncol(); ++o) {
    for (int u = 0; u < nu; ++u) {
      const R_xlen_t unit = static_cast<R_xlen_t>(u0) + u, i = unit / B, k = unit % B;
      double* ph = &phi[i + static_cast<R_xlen_t>(N) * p * o];
      const double* v = M ? &mid(0, o) + static_cast<R_xlen_t>(u) * M : nullptr;
      for (int S = 0; S <= full; ++S) {
        const double f = (S == 0 ? f0(k, o) : S <= M ? v[S - 1] : f1(i, o)) / B;
        int s = 0;
        for (int j = 0; j < p; ++j) s += (S >> j) & 1;
        for (int j = 0; j < p; ++j) ph[static_cast<R_xlen_t>(N) * j] += f * ((S >> j) & 1 ? in[s] : no[s]);
      }
    }
  }
}
