#ifndef _PRECOND_H
#define _PRECOND_H

#include <Kokkos_Core.hpp>
#include <KokkosSparse_CrsMatrix.hpp>
#include <KokkosSparse_sptrsv.hpp>
#include <KokkosKernels_Handle.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <utility>
#include <vector>

#include "parameters.h"

using CrsMatrixType = KokkosSparse::CrsMatrix<
    double, int, Kokkos::DefaultExecutionSpace, void, int>;

using VectorType = Kokkos::View<double*, Kokkos::DefaultExecutionSpace>;



// Factorisation générique sur le motif triangulaire inférieur de A
inline CrsMatrixType incompleteCholesky(const CrsMatrixType& A) {
  const int N = static_cast<int>(A.numRows());
  if (N <= 0) return CrsMatrixType();

  auto h_row = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.graph.row_map);
  auto h_col = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.graph.entries);
  auto h_val = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.values);

  std::vector<std::vector<int>> lower_cols(N);
  std::vector<std::vector<std::pair<int, double>>> a_lower(N);
  std::vector<double> a_diag(N, 0.0);
  int nnz_L = 0;

  for (int i = 0; i < N; ++i) {
    for (int k = h_row(i); k < h_row(i + 1); ++k) {
      const int j = static_cast<int>(h_col(k));
      const double v = h_val(k);
      if (j < i) {
        lower_cols[i].push_back(j);
        a_lower[i].emplace_back(j, v);
        ++nnz_L;
      } else if (j == i) {
        a_diag[i] = v;
        ++nnz_L;
      }
    }
    std::sort(lower_cols[i].begin(), lower_cols[i].end());
    std::sort(a_lower[i].begin(), a_lower[i].end(),
              [](const auto& a, const auto& b) { return a.first < b.first; });
  }

  std::vector<std::vector<double>> l_lower(N);
  std::vector<double> l_diag(N, 0.0), work(N, 0.0);

  auto find_val = [](const auto& vec, int col) -> double {
    auto it = std::lower_bound(vec.begin(), vec.end(), col,
                               [](const auto& item, int c) { return item.first < c; });
    return (it != vec.end() && it->first == col) ? it->second : 0.0;
  };

  auto get_l = [&](int r, int c) -> double {
    const auto& cols = lower_cols[r];
    auto it = std::lower_bound(cols.begin(), cols.end(), c);
    if (it == cols.end() || *it != c) return 0.0;
    return l_lower[r][static_cast<std::size_t>(std::distance(cols.begin(), it))];
  };

  for (int i = 0; i < N; ++i) {
    const auto& cols_i = lower_cols[i];
    l_lower[i].assign(cols_i.size(), 0.0);

    for (int j : cols_i) work[j] = find_val(a_lower[i], j);

    for (std::size_t idx_j = 0; idx_j < cols_i.size(); ++idx_j) {
      const int j = cols_i[idx_j];
      double val = work[j];
      for (std::size_t idx_m = 0; idx_m < idx_j; ++idx_m) {
        const int m = cols_i[idx_m];
        val -= l_lower[i][idx_m] * get_l(j, m);
      }
      l_lower[i][idx_j] = (std::abs(l_diag[j]) > 0.0) ? (val / l_diag[j]) : 0.0;
    }

    double sum_sq = 0.0;
    for (std::size_t idx_j = 0; idx_j < cols_i.size(); ++idx_j) {
      sum_sq += l_lower[i][idx_j] * l_lower[i][idx_j];
    }
    double piv = a_diag[i] - sum_sq;
    if (piv <= 0.0) {
      std::cerr << "Avertissement : pivot non positif en ligne " << i << "\n";
      piv = 1e-12;
    }
    l_diag[i] = std::sqrt(piv);

    for (int j : cols_i) work[j] = 0.0;
  }

  using RowMap = typename CrsMatrixType::row_map_type::non_const_type;
  using ColIdx = typename CrsMatrixType::index_type::non_const_type;
  using Values = typename CrsMatrixType::values_type::non_const_type;

  RowMap d_r("L_r", N + 1);
  ColIdx d_c("L_c", nnz_L);
  Values d_v("L_v", nnz_L);
  auto h_r = Kokkos::create_mirror_view(d_r);
  auto h_c = Kokkos::create_mirror_view(d_c);
  auto h_v = Kokkos::create_mirror_view(d_v);

  h_r(0) = 0;
  int k = 0;
  for (int i = 0; i < N; ++i) {
    for (std::size_t j = 0; j < lower_cols[i].size(); ++j, ++k) {
      h_c(k) = lower_cols[i][j];
      h_v(k) = l_lower[i][j];
    }
    h_c(k) = i;
    h_v(k) = l_diag[i];
    ++k;
    h_r(i + 1) = k;
  }

  Kokkos::deep_copy(d_r, h_r);
  Kokkos::deep_copy(d_c, h_c);
  Kokkos::deep_copy(d_v, h_v);
  return CrsMatrixType("L", N, N, nnz_L, d_v, d_r, d_c);
}


/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// Solveur triangulaire SpTRSV
template <typename MatrixType>
struct TriSolverSpTRSV {
  using HandleType = KokkosKernels::Experimental::KokkosKernelsHandle<
      typename MatrixType::size_type, typename MatrixType::ordinal_type,
      typename MatrixType::scalar_type, typename MatrixType::execution_space,
      typename MatrixType::memory_space, typename MatrixType::memory_space>;

  MatrixType mat;
  HandleType kh;
  bool ready = false;

  TriSolverSpTRSV() = default;
  TriSolverSpTRSV(const MatrixType& m, bool lower) : mat(m) {
    if (mat.numRows() > 0 && mat.nnz() > 0) {
      kh.create_sptrsv_handle(
          KokkosSparse::Experimental::SPTRSVAlgorithm::SEQLVLSCHD_TP1,
          static_cast<typename MatrixType::ordinal_type>(mat.numRows()), lower);
      KokkosSparse::sptrsv_symbolic(&kh, mat.graph.row_map, mat.graph.entries, mat.values);
      ready = true;
    }
  }
  ~TriSolverSpTRSV() {
    if (ready) kh.destroy_sptrsv_handle();
  }

  TriSolverSpTRSV(const TriSolverSpTRSV&) = delete;
  TriSolverSpTRSV& operator=(const TriSolverSpTRSV&) = delete;
  TriSolverSpTRSV(TriSolverSpTRSV&&) = default;
  TriSolverSpTRSV& operator=(TriSolverSpTRSV&&) = default;

  template <typename VecB, typename VecX>
  void solve(const VecB& b, const VecX& x) {
    if (ready) {
      KokkosSparse::sptrsv_solve(&kh, mat.graph.row_map, mat.graph.entries, mat.values, b, x);
    }
  }
};



/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////



class Precond {
 public:
  virtual ~Precond() = default;
  virtual void apply_precond(const CrsMatrixType& mat_A,
                             const VectorType& r,
                             VectorType& z) const = 0;
};


// La fabrique
Precond* get_precond(const Parameters& params, const CrsMatrixType& mat_A);


/******************
 * Classes filles
 *****************/

class Identity : public Precond {
 public:
  void apply_precond(const CrsMatrixType& mat_A, const VectorType& r, VectorType& z) const override;
};


class GS : public Precond {
  CrsMatrixType mat_L, mat_U;
  VectorType diag_A;
  mutable TriSolverSpTRSV<CrsMatrixType> solver_L, solver_U;

 public:
  explicit GS(const CrsMatrixType& mat_A);
  void apply_precond(const CrsMatrixType& mat_A, const VectorType& r, VectorType& z) const override;
};


class Cholesky : public Precond {
 public:
  CrsMatrixType mat_L_chol, mat_LT_chol;

 private:
  mutable TriSolverSpTRSV<CrsMatrixType> solver_L, solver_LT;

 public:
  explicit Cholesky(const CrsMatrixType& mat_A);
  void apply_precond(const CrsMatrixType& mat_A, const VectorType& r, VectorType& z) const override;
};

#endif
