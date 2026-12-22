#include "precond.h"
#include <cstdlib>
#include <iostream>
#include <vector>


namespace {

using RowMap = typename CrsMatrixType::row_map_type::non_const_type;
using ColIdx = typename CrsMatrixType::index_type::non_const_type;
using Values = typename CrsMatrixType::values_type::non_const_type;


CrsMatrixType build_crs(const char* name, int rows, int cols,
                        const std::vector<int>& row_ptr,
                        const std::vector<int>& col_idx,
                        const std::vector<double>& vals) {
  
  const int nnz = static_cast<int>(vals.size());
  RowMap d_r(name + std::string("_r"), rows + 1);
  ColIdx d_c(name + std::string("_c"), nnz);
  Values d_v(name + std::string("_v"), nnz);

  auto h_r = Kokkos::create_mirror_view(d_r);
  auto h_c = Kokkos::create_mirror_view(d_c);
  auto h_v = Kokkos::create_mirror_view(d_v);

  for (int i = 0; i <= rows; ++i) h_r(i) = row_ptr[i];
  for (int k = 0; k < nnz; ++k) {
    h_c(k) = col_idx[k];
    h_v(k) = vals[k];
  }

  Kokkos::deep_copy(d_r, h_r);
  Kokkos::deep_copy(d_c, h_c);
  Kokkos::deep_copy(d_v, h_v);
  return CrsMatrixType(name, rows, cols, nnz, d_v, d_r, d_c);
}

  
CrsMatrixType extract_tri(const CrsMatrixType& A, bool lower) {
  const int N = static_cast<int>(A.numRows());
  if (N <= 0) return CrsMatrixType();

  auto h_r = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.graph.row_map);
  auto h_c = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.graph.entries);
  auto h_v = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.values);

  std::vector<int> row_ptr(N + 1, 0), col_idx;
  std::vector<double> vals;
  for (int i = 0; i < N; ++i) {
    for (int k = h_r(i); k < h_r(i + 1); ++k) {
      const int j = static_cast<int>(h_c(k));
      if ((lower && j <= i) || (!lower && j >= i)) {
        col_idx.push_back(j);
        vals.push_back(h_v(k));
      }
    }
    row_ptr[i + 1] = static_cast<int>(vals.size());
  }
  return build_crs(lower ? "L_gs" : "U_gs", N, N, row_ptr, col_idx, vals);
}

  
CrsMatrixType transpose_crs(const CrsMatrixType& M) {
  const int rows = static_cast<int>(M.numRows());
  const int cols = static_cast<int>(M.numCols());
  if (rows <= 0 || cols <= 0) return CrsMatrixType();

  auto h_r = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), M.graph.row_map);
  auto h_c = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), M.graph.entries);
  auto h_v = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), M.values);

  std::vector<int> counts(cols, 0);
  for (int k = 0; k < static_cast<int>(M.nnz()); ++k) ++counts[static_cast<int>(h_c(k))];

  std::vector<int> row_ptr(cols + 1, 0);
  for (int c = 0; c < cols; ++c) row_ptr[c + 1] = row_ptr[c] + counts[c];

  std::vector<int> offset = row_ptr, col_T(M.nnz(), 0);
  std::vector<double> val_T(M.nnz(), 0.0);
  for (int i = 0; i < rows; ++i) {
    for (int k = h_r(i); k < h_r(i + 1); ++k) {
      const int j = static_cast<int>(h_c(k));
      const int pos = offset[j]++;
      col_T[pos] = i;
      val_T[pos] = h_v(k);
    }
  }
  return build_crs("L_T", cols, rows, row_ptr, col_T, val_T);
}
  

VectorType extract_diag(const CrsMatrixType& A) {
  const int N = static_cast<int>(A.numRows());
  VectorType diag("diag_A", N);
  if (N <= 0) return diag;

  auto h_r = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.graph.row_map);
  auto h_c = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.graph.entries);
  auto h_v = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.values);
  auto h_d = Kokkos::create_mirror_view(diag);

  for (int i = 0; i < N; ++i) {
    double d_ii = 0.0;
    for (int k = h_r(i); k < h_r(i + 1); ++k) {
      if (static_cast<int>(h_c(k)) == i) {
        d_ii = h_v(k);
        break;
      }
    }
    h_d(i) = d_ii;
  }
  Kokkos::deep_copy(diag, h_d);
  return diag;
}

void ensure_same_size(const VectorType& r, VectorType& z, const char* label) {
  if (z.extent(0) != r.extent(0)) z = VectorType(label, r.extent(0));
}

}



////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////



Precond* get_precond(const Parameters& params, const CrsMatrixType& mat_A) {
  if (params.precond_type == 0) return new Identity();
  if (params.precond_type == 1) return new GS(mat_A);
  if (params.precond_type == 2) return new Cholesky(mat_A);

  std::cerr << "Precond inconnu" << std::endl;
  std::exit(-2);
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

void Identity::apply_precond(const CrsMatrixType&, const VectorType& r, VectorType& z) const {
  ensure_same_size(r, z, "z_id");
  Kokkos::deep_copy(z, r);
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

GS::GS(const CrsMatrixType& mat_A)
    : mat_L(extract_tri(mat_A, true)),
      mat_U(extract_tri(mat_A, false)),
      diag_A(extract_diag(mat_A)),
      solver_L(mat_L, true),
      solver_U(mat_U, false) {}


void GS::apply_precond(const CrsMatrixType&, const VectorType& r, VectorType& z) const {
  const std::size_t n = r.extent(0);
  ensure_same_size(r, z, "z_gs");
  if (n == 0) return;

  VectorType q("q_gs", n), p("p_gs", n);
  solver_L.solve(r, q);

  auto d_diag = diag_A;
  Kokkos::parallel_for("gs_diag", n, KOKKOS_LAMBDA(const std::size_t i) {
    p(i) = d_diag(i) * q(i);
  });
  Kokkos::fence();

  solver_U.solve(p, z);
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

Cholesky::Cholesky(const CrsMatrixType& mat_A)
    : mat_L_chol(incompleteCholesky(mat_A)),
      mat_LT_chol(transpose_crs(mat_L_chol)),
      solver_L(mat_L_chol, true),
      solver_LT(mat_LT_chol, false) {}


void Cholesky::apply_precond(const CrsMatrixType&, const VectorType& r, VectorType& z) const {
  const std::size_t n = r.extent(0);
  ensure_same_size(r, z, "z_chol");
  if (n == 0) return;

  VectorType y("y_chol", n);
  solver_L.solve(r, y);
  solver_LT.solve(y, z);
}
