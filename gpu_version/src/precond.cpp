#include "precond.h"
#include <cstdlib>
#include <iostream>
#include <vector>


Precond* get_precond(const Parameters& params, const CrsMatrixType& mat_A) {
  if (params.precond_type == 0) return new Identity();
  if (params.precond_type == 1) return new GS(mat_A);
  if (params.precond_type == 2) return new Cholesky(mat_A);

  std::cerr << "Precond inconnu" << std::endl;
  std::exit(-2);
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

void Identity::apply_precond(const CrsMatrixType& mat_A, const VectorType& r, VectorType& z) const {
  Kokkos::deep_copy(z, r);
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

GS::GS(const CrsMatrixType& mat_A)
    : mat_L(extract_tri(mat_A, 0)),
      mat_U(extract_tri(mat_A, 1)),
      diag_A(extract_diag(mat_A)),
      p_buf("p_buf", mat_A.numRows()),
      cache_L(std::make_unique<TriSolverCache<CrsMatrixType, VectorType>>()),
      cache_U(std::make_unique<TriSolverCache<CrsMatrixType, VectorType>>()) {}

void GS::apply_precond(const CrsMatrixType& mat_A,
                       const VectorType& r,
                       VectorType& z) const {
  const int nrows = mat_A.numRows();
  if (p_buf.extent(0) != static_cast<size_t>(nrows)) {
    p_buf = VectorType("p_buf", nrows);
  }
  if (!cache_L) {
    cache_L = std::make_unique<TriSolverCache<CrsMatrixType, VectorType>>();
  }
  if (!cache_U) {
    cache_U = std::make_unique<TriSolverCache<CrsMatrixType, VectorType>>();
  }

  auto q = cache_L->solve(mat_L, r, 0);

  auto diag = diag_A;
  auto p = p_buf;
  Kokkos::parallel_for(
      "initialize_p",
      Kokkos::RangePolicy<>(0, nrows),
      KOKKOS_LAMBDA(const int i) {
        p(i) = diag(i) * q(i);
      });

  auto sol_U = cache_U->solve(mat_U, p, 1);
  if (z.extent(0) != sol_U.extent(0)) {
    z = VectorType("z_gs", sol_U.extent(0));
  }
  Kokkos::deep_copy(z, sol_U);
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

Cholesky::Cholesky(const CrsMatrixType& mat_A)
    : mat_L_chol(incompleteCholesky(mat_A)),
      mat_LT_chol(transpose_crs(mat_L_chol)),
      cache_L(std::make_unique<TriSolverCache<CrsMatrixType, VectorType>>()),
      cache_LT(std::make_unique<TriSolverCache<CrsMatrixType, VectorType>>()) {}

void Cholesky::apply_precond(const CrsMatrixType& mat_A,
                               const VectorType& r,
                               VectorType& z) const {
  (void)mat_A;
  if (!cache_L) {
    cache_L = std::make_unique<TriSolverCache<CrsMatrixType, VectorType>>();
  }
  if (!cache_LT) {
    cache_LT = std::make_unique<TriSolverCache<CrsMatrixType, VectorType>>();
  }

  auto y = cache_L->solve(mat_L_chol, r, 0);
  auto sol_LT = cache_LT->solve(mat_LT_chol, y, 1);

  if (z.extent(0) != sol_LT.extent(0)) {
    z = VectorType("z_chol", sol_LT.extent(0));
  }
  Kokkos::deep_copy(z, sol_LT);
}
