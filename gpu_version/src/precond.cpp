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
      diag_A(extract_diag(mat_A)) {}


void GS::apply_precond(const CrsMatrixType& mat_A, const VectorType& r, VectorType& z) const {

  auto q = solve_tri(mat_L, r, 0);
  
  auto p = VectorType("p", mat_A.numRows());
  auto diag = diag_A;
  Kokkos::parallel_for(
		       "initialize_p",
		       Kokkos::RangePolicy<>(0, mat_A.numRows()),
		       KOKKOS_LAMBDA(const int i) {
			 p(i) = diag(i) * q(i);
		       });

  z = solve_tri(mat_U, p, 1);
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

Cholesky::Cholesky(const CrsMatrixType& mat_A)
    : mat_L_chol(incompleteCholesky(mat_A)),
      mat_LT_chol(transpose_crs(mat_L_chol)) {}


void Cholesky::apply_precond(const CrsMatrixType& mat_A, const VectorType& r, VectorType& z) const {
  auto y = solve_tri(mat_L_chol, r, 0);
  z = solve_tri(mat_LT_chol, y, 1);
}
