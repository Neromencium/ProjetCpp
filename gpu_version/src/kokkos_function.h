#ifndef _KOKKOS_FUNCTION_H
#define _KOKKOS_FUNCTION_H

#include "parameters.h"
#include <Kokkos_Core.hpp>
#include <KokkosSparse_CrsMatrix.hpp>
#include <KokkosSparse_sptrsv.hpp>
#include <KokkosKernels_Handle.hpp>
#include <vector>


using CrsMatrixType = KokkosSparse::CrsMatrix<
  double,
  int,
  Kokkos::DefaultExecutionSpace,
  void,
  int>;


using VectorType = Kokkos::View<double*, Kokkos::DefaultExecutionSpace>;



CrsMatrixType build_crs(const char* name, int rows, int cols,
                        const std::vector<int>& row_ptr,
                        const std::vector<int>& col_idx,
                        const std::vector<double>& vals);

CrsMatrixType extract_tri(const CrsMatrixType& A, int tri);

VectorType extract_diag(const CrsMatrixType& A);

CrsMatrixType transpose_crs(const CrsMatrixType& A);

VectorType solve_tri(const CrsMatrixType& A, const VectorType& b, int tri);

CrsMatrixType incompleteCholesky(const CrsMatrixType& A);

#endif
