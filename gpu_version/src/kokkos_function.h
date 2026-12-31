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


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// Fonction permettant d'afficher les informations liées à où sont stockées la matrice et la mémoire
// Ça permet de s'assurer que l'on exécute tout bien sur le GPU
template <typename MatrixType>
void print_matrix_location(const MatrixType& A, const char* name) {
  std::cout << "[" << name << "] "
            << "exec_space = " << typename MatrixType::execution_space().name()
            << ", mem_space = " << typename MatrixType::memory_space().name()
            << ", row_map_mem = " << typename decltype(A.graph.row_map)::memory_space().name()
            << ", values_mem = " << typename decltype(A.values)::memory_space().name()
            << std::endl;
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


std::vector<double> to_std_vector(const VectorType& v);

CrsMatrixType build_crs(const char* name, int rows, int cols,
                        const std::vector<int>& row_ptr,
                        const std::vector<int>& col_idx,
                        const std::vector<double>& vals);

CrsMatrixType extract_tri(const CrsMatrixType& A, int tri);

VectorType extract_diag(const CrsMatrixType& A);

CrsMatrixType transpose_crs(const CrsMatrixType& A);

CrsMatrixType incompleteCholesky(const CrsMatrixType& A);


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


template <typename CrsMatrixType, typename VectorType>
struct TriHandleSlot {
  using scalar_type     = typename CrsMatrixType::value_type;
  using ordinal_type    = typename CrsMatrixType::ordinal_type;
  using size_type       = typename CrsMatrixType::size_type;
  using execution_space = typename CrsMatrixType::execution_space;
  using memory_space    = typename CrsMatrixType::memory_space;

  using KernelHandle = KokkosKernels::Experimental::KokkosKernelsHandle<
      size_type, ordinal_type, scalar_type,
      execution_space, memory_space, memory_space>;

  KernelHandle kh;
  bool initialized = false;
  ordinal_type cached_nrows = -1;
  const void* cached_row_map_ptr = nullptr;
  const void* cached_entries_ptr = nullptr;
  VectorType x_buf;

  ~TriHandleSlot() {
    if (initialized) {
      kh.destroy_sptrsv_handle();
    }
  }

  void ensure_ready(const CrsMatrixType& A, bool is_lower_tri) {
    const ordinal_type nrows = A.numRows();
    const void* row_ptr = A.graph.row_map.data();
    const void* col_ptr = A.graph.entries.data();

    const bool same_graph = initialized &&
                            (cached_nrows == nrows) &&
                            (cached_row_map_ptr == row_ptr) &&
                            (cached_entries_ptr == col_ptr);

    if (!same_graph) {
      if (initialized) {
        kh.destroy_sptrsv_handle();
        initialized = false;
      }

      kh.create_sptrsv_handle(
          KokkosSparse::Experimental::SPTRSVAlgorithm::SPTRSV_CUSPARSE,
          nrows,
          is_lower_tri);

      KokkosSparse::sptrsv_symbolic(
          &kh,
          A.graph.row_map,
          A.graph.entries,
          A.values);

      Kokkos::fence();

      initialized = true;
      cached_nrows = nrows;
      cached_row_map_ptr = row_ptr;
      cached_entries_ptr = col_ptr;
    }

    if (x_buf.extent(0) != static_cast<size_t>(nrows)) {
      x_buf = VectorType(is_lower_tri ? "sptrsv_x_lower" : "sptrsv_x_upper", nrows);
    }
  }
};

template <typename CrsMatrixType, typename VectorType>
struct TriSolverCache {
  TriHandleSlot<CrsMatrixType, VectorType> lower; // tri == 0
  TriHandleSlot<CrsMatrixType, VectorType> upper; // tri == 1

  VectorType solve(const CrsMatrixType& A, const VectorType& b, int tri) {
    const int mode = (tri == 1) ? 1 : 0;
    auto& slot = (mode == 0) ? lower : upper;
    const bool is_lower_tri = (mode == 0);

    slot.ensure_ready(A, is_lower_tri);

    KokkosSparse::sptrsv_solve(
        &slot.kh,
        A.graph.row_map,
        A.graph.entries,
        A.values,
        b,
        slot.x_buf);

    return slot.x_buf;
  }
};

//VectorType solve_tri(const CrsMatrixType& A, const VectorType& b, int tri);



#endif
