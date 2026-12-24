#include "kokkos_function.h"
#include <algorithm>
#include <string>
#include <iostream>
#include <cmath>


CrsMatrixType build_crs(const char* name, int rows, int cols,
                        const std::vector<int>& row_ptr,
                        const std::vector<int>& col_idx,
                        const std::vector<double>& vals){

  int nnz = vals.size();
  
  using RowMapType = typename CrsMatrixType::row_map_type::non_const_type;
  using ColIdxType = typename CrsMatrixType::index_type::non_const_type;
  using ValuesType = typename CrsMatrixType::values_type::non_const_type;

  RowMapType d_row_map("row_map", rows + 1);
  ColIdxType d_entries("entries", nnz);
  ValuesType d_values("values", nnz);

  auto h_row_map = Kokkos::create_mirror_view(d_row_map);
  auto h_entries = Kokkos::create_mirror_view(d_entries);
  auto h_values = Kokkos::create_mirror_view(d_values);

  std::copy( row_ptr.begin(), row_ptr.end(), h_row_map.data() );
  std::copy( col_idx.begin(), col_idx.end(), h_entries.data() );
  std::copy( vals.begin(), vals.end(), h_values.data() );

  Kokkos::deep_copy(d_row_map, h_row_map);
  Kokkos::deep_copy(d_entries, h_entries);
  Kokkos::deep_copy(d_values, h_values);
  
  return CrsMatrixType(name, rows, cols, nnz, d_values, d_row_map, d_entries);
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


CrsMatrixType extract_tri(const CrsMatrixType& A, int tri){

  int N = A.numRows();

  auto h_row = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.graph.row_map);
  auto h_col = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.graph.entries);
  auto h_val = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.values);

  std::vector<int> new_row;
  std::vector<int> new_indx;
  std::vector<double> new_values;

  new_row.push_back(0);

  if (tri != 0 && tri != 1){tri = 0;}
  
  // Pour avoir une matrice triangulaire inférieure
  if (tri == 0)
    {
      for (int i(0); i<N; i++)
	{
	  
	  for (int k(h_row(i)); k < h_row(i+1); k++)
	    {
	      int col = static_cast<int>(h_col(k)); 
	      if ( col <= i ){
		new_indx.push_back( col );
		new_values.push_back( h_val(k) );    
	      }
	    }
	  
	  new_row.push_back(static_cast<int>(new_indx.size()));
	}

      std::string name = "tri_inf";
      
      return build_crs(name.c_str(), N, N, new_row, new_indx, new_values);
    }

  else
    {

      for (int i(0); i<N; i++)
	{
	  
	  for (int k(h_row(i)); k < h_row(i+1); k++)
	    {
	      int col = static_cast<int>(h_col(k)); 
	      if ( col >= i ){
		new_indx.push_back( col );
		new_values.push_back( h_val(k) );    
	      }
	    }
	  
	  new_row.push_back(static_cast<int>(new_indx.size()));
	}

      std::string name = "tri_sup";
      
      return build_crs(name.c_str(), N, N, new_row, new_indx, new_values);

    }

}


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


VectorType extract_diag(const CrsMatrixType& A){

  int N = A.numRows();

  auto h_row = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.graph.row_map);
  auto h_col = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.graph.entries);
  auto h_val = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.values);

  std::vector<double> new_vector;

  bool zero_diag = true;

  for (int i(0); i<N; i++)
    {

      zero_diag = true;
      
      for (int k(h_row(i)); k < h_row(i+1); k++)
	{
	  int col = static_cast<int>(h_col(k)); 
	  if ( col == i ){
	    new_vector.push_back( h_val(k) );
	    zero_diag = false;
	    break;
	  }
	}
      
      if (zero_diag == true){new_vector.push_back(0.0);}
      
    }

  VectorType x("diag_A", static_cast<std::size_t>(new_vector.size()));
  auto h_vec_values = Kokkos::create_mirror_view(x);
  std::copy(new_vector.begin(), new_vector.end(), h_vec_values.data());
  Kokkos::deep_copy(x, h_vec_values);

  return x;
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


CrsMatrixType transpose_crs(const CrsMatrixType& A){

  int N_row = A.numRows();
  int N_col = A.numCols();
  
  auto h_row = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.graph.row_map);
  auto h_col = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.graph.entries);
  auto h_val = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), A.values);

  const int nnz = static_cast<int>(h_val.size());
  

  // Nombre d'éléments par colonne de A = nombre d'éléments par ligne de A^T
  std::vector<int> list_nnz_col(N_col);
  std::fill(list_nnz_col.begin(), list_nnz_col.end(), 0);

  for (int i(0); i<N_row; i++)
    {
      for (int k(h_row(i)); k < h_row(i+1); k++)
	{
	  int col = static_cast<int>(h_col(k)); 
	  list_nnz_col[col] += 1;	  
	}      
    }
  
  // Construction de new_row (préfixe cumulé)
  std::vector<int> new_row(N_col + 1, 0);
  for (int c = 0; c < N_col; ++c) {
    new_row[c + 1] = new_row[c] + list_nnz_col[c];
  }

  // Remplissage de new_indx et new_values avec un curseur par ligne de A^T
  std::vector<int> new_indx(nnz, 0);
  std::vector<double> new_values(nnz, 0.0);
  std::vector<int> current_pos(new_row.begin(), new_row.begin() + N_col);

  for (int i = 0; i < N_row; ++i) {
    for (int k = h_row(i); k < h_row(i + 1); ++k) {
      const int col = static_cast<int>(h_col(k));
      const int pos = current_pos[col];
      new_indx[pos] = i;
      new_values[pos] = h_val(k);
      current_pos[col] += 1;
    }
  }

  const int new_N_row = N_col;
  const int new_N_col = N_row;
  return build_crs("transpose", new_N_row, new_N_col, new_row, new_indx, new_values);
  
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

/*
VectorType solve_tri(const CrsMatrixType& A, const VectorType& b, int tri) {
  if (tri != 0 && tri != 1) {
    tri = 0;
  }

  //using scalar_type     = CrsMatrixType::value_type;
  //using ordinal_type    = CrsMatrixType::ordinal_type;
  //using size_type       = CrsMatrixType::size_type;
  //using execution_space = CrsMatrixType::execution_space;
  //using memory_space    = CrsMatrixType::memory_space;

  using KernelHandle = KokkosKernels::Experimental::KokkosKernelsHandle<
      size_type, ordinal_type, scalar_type,
      execution_space, memory_space, memory_space>;

  KernelHandle kh;
  const bool is_lower_tri = (tri == 0);

  kh.create_sptrsv_handle(
			  KokkosSparse::Experimental::SPTRSVAlgorithm::SEQLVLSCHD_TP1,
			  A.numRows(),
			  is_lower_tri);

  KokkosSparse::sptrsv_symbolic(
				&kh,
				A.graph.row_map,
				A.graph.entries,
				A.values);

  Kokkos::fence();

  VectorType x("x", A.numRows());

  KokkosSparse::sptrsv_solve(
			     &kh,
			     A.graph.row_map,
			     A.graph.entries,
			     A.values,
			     b,
			     x);

  Kokkos::fence();

  kh.destroy_sptrsv_handle();

  return x;
}
*/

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
          KokkosSparse::Experimental::SPTRSVAlgorithm::SEQLVLSCHD_TP1,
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


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// Factorisation générique sur le motif triangulaire inférieur de A
 CrsMatrixType incompleteCholesky(const CrsMatrixType& A) {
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
