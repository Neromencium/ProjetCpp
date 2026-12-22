#include "eq_helm.h"
#include <cmath>
#include <Eigen/Sparse>
#include <iostream>


// Fonction qui coorespond à la fabrique
HelmSystem * get_helm_system( const Parameters & params )
{ 
  if (params.dimension == 1) {
    return new HelmSystem_1D();
  }
  else if (params.dimension == 2){
    return new HelmSystem_2D();
  }

  else {
    std::cerr << "HelmSystem inconnu" << std::endl;
    exit(-2);
    return NULL;
  }
}

// Fonction la symétrie d'une matrice
bool isSymmetric(const CrsMatrixType& mat, double tol) {
  const int nrows = mat.numRows();
  const int ncols = mat.numCols();
  if (nrows != ncols) {
    return false;
  }
  if (nrows == 0) {
    return true;
  }

  auto h_row_map = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), mat.graph.row_map);
  auto h_entries = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), mat.graph.entries);
  auto h_values = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), mat.values);

  for (int i = 0; i < nrows; ++i) {
    for (int k = h_row_map(i); k < h_row_map(i + 1); ++k) {
      const int j = h_entries(k);
      const double a_ij = h_values(k);

      // Recherche de l'élément (j, i) dans la ligne j
      bool found_transpose = false;
      double a_ji = 0.0;

      for (int k_t = h_row_map(j); k_t < h_row_map(j + 1); ++k_t) {
        if (h_entries(k_t) == i) {
          a_ji = h_values(k_t);
          found_transpose = true;
          break;
        }
      }

      if (!found_transpose) {
        // Si (i, j) est non nul mais que (j, i) est absent (ou nul)
        if (std::abs(a_ij) > tol) {
          return false;
        }
      } else if (std::abs(a_ij - a_ji) > tol) {
        return false;
      }
    }
  }

  return true;
}


/**********************
* Les classes filles.
**********************/


void HelmSystem_1D::create_A(const Parameters & params) {
  int m = params.n_x - 2; // Taille du système (1D intérieur)
  if (m <= 0) {
    this->mat_A = CrsMatrixType();
    return;
  }

  double inv_h2 = 1.0 / (params.h_x * params.h_x);
  double d = 2.0 * inv_h2 - std::pow(params.k, 2);

  // Nombre d'éléments non nuls (nnz) :
  // m == 1 -> 1 élément ; m >= 2 -> 2 extrémités à 2 nnz + (m - 2) lignes intérieures à 3 nnz = 3*m - 2
  const int nnz = (m == 1) ? 1 : (3 * m - 2);

  // Allocation côté device
  using RowMapType = typename CrsMatrixType::row_map_type::non_const_type;
  using ColIdxType = typename CrsMatrixType::index_type::non_const_type;
  using ValuesType = typename CrsMatrixType::values_type::non_const_type;

  RowMapType d_row_map("row_map", m + 1);
  ColIdxType d_entries("entries", nnz);
  ValuesType d_values("values", nnz);

  // Vues hôtes pour assembler proprement sur CPU
  auto h_row_map = Kokkos::create_mirror_view(d_row_map);
  auto h_entries = Kokkos::create_mirror_view(d_entries);
  auto h_values = Kokkos::create_mirror_view(d_values);

  h_row_map(0) = 0;
  int idx = 0;

  for (int i = 0; i < m; ++i) {
    // Sous-diagonale (i, i - 1)
    if (i > 0) {
      h_entries(idx) = i - 1;
      h_values(idx) = -inv_h2;
      ++idx;
    }

    // Diagonale principale (i, i)
    h_entries(idx) = i;
    h_values(idx) = d;
    ++idx;

    // Sur-diagonale (i, i + 1)
    if (i < m - 1) {
      h_entries(idx) = i + 1;
      h_values(idx) = -inv_h2;
      ++idx;
    }

    h_row_map(i + 1) = idx;
  }

  // Conditions aux limites sur les lignes 0 et m - 1
  if (!params.list_cond_1D.empty() && params.list_cond_1D[0] == 1) {
    for (int k_idx = h_row_map(0); k_idx < h_row_map(1); ++k_idx) {
      h_values(k_idx) /= 2.0;
    }
  }

  if (params.list_cond_1D.size() > 1 && params.list_cond_1D[1] == 1) {
    for (int k_idx = h_row_map(m - 1); k_idx < h_row_map(m); ++k_idx) {
      h_values(k_idx) /= 2.0;
    }
  }

  // Copie vers l'espace mémoire de la matrice (GPU si CUDA actif)
  Kokkos::deep_copy(d_row_map, h_row_map);
  Kokkos::deep_copy(d_entries, h_entries);
  Kokkos::deep_copy(d_values, h_values);

  // Construction de la matrice CRS KokkosKernels
  this->mat_A = CrsMatrixType("mat_A", m, m, nnz, d_values, d_row_map, d_entries);
}


//******

double HelmSystem_1D::sol_exacte( const std::vector<double> & point, const Parameters & params ){
  const double x = point[0];

  if (params.sol_exacte == 1)
  {
    return sin(params.m_sol * params.PI * x);
  }

  else {return 0;}
}



////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


void HelmSystem_2D::create_A(const Parameters & params) {
  const int nx_in = params.n_x - 2;
  const int ny_in = params.n_y - 2;

  if (nx_in <= 0 || ny_in <= 0) {
    this->mat_A = CrsMatrixType();
    return;
  }

  const int m = nx_in * ny_in;
  const double inv_hx2 = 1.0 / (params.h_x * params.h_x);
  const double inv_hy2 = 1.0 / (params.h_y * params.h_y);

  const bool neum_left   = (params.list_cond_2D.size() > 0 && params.list_cond_2D[0] == 1);
  const bool neum_right  = (params.list_cond_2D.size() > 1 && params.list_cond_2D[1] == 1);
  const bool neum_bottom = (params.list_cond_2D.size() > 2 && params.list_cond_2D[2] == 1);
  const bool neum_top    = (params.list_cond_2D.size() > 3 && params.list_cond_2D[3] == 1);

  auto id = [nx_in](int i, int j) { return j * nx_in + i; };

  // 1. Compter le nombre exact d'éléments non nuls (nnz)
  // On résonne sur la grille de l'espace avec i et j
  int nnz = 0;
  for (int j = 0; j < ny_in; ++j) {
    for (int i = 0; i < nx_in; ++i) {
      nnz += 1; // diagonale
      if (i > 0)         ++nnz;
      if (i < nx_in - 1) ++nnz;
      if (j > 0)         ++nnz;
      if (j < ny_in - 1) ++nnz;
    }
  }

  // 2. Allocation côté device + vues hôtes
  using RowMapType = typename CrsMatrixType::row_map_type::non_const_type;
  using ColIdxType = typename CrsMatrixType::index_type::non_const_type;
  using ValuesType = typename CrsMatrixType::values_type::non_const_type;

  RowMapType d_row_map("row_map_2d", m + 1);
  ColIdxType d_entries("entries_2d", nnz);
  ValuesType d_values("values_2d", nnz);

  auto h_row_map = Kokkos::create_mirror_view(d_row_map);
  auto h_entries = Kokkos::create_mirror_view(d_entries);
  auto h_values = Kokkos::create_mirror_view(d_values);

  // 3. Remplissage CSR sur l'hôte (colonnes triées : j-1, i-1, diag, i+1, j+1)
  h_row_map(0) = 0;
  int idx = 0;

  for (int j = 0; j < ny_in; ++j) {
    const bool on_neum_y = (j == 0 && neum_bottom) || (j == ny_in - 1 && neum_top);
    const double diag_y  = on_neum_y ? (1.0 * inv_hy2) : (2.0 * inv_hy2);

    for (int i = 0; i < nx_in; ++i) {
      const bool on_neum_x = (i == 0 && neum_left) || (i == nx_in - 1 && neum_right);
      const double diag_x  = on_neum_x ? (1.0 * inv_hx2) : (2.0 * inv_hx2);

      const double scale = (on_neum_x || on_neum_y) ? 0.5 : 1.0;
      const int row = id(i, j);

      // Voisin du bas (j - 1) -> colonne row - nx_in
      if (j > 0) {
        h_entries(idx) = id(i, j - 1);
        h_values(idx)  = -scale * inv_hy2;
        ++idx;
      }

      // Voisin de gauche (i - 1) -> colonne row - 1
      if (i > 0) {
        h_entries(idx) = id(i - 1, j);
        h_values(idx)  = -scale * inv_hx2;
        ++idx;
      }

      // Diagonale principale -> colonne row
      h_entries(idx) = row;
      h_values(idx)  = scale * (diag_x + diag_y - params.k * params.k);
      ++idx;

      // Voisin de droite (i + 1) -> colonne row + 1
      if (i < nx_in - 1) {
        h_entries(idx) = id(i + 1, j);
        h_values(idx)  = -scale * inv_hx2;
        ++idx;
      }

      // Voisin du haut (j + 1) -> colonne row + nx_in
      if (j < ny_in - 1) {
        h_entries(idx) = id(i, j + 1);
        h_values(idx)  = -scale * inv_hy2;
        ++idx;
      }

      h_row_map(row + 1) = idx;
    }
  }

  // 4. Copie vers le device et finalisation de la matrice CRS
  Kokkos::deep_copy(d_row_map, h_row_map);
  Kokkos::deep_copy(d_entries, h_entries);
  Kokkos::deep_copy(d_values, h_values);

  this->mat_A = CrsMatrixType("mat_A_2d", m, m, nnz, d_values, d_row_map, d_entries);
}


double HelmSystem_2D::sol_exacte( const std::vector<double> & point, const Parameters & params ){
  const double x = point[0];
  const double y = point[1];
      
  if (params.sol_exacte == 1)
  {
    return std::cos(params.m_sol * params.PI * x) * std::sin(params.PI * params.m_sol * y) + 2*x + 3*y + 1;
  }

  else if (params.sol_exacte == 2)
  {
    return std::sin(params.m_sol * params.PI * x) * std::sin(params.PI * params.m_sol * y);
  }

  else {return 0;}
}





