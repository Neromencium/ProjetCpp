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

// Fonction pour tester la symétrie d'une matrice
bool isSymmetric(const Eigen::SparseMatrix<double>& mat, double tol) {
    if (mat.rows() != mat.cols()) return false;

    Eigen::SparseMatrix<double> diff = mat - Eigen::SparseMatrix<double>(mat.transpose());
    
    for (int k = 0; k < diff.outerSize(); ++k) {
        for (typename Eigen::SparseMatrix<double>::InnerIterator it(diff, k); it; ++it) {
            if (std::abs(it.value()) > tol) {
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
    this->mat_A.resize(0, 0);
    return;
  }

  double inv_h2 = 1.0 / (params.h_x * params.h_x);
  double d = 2.0 * inv_h2 - std::pow(params.k, 2);

  std::vector<Eigen::Triplet<double>> triplets;
  // Préallocation de la tridiagonale
  // Au plus 3 non-zéros par ligne (diagonale inférieure, diagonale, diagonale supérieure)
  triplets.reserve(static_cast<std::size_t>(3 * m));

  for (int i = 0; i < m; ++i) {
    // Diagonale principale
    triplets.emplace_back(i, i, d);

    // Sous-diagonale (i, i - 1)
    if (i > 0) {
      triplets.emplace_back(i, i - 1, -1.0 * inv_h2);
    }

    // Sur-diagonale (i, i + 1)
    if (i < m - 1) {
      triplets.emplace_back(i, i + 1, -1.0 * inv_h2);
    }
  }

  this->mat_A.resize(m, m);
  this->mat_A.setFromTriplets(triplets.begin(), triplets.end());

  // Conditions aux limites sur les lignes 0 et m - 1
  if (params.list_cond_1D(0) == 1) {
    for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it(this->mat_A, 0); it; ++it) {
      it.valueRef() /= 2.0;
    }
  }

  if (params.list_cond_1D(1) == 1) {
    for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it(this->mat_A, m - 1); it; ++it) {
      it.valueRef() /= 2.0;
    }
  }

  this->mat_A.makeCompressed();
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
    this->mat_A.resize(0, 0);
    return;
  }

  const int m = nx_in * ny_in;
  const double inv_hx2 = 1.0 / (params.h_x * params.h_x);
  const double inv_hy2 = 1.0 / (params.h_y * params.h_y);

  // Boléen disant s'il y a oui ou non une condition de Neumann sur chaque côté
  const bool neum_left   = (params.list_cond_2D(0) == 1);
  const bool neum_right  = (params.list_cond_2D(1) == 1);
  const bool neum_bottom = (params.list_cond_2D(2) == 1);
  const bool neum_top    = (params.list_cond_2D(3) == 1);

  // On réserve les 5 "diagonales"
  std::vector<Eigen::Triplet<double>> triplets;
  triplets.reserve(static_cast<std::size_t>(5 * m));

  auto id = [nx_in](int i, int j) { return j * nx_in + i; };

  
  for (int j = 0; j < ny_in; ++j) {
    // Est-ce qu'il y a une condition de Neumann sur le bord vertical où on est positionné
    const bool on_neum_y = (j == 0 && neum_bottom) || (j == ny_in - 1 && neum_top);

    // Calcul en conséquence de la diagonale de la matrice engendrée par y 
    const double diag_y  = on_neum_y ? (1.0 * inv_hy2) : (2.0 * inv_hy2);

    for (int i = 0; i < nx_in; ++i) {
      // Est-ce qu'il y a une condition de Neumann sur le bord horizontal où on est positionné
      const bool on_neum_x = (i == 0 && neum_left) || (i == nx_in - 1 && neum_right);

      // Calcul en conséquence de la diagonale de la matrice engendrée par x
      const double diag_x  = on_neum_x ? (1.0 * inv_hx2) : (2.0 * inv_hx2);

      // Facteur 0.5 appliqué une seule fois si au moins un bord adjacent est Neumann
      const double scale = (on_neum_x || on_neum_y) ? 0.5 : 1.0;

      const int row = id(i, j);
      triplets.emplace_back(row, row, scale * (diag_x + diag_y - params.k * params.k));

      if (i > 0)         triplets.emplace_back(row, id(i - 1, j), -scale * inv_hx2);
      if (i < nx_in - 1) triplets.emplace_back(row, id(i + 1, j), -scale * inv_hx2);
      if (j > 0)         triplets.emplace_back(row, id(i, j - 1), -scale * inv_hy2);
      if (j < ny_in - 1) triplets.emplace_back(row, id(i, j + 1), -scale * inv_hy2);
    }
  }

  this->mat_A.resize(m, m);
  this->mat_A.setFromTriplets(triplets.begin(), triplets.end());
  this->mat_A.makeCompressed();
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





