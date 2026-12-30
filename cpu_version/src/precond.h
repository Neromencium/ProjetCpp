#ifndef _PRECOND_H
#define _PRECOND_H

#include <Eigen/Sparse>
#include <iostream>
#include "parameters.h"


// Décomposition de Cholesky incomplète généralisée pour le 1D et 2D
inline Eigen::SparseMatrix<double, Eigen::RowMajor>
incompleteCholesky(const Eigen::SparseMatrix<double, Eigen::RowMajor>& A) {
  const int N = static_cast<int>(A.rows());
  Eigen::SparseMatrix<double, Eigen::RowMajor> L(N, N);

  // Pré-allocation sur la base du nombre de non-zéros de la partie triangulaire inférieure
  Eigen::VectorXi nnz_per_row = Eigen::VectorXi::Zero(N);
  for (int i = 0; i < N; ++i) {
    for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it(A, i); it; ++it) {
      if (it.col() <= i) {
        ++nnz_per_row[i];
      }
    }
  }
  L.reserve(nnz_per_row);

  // Diagonale stockée à part pour un accès en O(1)
  std::vector<double> diag_L(N, 0.0);

  for (int i = 0; i < N; ++i) {
    double diag = 0.0;

    for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it(A, i); it; ++it) {
      const int j = static_cast<int>(it.col());
      if (j > i) break; // RowMajor garantit des colonnes triées

      if (j < i) {
        double sum = it.value();

        // Produit scalaire entre la ligne i (déjà insérée) et la ligne j de L (pour k < j)
        Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it_i(L, i);
        Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it_j(L, j);

        while (it_i && it_j && it_i.col() < j && it_j.col() < j) {
          if (it_i.col() == it_j.col()) {
            sum -= it_i.value() * it_j.value();
            ++it_i;
            ++it_j;
          } else if (it_i.col() < it_j.col()) {
            ++it_i;
          } else {
            ++it_j;
          }
        }

        const double val = sum / diag_L[j];
        L.insert(i, j) = val;
      } else { // j == i
        diag = it.value();
      }
    }

    // Soustraction de la somme des carrés des L_{ik} (k < i) sur la ligne i
    for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it_i(L, i); it_i; ++it_i) {
      if (it_i.col() < i) {
        diag -= it_i.value() * it_i.value();
      }
    }

    if (diag <= 0.0) {
      std::cerr << "Avertissement : pivot non positif en ligne " << i
                << " (" << diag << "), remplacement par 1e-12\n";
      diag = 1e-12;
    }

    const double l_ii = std::sqrt(diag);
    diag_L[i] = l_ii;
    L.insert(i, i) = l_ii;
  }

  L.makeCompressed();
  return L;
}


///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


class Precond
{
 public :
  virtual ~Precond() {}

  virtual void apply_precond( const Eigen::SparseMatrix<double, Eigen::RowMajor>& mat_A, const Eigen::VectorXd& r, Eigen::VectorXd& z ) const = 0;
};


// La fabrique associée.
Precond * get_precond( const Parameters & params, const Eigen::SparseMatrix<double, Eigen::RowMajor>& mat_A );
////////////////////////



/**********************
 * Les classes filles.
 **********************/


// Préconditionneur identitée
class Identity : public Precond
{
 public :
  virtual void apply_precond( const Eigen::SparseMatrix<double, Eigen::RowMajor>& mat_A, const Eigen::VectorXd& r, Eigen::VectorXd& z ) const override;
};


// Préconditionneur Gauss-Seidel
class GS : public Precond
{
 public :
  virtual void apply_precond( const Eigen::SparseMatrix<double, Eigen::RowMajor>& mat_A, const Eigen::VectorXd& r, Eigen::VectorXd& z ) const override;
};


// Préconditionneur Cholesky Incomplet
class Cholesky : public Precond
{
 public :
  Eigen::SparseMatrix<double, Eigen::RowMajor> mat_L_chol;

  Cholesky( const Eigen::SparseMatrix<double, Eigen::RowMajor> mat_A ){
    mat_L_chol = incompleteCholesky( mat_A );
  }
  
  virtual void apply_precond( const Eigen::SparseMatrix<double, Eigen::RowMajor>& mat_A, const Eigen::VectorXd& r, Eigen::VectorXd& z ) const override;
};



#endif
