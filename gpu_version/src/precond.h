#ifndef _PRECOND_H
#define _PRECOND_H

#include <Eigen/Sparse>
#include <iostream>
#include "parameters.h"



inline Eigen::SparseMatrix<double, Eigen::RowMajor> incompleteCholesky1D(const Eigen::SparseMatrix<double, Eigen::RowMajor>& A) {
  const int N = static_cast<int>(A.rows());
  Eigen::SparseMatrix<double> L(N, N);
  L.reserve(Eigen::VectorXi::Constant(N, 2));

  for (int i = 0; i < N; ++i) {
    double diag = A.coeff(i, i);

    if (i > 0) {
      double l_im1 = L.coeff(i, i - 1);
      diag -= l_im1 * l_im1;
    }

    if (diag <= 0.0) {
      std::cerr << "Avertissement : pivot non positif en ligne " << i << "\n";
      diag = 1e-12;
    }

    double l_ii = std::sqrt(diag);
    L.insert(i, i) = l_ii;

    if (i + 1 < N) {
      double a_ip1 = A.coeff(i + 1, i);
      if (a_ip1 != 0.0) {
        L.insert(i + 1, i) = a_ip1 / l_ii;
      }
    }
  }

  L.makeCompressed();
  return L;
}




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


class Identity : public Precond
{
 public :
  virtual void apply_precond( const Eigen::SparseMatrix<double, Eigen::RowMajor>& mat_A, const Eigen::VectorXd& r, Eigen::VectorXd& z ) const override;
};


class GS : public Precond
{
 public :
  virtual void apply_precond( const Eigen::SparseMatrix<double, Eigen::RowMajor>& mat_A, const Eigen::VectorXd& r, Eigen::VectorXd& z ) const override;
};


class Cholesky : public Precond
{
 public :
  Eigen::SparseMatrix<double, Eigen::RowMajor> mat_L_chol;

  Cholesky( const Eigen::SparseMatrix<double, Eigen::RowMajor> mat_A ){
    mat_L_chol = incompleteCholesky1D( mat_A );
  }
  
  virtual void apply_precond( const Eigen::SparseMatrix<double, Eigen::RowMajor>& mat_A, const Eigen::VectorXd& r, Eigen::VectorXd& z ) const override;
};



#endif
