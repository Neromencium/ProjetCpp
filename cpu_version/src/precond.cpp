#include "precond.h"
#include "parameters.h"
#include <cmath>
#include <Eigen/Dense>
#include <iostream>


// Fonction qui coorespond à la fabrique
Precond * get_precond( const Parameters & params, const Eigen::SparseMatrix<double, Eigen::RowMajor>& mat_A )
{ 
  if (params.precond_type == 0) {
    return new Identity();
  }
  else if (params.precond_type == 1){
    return new GS();
  }
  else if (params.precond_type == 2){
    return new Cholesky( mat_A );
  }

  else {
    std::cerr << "Precond inconnu" << std::endl;
    exit(-2);
    return NULL;
  }
}


/**********************
* Les classes filles.
**********************/


// Préconditionneur identitée
void Identity::apply_precond( const Eigen::SparseMatrix<double, Eigen::RowMajor>& mat_A, const Eigen::VectorXd& r, Eigen::VectorXd& z ) const{
  z = r;
}


// Préconditionneur Gauss-Seidel
void GS::apply_precond( const Eigen::SparseMatrix<double, Eigen::RowMajor>& mat_A, const Eigen::VectorXd& r, Eigen::VectorXd& z ) const{

  Eigen::VectorXd q = mat_A.triangularView<Eigen::Lower>().solve(r);
  Eigen::VectorXd p = mat_A.diagonal().asDiagonal() * q;
  z = mat_A.triangularView<Eigen::Upper>().solve(p);
}


// Préconditionneur Cholesky Incomplet
void Cholesky::apply_precond( const Eigen::SparseMatrix<double, Eigen::RowMajor>& mat_A, const Eigen::VectorXd& r, Eigen::VectorXd& z ) const{

  Eigen::VectorXd y = this->mat_L_chol.triangularView<Eigen::Lower>().solve(r);
  z = this->mat_L_chol.transpose().triangularView<Eigen::Upper>().solve(y);
}


