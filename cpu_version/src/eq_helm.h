#ifndef _EQ_HELM_H
#define _EQ_HELM_H

#include "parameters.h"
#include <Eigen/Sparse>
#include <iostream>


class HelmSystem
{
 public :
  virtual ~HelmSystem() {}

  virtual void create_A( const Parameters & params ) = 0;
  Eigen::SparseMatrix<double, Eigen::RowMajor> mat_A;

  virtual double sol_exacte( const std::vector<double> & point, const Parameters & params ) = 0; 
};



// La fabrique associée.
HelmSystem * get_helm_system( const Parameters & params );
////////////////////////


// Fonction la symétrie d'une matrice
bool isSymmetric(const Eigen::SparseMatrix<double>& mat, double tol);


/**********************
 * Les classes filles.
 **********************/


// Cas 1D
class HelmSystem_1D : public HelmSystem
{
 public:
  virtual void create_A( const Parameters & params ) override;
  virtual double sol_exacte( const std::vector<double> & point, const Parameters & params ) override;
};


// Cas 2D
class HelmSystem_2D : public HelmSystem
{
 public:
  virtual void create_A( const Parameters & params ) override;
  virtual double sol_exacte( const std::vector<double> & point, const Parameters & params ) override;
};


#endif
