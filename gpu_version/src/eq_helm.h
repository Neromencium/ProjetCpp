#ifndef _EQ_HELM_H
#define _EQ_HELM_H

#include "parameters.h"
#include <Kokkos_Core.hpp>
#include <KokkosSparse_CrsMatrix.hpp>
#include <iostream>


using CrsMatrixType = KokkosSparse::CrsMatrix<
    double,
    int,
    Kokkos::DefaultExecutionSpace,
    void,
    int>;


class HelmSystem
{
 public :
  virtual ~HelmSystem() {}

  virtual void create_A( const Parameters & params ) = 0;
  CrsMatrixType mat_A;

  virtual double sol_exacte( const std::vector<double> & point, const Parameters & params ) = 0; 
};



// La fabrique associée.
HelmSystem * get_helm_system( const Parameters & params );
////////////////////////


// Fonction la symétrie d'une matrice
bool isSymmetric(const CrsMatrixTypr & mat, double tol);


/**********************
 * Les classes filles.
 **********************/


class HelmSystem_1D : public HelmSystem
{
 public:
  virtual void create_A( const Parameters & params ) override;
  virtual double sol_exacte( const std::vector<double> & point, const Parameters & params ) override;
};


class HelmSystem_2D : public HelmSystem
{
 public:
  virtual void create_A( const Parameters & params ) override;
  virtual double sol_exacte( const std::vector<double> & point, const Parameters & params ) override;
};


#endif
