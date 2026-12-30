#ifndef _METH_RES_H
#define _METH_RES_H

#include <iostream>
#include "parameters.h"
#include "eq_helm.h"
#include "source_term.h"
#include "precond.h"


class AlgoIteratif
{
 public :
  virtual ~AlgoIteratif() {}

  virtual void res_system( const Parameters & params, const HelmSystem * helm_system, const SourceTerm * source_term, const Precond * precond,
			   Eigen::VectorXd & X, std::vector<double> & list_residu ) = 0;
};


// La fabrique associée.
AlgoIteratif * get_algo( const Parameters & params );
////////////////////////



/**********************
 * Les classes filles.
 **********************/


class Grad_Conj : public AlgoIteratif
{
 public :
  virtual void res_system( const Parameters & params, const HelmSystem * helm_system, const SourceTerm * source_term, const Precond * precond,
			   Eigen::VectorXd & X, std::vector<double> & list_residu ) override;
};


class Gmres : public AlgoIteratif
{
 public :
  int restart;
  Gmres( const int restart_entry ){restart = restart_entry;}
  virtual void res_system( const Parameters & params, const HelmSystem * helm_system, const SourceTerm * source_term, const Precond * precond,
			   Eigen::VectorXd & X, std::vector<double> & list_residu ) override;
};


class BiCGSTAB : public AlgoIteratif
{
 public :
  virtual void res_system( const Parameters & params, const HelmSystem * helm_system, const SourceTerm * source_term, const Precond * precond,
			   Eigen::VectorXd & X, std::vector<double> & list_residu ) override;
};


// Gauss-Seidel Rouge Noir
class RBGS : public AlgoIteratif
{
 public :
  virtual void res_system( const Parameters & params, const HelmSystem * helm_system, const SourceTerm * source_term, const Precond * precond,
			   Eigen::VectorXd & X, std::vector<double> & list_residu ) override;
};


#endif
