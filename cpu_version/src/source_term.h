#ifndef _SOURCE_HELM_H
#define _SOURCE_HELM_H

#include "parameters.h"
#include <Eigen/Dense>
#include <iostream>


class SourceTerm
{
public :
  virtual ~SourceTerm() {}

  virtual void create_source( const Parameters & params ) = 0;
  Eigen::VectorXd vect_b;
};


// La fabrique associée.
SourceTerm * get_source_term( const Parameters & params );
////////////////////////



/**********************
 * Les classes filles.
 **********************/


// Cas 1D
class SourceTerm_1D : public SourceTerm
{
public :
  virtual void create_source( const Parameters & params ) override;
};


// Cas 2D
class SourceTerm_2D : public SourceTerm
{
public :
  virtual void create_source( const Parameters & params ) override;
};


#endif
