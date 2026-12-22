#ifndef _SOURCE_HELM_H
#define _SOURCE_HELM_H

#include "parameters.h"
#include <Kokkos_Core.hpp>
#include <iostream>


using VectorType = Kokkos::View<double*, Kokkos::DefaultExecutionSpace>;


class SourceTerm
{
public :
  virtual ~SourceTerm() {}

  virtual void create_source( const Parameters & params ) = 0;
  VectorType vect_b;
};


// La fabrique associée.
SourceTerm * get_source_term( const Parameters & params );
////////////////////////



/**********************
 * Les classes filles.
 **********************/


class SourceTerm_1D : public SourceTerm
{
public :
  virtual void create_source( const Parameters & params ) override;
};


class SourceTerm_2D : public SourceTerm
{
public :
  virtual void create_source( const Parameters & params ) override;
};


#endif
