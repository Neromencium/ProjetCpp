#include <fstream>
#include "create_file.h"
#include <Kokkos_Core.hpp>


std::vector<double> to_std_vector(const VectorType& v) {
  const std::size_t n = v.extent(0);
  auto h_v = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), v);

  std::vector<double> out(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    out[i] = static_cast<double>(h_v(i));
  }
  return out;
}



void file_create1(const VectorType & X_GPU, const Parameters & params, HelmSystem * helm_system, const std::vector<double> & list_residu)
{
  std::vector<double> X = to_std_vector(X_GPU);
  
  std::ofstream file;
  int X_size = static_cast<int>(X.size());
  int list_res_size = static_cast<int>(list_residu.size());
  int max_boucle = std::max(X_size, list_res_size);
  double xi, sol_exacte_xi;

  const std::string step = "\t"; 
  // "NaN" pour que Gnuplot/Python l'ignore sans décaler les colonnes
  const std::string empty = "NaN"; 

  file = std::ofstream( "results/" + params.output );
    
  if ( X_size < max_boucle )
    {
      for (int i(0); i<X_size; i++)
        {
          xi = params.a_x + (i+1)*params.h_x;
          sol_exacte_xi = helm_system->sol_exacte({xi}, params);
          if ( params.sol_exacte_activated ){ file << xi << step << X[i] << step << sol_exacte_xi << step << list_residu[i] << step << i << std::endl; }
          else { file << xi << X[i] << step << list_residu[i] << step << i << std::endl; }
        }

      for (int i(X_size) ; i<max_boucle ; i++)
        {
          if ( params.sol_exacte_activated ){ file << empty << step << empty << step << empty << step << list_residu[i] << step << i << std::endl; }
          else { file << empty << step << empty << step << empty << step << list_residu[i] << step << i << std::endl; }
        }
    }

  else
    {
      for (int i(0); i<list_res_size; i++)
        {  
          xi = params.a_x + (i+1)*params.h_x;
          sol_exacte_xi = helm_system->sol_exacte({xi}, params);
          if ( params.sol_exacte_activated ){ file << xi << step << X[i] << step << sol_exacte_xi << step << list_residu[i] << step << i << std::endl; }
          else { file << xi << X[i] << step << list_residu[i] << step << i << std::endl; }
        }

      for (int i(list_res_size) ; i<max_boucle ; i++)
        {
          xi = params.a_x + (i+1)*params.h_x;
          sol_exacte_xi = helm_system->sol_exacte({xi}, params);
          if ( params.sol_exacte_activated ){ file << xi << step << X[i] << step << sol_exacte_xi << step << empty << step << empty << std::endl; }
          else { file << xi << X[i] << step << empty << step << empty << std::endl; }
        }
    }
  file.close();
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


void file_create2(const VectorType & X_GPU, const Parameters & params, HelmSystem * helm_system, const std::vector<double> & list_residu)
{
  std::vector<double> X = to_std_vector(X_GPU);
  
  std::ofstream file;
  int X_size = static_cast<int>(X.size());
  int list_res_size = static_cast<int>(list_residu.size());
  int max_boucle = std::max(X_size, list_res_size);
  double xi, yj, sol_exacte;

  int nx_in = params.n_x - 2;
  int ny_in = params.n_y - 2;
  int row;

  auto id = [nx_in](int i, int j) { return j * nx_in + i; };

  const std::string step = "\t"; 
  // "NaN" pour que Gnuplot/Python l'ignore sans décaler les colonnes
  const std::string empty = "NaN"; 

  file = std::ofstream( "results/" + params.output );
    
  if ( X_size < max_boucle )
    {
      for (int j(0); j<ny_in; j++)
        {
          for (int i(0); i<nx_in; i++)
            {
              xi = params.a_x + (i+1)*params.h_x;
              yj = params.a_y + (j+1)*params.h_y;
              row = id(i,j);
              sol_exacte = helm_system->sol_exacte({xi, yj}, params);
              if ( params.sol_exacte_activated ){ file << xi << step << yj << step << X[row] << step << sol_exacte
                                                       << step << list_residu[row] << step << row << std::endl; }
              else { file << xi << step << yj << step << X[row] << step << list_residu[row] << step << row << std::endl; }
            }
        }

      for (int i(X_size) ; i<max_boucle ; i++)
        {
          if ( params.sol_exacte_activated ){ file << empty << step << empty << step << empty << step << empty
                                                   << step << list_residu[i] << step << i << std::endl; }
          else { file << empty << step << empty << step << empty << step << empty << step << list_residu[i] << step << i << std::endl; }
        }
    }

  else
    {
      for (int j(0); j<ny_in; j++)
        {
          for (int i(0); i<nx_in; i++)
            {
              xi = params.a_x + (i+1)*params.h_x;
              yj = params.a_y + (j+1)*params.h_y;
              row = id(i,j);
              sol_exacte = helm_system->sol_exacte({xi, yj}, params);
              
              if (row < list_res_size)
                {
                  if ( params.sol_exacte_activated ){ file << xi << step << yj << step << X[row] << step << sol_exacte
                                                           << step << list_residu[row] << step << row << std::endl; }
                  else { file << xi << step << yj << step << X[row] << step << list_residu[row] << step << row << std::endl; }
                }
	      
              else
                {
                  if ( params.sol_exacte_activated ){ file << xi << step << yj << step << X[row] << step << sol_exacte
                                                           << step << empty << step << empty << std::endl; }
                  else { file << xi << step << yj << step << X[row] << step << empty << step << empty << std::endl; }
                }
            }
        }
    }
  file.close();
}
