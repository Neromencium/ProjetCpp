#include <fstream>
#include "create_file.h"


void file_create1(const Eigen::VectorXd & X, const Parameters & params, HelmSystem * helm_system, const std::vector<double> & list_residu)
{
  std::ofstream file_sol;
  std::ofstream file_res;
  
  int X_size = static_cast<int>(X.size());
  int list_res_size = static_cast<int>(list_residu.size());

  double xi, sol_exacte_xi;

  const std::string step = "\t";
  
  file_sol = std::ofstream( "results/" + params.output );
  file_res = std::ofstream( "results/residu_" + params.output );

  
  // Fichier de sortie de la solution numérique et exacte si elle existe
  if (file_sol)
    {
      for (int i(0); i<X_size; i++)
	{
	  xi = params.a_x + (i+1)*params.h_x;
          sol_exacte_xi = helm_system->sol_exacte({xi}, params);

	  if ( params.sol_exacte_activated ){ file_sol << xi << step << X(i) << step << sol_exacte_xi << std::endl; }
          else { file_sol << xi << step << X(i) << std::endl; }
	}
      file_sol.close();
    }

  // Fichier de sortie du résidu
  if (file_res)
    {
      for (int i(0); i<list_res_size; i++)
	{
	  file_res << i << step << list_residu[i] << std::endl;
	}
      file_res.close();
    }
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


void file_create2(const Eigen::VectorXd & X, const Parameters & params, HelmSystem * helm_system, const std::vector<double> & list_residu)
{
  std::ofstream file_sol;
  std::ofstream file_res;
  
  int list_res_size = static_cast<int>(list_residu.size());

  double xi, yj, sol_exacte;

  int nx_in = params.n_x - 2;
  int ny_in = params.n_y - 2;
  int row;

  auto id = [nx_in](int i, int j) { return j * nx_in + i; };

  const std::string step = "\t"; 

  file_sol = std::ofstream( "results/" + params.output );
  file_res = std::ofstream( "results/residu_" + params.output );


  // Fichier de sortie de la solution numérique et exacte si elle existe
  if (file_sol)
    {
      for (int j(0); j<ny_in; j++)
        {
          for (int i(0); i<nx_in; i++)
            {
	      xi = params.a_x + (i+1)*params.h_x;
              yj = params.a_y + (j+1)*params.h_y;
	      row = id(i,j);
              sol_exacte = helm_system->sol_exacte({xi, yj}, params);

	      if ( params.sol_exacte_activated ){ file_sol << xi << step << yj << step << X(row) << step << sol_exacte << std::endl; }
              else { file_sol << xi << step << yj << step << X(row) << std::endl; }	      
	    }
	}
      file_sol.close();
    }

  // Fichier de sortie du résidu
  if (file_res)
    {
      for (int i(0); i<list_res_size; i++)
	{
	  file_res << i << step << list_residu[i] << std::endl;
	}
      file_res.close();
    }
}
