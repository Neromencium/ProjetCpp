#include "parameters.h"
#include "eq_helm.h"
#include "source_term.h"
#include "meth_res.h"
#include "gpfile_create.h"

#include <string>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <fstream>
#include <cstdlib>
#include <algorithm>



int main( int argc, char ** argv )
{

  // Arguments du programme
  if (argc!=2) {
    std::cerr << "usage: " << argv[0] << " <input.toml>" << std::endl;
    exit(-1);
  }
  // Sinon : le nom du fichier est dans argv[1]
  const std::string filename = argv[1];
  
  
  /*************************
   * 1 - Affichage des paramètres choisis
   *************************/
  Parameters params;
  params.read_from_file( filename );
        
  //if (params.debug) { params.print(); }
  params.print();


  /*************************
   * 2 - Initialisation du sytème linéaire, terme source, préconditionneur et méthode de résolution
   *************************/

  HelmSystem * helm_system = get_helm_system( params );
  helm_system->create_A( params );

  SourceTerm * source_term = get_source_term( params );
  source_term->create_source( params );

  Precond * precond = get_precond( params, helm_system->mat_A );

  AlgoIteratif * algo = get_algo( params );


  /*************************
   * 3 - Calcul de la solution
   *************************/

  std::vector<double> list_residu;
  Eigen::VectorXd X = Eigen::VectorXd::Random(params.n_x - 2);
  algo->res_system( params, helm_system, source_term, precond, X, list_residu );


  /*************************
   * 4 - Enregistrement de la solution et de l'évolution du résidu
   *************************/

  std::ofstream file;
  int X_size = static_cast<int>(X.size());
  int list_res_size = static_cast<int>(list_residu.size());
  int max_boucle = std::max(X_size, list_res_size);
  double xi, sol_exacte_xi;

  const std::string step = "\t"; 
  // "NaN" pour que Gnuplot/Python l'ignore sans décaler les colonnes
  const std::string empty = "NaN"; 

  
  if (params.save_output)
  {
    file = std::ofstream( "results/" + params.output );
    
    if ( X_size < max_boucle )
    {
      for (int i(0); i<X_size; i++)
        {
          xi = params.a_x + (i+1)*params.h_x;
          sol_exacte_xi = helm_system->sol_exacte(xi, params);
          if ( params.sol_exacte_activated ){ file << xi << step << X(i) << step << sol_exacte_xi << step << list_residu[i] << step << i << std::endl; }
          else { file << xi << X(i) << step << list_residu[i] << std::endl; }
        }

      for (int i(X_size) ; i<max_boucle ; i++)
        {
          if ( params.sol_exacte_activated ){ file << empty << step << empty << step << empty << step << list_residu[i] << step << i << std::endl; }
          else { file << empty << step << empty << step << list_residu[i] << std::endl; }
        }
    }

    else
    {
      for (int i(0); i<list_res_size; i++)
        {  
          xi = params.a_x + (i+1)*params.h_x;
          sol_exacte_xi = helm_system->sol_exacte(xi, params);
          if ( params.sol_exacte_activated ){ file << xi << step << X(i) << step << sol_exacte_xi << step << list_residu[i] << step << i << std::endl; }
          else { file << xi << step << X(i) << step << list_residu[i] << std::endl; }
        }

      for (int i(list_res_size) ; i<max_boucle ; i++)
        {
          xi = params.a_x + (i+1)*params.h_x;
          sol_exacte_xi = helm_system->sol_exacte(xi, params);
          if ( params.sol_exacte_activated ){ file << xi << step << X(i) << step << sol_exacte_xi << step << empty << step << empty << std::endl; }
          else { file << xi << step << X(i) << step << empty << step << empty << std::endl; }
        }
    }
    file.close();
  }

  
  if (params.save_output){gpcreate1(params);}
  
}
