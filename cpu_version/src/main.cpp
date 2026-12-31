#include "parameters.h"
#include "eq_helm.h"
#include "source_term.h"
#include "meth_res.h"
#include "create_file.h"
#include "gpfile_create.h"
#include "mode_perf.h"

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
  helm_system->create_A( params );  // Création de la matrice A

  std::cout << "Matrice A symétrique ? (0 = non, 1 = oui) : " << isSymmetric( helm_system->mat_A, 1e-12 ) << std::endl;

  SourceTerm * source_term = get_source_term( params );
  source_term->create_source( params );  // Création du terme source

  Precond * precond = get_precond( params, helm_system->mat_A );

  AlgoIteratif * algo = get_algo( params );
  

  /*************************
   * 3 - Calcul de la solution et de l'erreur finale (si il y a solution exacte) ou étude de performance
   *************************/

  std::vector<double> list_residu;

  Eigen::VectorXd X;

  // Calcul de la solution nuémrique et exacte si elle eciste pour une taille de matrice donnée
  if (params.mode_perf == false)
    { 
      X = Eigen::VectorXd::Random( (params.n_x - 2) *
				   (params.dimension > 1 ? params.n_y - 2 : 1) );
 
      algo->res_system( params, helm_system, source_term, precond, X, list_residu );
    }

  // Étude du temps de calcul en fonction de la taille de la matrice
  else
    {
      perf_study(params, helm_system, source_term, algo);
    }

  
  //***************************************

  
  // Calcul de l'erreur quand il y a solution exacte et que l'on ne fait pas d'étude du temps de calcul
  if (params.sol_exacte_activated && params.mode_perf == false)
    {
    
      double err = 0.0;

      switch(params.dimension)
        {
        case 1 :    
          for (int i(0); i<params.n_x - 2; i++)
            {
              double xi = params.a_x + (i+1)*params.h_x;
              err = std::max( err, std::abs( X(i) - helm_system->sol_exacte({xi}, params) ) );
            }  
          break;

        case 2:
	  int nx_in = params.n_x - 2 ;
	  auto id = [nx_in](int i, int j) { return j * nx_in + i; };

	  for (int j(0); j<params.n_y - 2; j++)
	    {
	      double yj = params.a_y + (j+1)*params.h_y;
	      
	      for (int i(0); i<params.n_x - 2; i++)
		{
		  double xi = params.a_x + (i+1)*params.h_x;
		  const int row = id(i, j);
		  
		  err = std::max( err, std::abs( X(row) - helm_system->sol_exacte({xi, yj}, params) ) );
		}
	    }
               
          break;
        }

      std::cout << "Erreur : " << err << std::endl;
    }

  
  /*************************
   * 4 - Enregistrement de la solution et de l'évolution du résidu
   *************************/

  if (params.save_output && params.dimension == 1 && params.mode_perf == false){file_create1(X, params, helm_system, list_residu);}
  if (params.save_output && params.dimension == 2 && params.mode_perf == false){file_create2(X, params, helm_system, list_residu);}
  
  if (params.save_output && params.dimension == 1 && params.mode_perf == false){gpcreate1(params);}
  if (params.save_output && params.dimension == 2 && params.mode_perf == false){gpcreate2(params);}
  
  if (params.save_output && params.mode_perf == true){gpcreate_perf(params);}
  
}
