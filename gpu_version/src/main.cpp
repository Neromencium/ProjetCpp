#include "parameters.h"
#include "eq_helm.h"
#include "source_term.h"
#include "meth_res.h"
#include "create_file.h"
#include "gpfile_create.h"
#include "mode_perf.h"

#include <string>
#include <fstream>
#include <cstdlib>
#include <algorithm>
#include <random>
#include <Kokkos_Core.hpp>



// Fonction permettant d'afficher les informations liées à où sont stockées la matrice et la mémoire
// Ça permet de s'assurer que l'on exécute tout bien sur le GPU
template <typename MatrixType>
void print_matrix_location(const MatrixType& A, const char* name = "mat_A") {
  std::cout << "[" << name << "] "
            << "exec_space = " << typename MatrixType::execution_space().name()
            << ", mem_space = " << typename MatrixType::memory_space().name()
            << ", row_map_mem = " << typename decltype(A.graph.row_map)::memory_space().name()
            << ", values_mem = " << typename decltype(A.values)::memory_space().name()
            << std::endl;
}



int main( int argc, char ** argv )
{

  // Arguments du programme
  if (argc!=2) {
    std::cerr << "usage: " << argv[0] << " <input.toml>" << std::endl;
    exit(-1);
  }
  // Sinon : le nom du fichier est dans argv[1]
  const std::string filename = argv[1];


  Kokkos::initialize(argc, argv);
  {
  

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
    print_matrix_location( helm_system->mat_A);

    std::cout << "Matrice A symétrique ? (0 = non, 1 = oui) : " << isSymmetric( helm_system->mat_A, 1e-12 ) << std::endl;

    SourceTerm * source_term = get_source_term( params );
    source_term->create_source( params );

    Precond * precond = get_precond( params, helm_system->mat_A );

    AlgoIteratif * algo = get_algo( params );
  

    /*************************
     * 3 - Calcul de la solution et de l'erreur finale (si il y a solution exacte) ou étude de performance
     *************************/

  
    std::vector<double> list_residu;
    VectorType X;

    if (!params.mode_perf) {
    
      const int N = (params.n_x - 2) *
	(params.dimension > 1 ? params.n_y - 2 : 1) *
	(params.dimension > 2 ? params.n_z - 2 : 1);

      X = VectorType("X", N);
      auto h_X = Kokkos::create_mirror_view(X);

      std::mt19937 gen(42);
      std::uniform_real_distribution<double> dist(-1.0, 1.0);
      for (int i = 0; i < N; ++i) {
	h_X(i) = dist(gen);
      }
      Kokkos::deep_copy(X, h_X);

      algo->res_system(params, helm_system, source_term, precond, X, list_residu);
    
    }

    else {
      perf_study(params, helm_system, source_term, algo);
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
  Kokkos::finalize();
  
}
