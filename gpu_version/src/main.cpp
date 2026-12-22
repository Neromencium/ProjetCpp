#include <Kokkos_Core.hpp>
#include <toml11/single_include/toml.hpp>
#include <iostream>
#include <fstream>

int main(int argc, char* argv[]) {
  Kokkos::initialize(argc, argv);
  {
    std::cout << "Kokkos initialisé avec succès\n";
  }
  Kokkos::finalize();

  std::ofstream file;
  file = std::ofstream( "results/test.dat" );

  file << "test";

  file.close();
  
  return 0;
}
