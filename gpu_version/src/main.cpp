#include <Kokkos_Core.hpp>
#include <toml11/single_include/toml.hpp>
#include <iostream>

int main(int argc, char* argv[]) {
  Kokkos::initialize(argc, argv);
  {
    std::cout << "Kokkos initialisé avec succès\n";
  }
  Kokkos::finalize();
  return 0;
}
