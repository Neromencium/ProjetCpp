/**
 * Une classe qui stocke/encapsule les différents paramètres du code de calcul.
 * Cette classe pourrait être remplie depuis un fichier de paramètres.
 **/

#ifndef _PARAMETERS_H
#define _PARAMETERS_H

#include <string>
#include <iostream>
#include <toml11/single_include/toml.hpp>
#include <functional>

class Parameters
{
public:

  const double PI = std::acos(-1.0); // Le nombre pi
  
  std::string output = "";           // Nom du fichier de sortie ; "" pour aucun
  bool debug = false;                // Affichage du debug ?
   
  int dimension = 2;
  int algo_type = 0;
  int precond_type = 0;

  int sol_exacte = 0;
  bool sol_exacte_activated = false;
  std::function<double(double, double, double)> function_source;
  double m_sol = 0.0;
  
  int n_iter_max = 1000;
  int restart;
  bool save_output = false;          // Enregistrement du fichier de sortie
  
  double tol;                        // Tolérance pour les méthodes itératives
  double k;                          // Nombre d'onde

  double a_x, b_x;
  int n_x;                           // Nombre de découpage/noeuds de l'intervalle en x
  double h_x;
  std::vector<double> list_x;

  double a_y, b_y;
  int n_y;                           // Nombre de découpage/noeuds de l'intervalle en y
  double h_y;
  std::vector<double> list_y;

  double a_z, b_z;
  int n_z;                           // Nombre de découpage/noeuds de l'intervalle en z
  double h_z;
  std::vector<double> list_z;

  std::vector<int> list_cond_1D{2}, list_cond_2D{4}, list_cond_3D{6};  
  std::vector<double> list_val_cond_1D{2}, list_val_cond_2D{4}, list_val_cond_3D{6};
  
  bool mode_perf = false;
  std::vector<int> list_n_perf;
  std::vector<int> list_fix;
  
    
  // Construit les paramètres à partir du nom de fichier
  void read_from_file( const std::string & filename );
  
  // Affiche le contenu de la classe vers l'output (par défaut : std::cout), comme par exemple un fichier.
  void print( std::ostream & output = std::cout ) const;
   
  toml::value tomlfile;        // La structure de données lue par toML pour utilisation ultérieure
};

#endif
