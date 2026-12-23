#include "gpfile_create.h"
#include "parameters.h"
#include <iostream>
#include <string>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <cstdlib>



void gpcreate1(const Parameters & params){

  // Extraction du nom de base de l'output sans l'extension .dat
  std::string file_name = params.output;
  file_name.erase(file_name.size() - 4);


  // Le fichier de données des invariants : "results/HPI_" + params.output
  std::string data_filename = "results/" + params.output;

  
  // Création du script Gnuplot
  std::ofstream gp_file_sol("gnuplot_script/sol_trace_" + file_name + ".gp");
  std::ofstream gp_file_res("gnuplot_script/res_trace_" + file_name + ".gp");

  if (gp_file_sol.is_open()) {
    gp_file_sol << "set terminal qt enhanced size 800,600\n";
    gp_file_sol << "set autoscale x\n";
    gp_file_sol << "set autoscale y\n";
    gp_file_sol << "set xlabel \"x\"\n";
    gp_file_sol << "set ylabel \"u(x)\"\n";
    gp_file_sol << "set grid\n";

    gp_file_sol << "plot \"" << data_filename << "\" using 1:2 with lines lw 1.5 title \"Solution approchée\"\n\n";
    if (params.sol_exacte_activated)
      {
        gp_file_sol << "replot \"" << data_filename << "\" using 1:3 with lines lw 1.5 title \"Solution exacte\"\n\n";
      }

    gp_file_sol << "pause -1";
    gp_file_sol.close();
        
    std::cout << "Script Gnuplot du tracé des solutions dans gnuplot_script/sol_trace_" << file_name << ".gp" << std::endl;
  }
  
  else {
    std::cerr << "Erreur lors de la création du script Gnuplot du tracé des solutions !" << std::endl;
  }


  
  if (gp_file_res.is_open()) {
    gp_file_res << "set terminal qt enhanced size 800,600\n";
    gp_file_res << "set autoscale x\n";
    gp_file_res << "set autoscale y\n";
    gp_file_res << "set xlabel \"x\"\n";
    gp_file_res << "set ylabel \"Résidu\"\n";
    gp_file_res << "set grid\n";
    gp_file_res << "set logscale xy\n";

    if (params.sol_exacte_activated)
      {
        gp_file_res << "plot \"" << data_filename << "\" using 5:4 with lines lw 1.5 title \"Résidu\"\n\n";
      }
    else
      {
        gp_file_res << "plot \"" << data_filename << "\" using 4:3 with lines lw 1.5 title \"Résidu\"\n\n";
      } 

    gp_file_res << "pause -1";
    gp_file_res.close();
        
    std::cout << "Script Gnuplot du tracé du résidu dans gnuplot_script/res_trace_" << file_name << ".gp" << std::endl;
  }
  
  else {
    std::cerr << "Erreur lors de la création du script Gnuplot du tracé du résidu !" << std::endl;
  }
  
}



////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////



void gpcreate2(const Parameters & params){

  // Extraction du nom de base de l'output sans l'extension .dat
  std::string file_name = params.output;
  file_name.erase(file_name.size() - 4);


  // Le fichier de données des invariants : "results/HPI_" + params.output
  std::string data_filename = "results/" + params.output;

  
  // Création du script Gnuplot
  std::ofstream gp_file_sol("gnuplot_script/sol_trace_" + file_name + ".gp");
  std::ofstream gp_file_res("gnuplot_script/res_trace_" + file_name + ".gp");

  if (gp_file_sol.is_open()) {

    gp_file_sol << "set terminal qt enhanced size 800,600\n";
    gp_file_sol << "set pm3d\n";
    gp_file_sol << "set autoscale x\n";
    gp_file_sol << "set autoscale y\n";
    gp_file_sol << "set autoscale z\n";
    gp_file_sol << "set xlabel \"x\"\n";
    gp_file_sol << "set ylabel \"y\"\n";
    gp_file_sol << "set zlabel \"u(x,y)\"\n";
    gp_file_sol << "set grid\n";

    gp_file_sol << "splot \"" << data_filename << "\" using 1:2:3 with lines lw 1.5 title \"Solution approchée\"\n\n";
    if (params.sol_exacte_activated)
      {
        gp_file_sol << "replot \"" << data_filename << "\" using 1:2:4 with lines lw 1.5 title \"Solution exacte\"\n\n";
      }

    gp_file_sol << "pause -1";
    gp_file_sol.close();
        
    std::cout << "Script Gnuplot du tracé des solutions dans gnuplot_script/sol_trace_" << file_name << ".gp" << std::endl;
  }
  
  else {
    std::cerr << "Erreur lors de la création du script Gnuplot du tracé des solutions !" << std::endl;
  }


  
  if (gp_file_res.is_open()) {
    gp_file_res << "set terminal qt enhanced size 800,600\n";
    gp_file_res << "set autoscale x\n";
    gp_file_res << "set autoscale y\n";
    gp_file_res << "set xlabel \"x\"\n";
    gp_file_res << "set ylabel \"Résidu\"\n";
    gp_file_res << "set grid\n";
    gp_file_res << "set logscale xy\n";

    if (params.sol_exacte_activated)
      {
        gp_file_res << "plot \"" << data_filename << "\" using 6:5 with lines lw 1.5 title \"Résidu\"\n\n";
      }
    else
      {
        gp_file_res << "plot \"" << data_filename << "\" using 5:4 with lines lw 1.5 title \"Résidu\"\n\n";
      } 

    gp_file_res << "pause -1";
    gp_file_res.close();
        
    std::cout << "Script Gnuplot du tracé du résidu dans gnuplot_script/res_trace_" << file_name << ".gp" << std::endl;
  }
  
  else {
    std::cerr << "Erreur lors de la création du script Gnuplot du tracé du résidu !" << std::endl;
  }
  
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////



void gpcreate_perf(const Parameters & params){

  // Extraction du nom de base de l'output sans l'extension .dat
  std::string file_name = params.output;
  file_name.erase(file_name.size() - 4);


  // Le fichier de données des invariants : "results/HPI_" + params.output
  std::string data_filename = "results/perf_" + params.output;

  
  // Création du script Gnuplot
  std::ofstream gp_file_perf("gnuplot_script/perf_trace_" + file_name + ".gp"); 

  
  if (gp_file_perf.is_open()) {
    gp_file_perf << "set terminal qt enhanced size 800,600\n";
    gp_file_perf << "set autoscale x\n";
    gp_file_perf << "set autoscale y\n";
    gp_file_perf << "set xlabel \"n\"\n";
    gp_file_perf << "set ylabel \"Temps\"\n";
    gp_file_perf << "set grid\n";
    gp_file_perf << "set logscale xy\n";

    gp_file_perf << "plot \"" << data_filename << "\" using 1:2 with lines lw 1.5 title \"Temps écoulé\"\n\n";

    gp_file_perf << "pause -1";
    gp_file_perf.close();
        
    std::cout << "Script Gnuplot du tracé du temps écoulé dans gnuplot_script/perf_trace_" << file_name << ".gp" << std::endl;
  }
  
  else {
    std::cerr << "Erreur lors de la création du script Gnuplot du temps écoulé !" << std::endl;
  }
  
}

















  
