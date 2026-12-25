#include "exprtk.hpp"
#include "parameters.h"
#include <toml11/single_include/toml.hpp>
#include <iostream>
#include <cmath>
#include <string>
#include <functional>
#include <memory>


Eigen::VectorXi get_VectorXd_from_toml_int( const toml::value & tomlfile, const std::string & name )
{
    std::vector<int> vec = toml::find<std::vector<int>>(tomlfile, name);
    const Eigen::VectorXi result = Eigen::Map<Eigen::VectorXi>(vec.data(), vec.size());
    return result;
}


Eigen::VectorXd get_VectorXd_from_toml_double( const toml::value & tomlfile, const std::string & name )
{
    std::vector<double> vec = toml::find<std::vector<double>>(tomlfile, name);
    const Eigen::VectorXd result = Eigen::Map<Eigen::VectorXd>(vec.data(), vec.size());
    return result;
}


//********************************************************************************************************************************


using Func3D = std::function<double(double, double, double)>;

Func3D creer_fonction_exprtk(const std::string& formule) {
  struct ContexteExprTk {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    exprtk::symbol_table<double> symbol_table;
    exprtk::expression<double> expression;
  };

  auto ctx = std::make_shared<ContexteExprTk>();
  ctx->symbol_table.add_variable("x", ctx->x);
  ctx->symbol_table.add_variable("y", ctx->y);
  ctx->symbol_table.add_variable("z", ctx->z);
  ctx->symbol_table.add_constants();
  ctx->expression.register_symbol_table(ctx->symbol_table);

  exprtk::parser<double> parser;
  if (!parser.compile(formule, ctx->expression)) {
    return nullptr;
  }

  return [ctx](double vx, double vy, double vz) -> double {
    ctx->x = vx;
    ctx->y = vy;
    ctx->z = vz;
    return ctx->expression.value();
  };
}


//********************************************************************************************************************************


void Parameters::read_from_file( const std::string & filename )
{
    this->tomlfile = toml::parse(filename, toml::spec::v(1,1,0));
    
    // Récupère chaque paramètre
    this->output = toml::find<std::string>(this->tomlfile, "output");
    if (this->tomlfile.contains("debug")) {
      this->debug = toml::find<bool>(this->tomlfile, "debug");
    }
    
    this->dimension = toml::find<int>(this->tomlfile, "dimension");

    this->sol_exacte = toml::find<int>(this->tomlfile, "sol_exacte");
    this->k = toml::find<double>(this->tomlfile, "k");

    this->algo_type = toml::find<int>(this->tomlfile, "algo_type");
    this->precond_type = toml::find<int>(this->tomlfile, "precond_type");

    this->n_iter_max = toml::find<int>(this->tomlfile, "n_iter_max");
    this->tol = toml::find<double>(this->tomlfile, "tol");
     
    this->restart = toml::find<int>(this->tomlfile, "restart");
      
    
    //*************************************************************************

    
    this->a_x = toml::find<double>(this->tomlfile, "a_x");
    this->b_x = toml::find<double>(this->tomlfile, "b_x");
    this->n_x = toml::find<int>(this->tomlfile, "n_x");
    this->h_x = (this->b_x - this->a_x) / (this->n_x - 1);

    for (int i(0); i<=(this->n_x - 1); i++)
      {
        this->list_x.push_back(a_x + h_x*i); 
      }

    this->a_y = toml::find<double>(this->tomlfile, "a_y");
    this->b_y = toml::find<double>(this->tomlfile, "b_y");
    this->n_y = toml::find<int>(this->tomlfile, "n_y");
    this->h_y = (this->b_y - this->a_y) / (this->n_y - 1);

    for (int i(0); i<=(this->n_y - 1); i++)
      {
        this->list_y.push_back(a_y + h_y*i); 
      }

    this->a_z = toml::find<double>(this->tomlfile, "a_z");
    this->b_z = toml::find<double>(this->tomlfile, "b_z");
    this->n_z = toml::find<int>(this->tomlfile, "n_z");
    this->h_z = (this->b_z - this->a_z) / (this->n_z - 1);

    for (int i(0); i<=(this->n_z - 1); i++)
      {
        this->list_z.push_back(a_z + h_z*i); 
      }

    
    //*************************************************************************
    
    
    std::string function_toml;
    if (this->sol_exacte == 1 && this->dimension == 1)
    {
      sol_exacte_activated = true;
      
      this->m_sol = toml::find<double>(this->tomlfile, "1D", "sol_exacte1", "m");
      function_toml = "((" + std::to_string(this->m_sol) + "*pi)^2 - " + std::to_string(this->k) + "^2) * sin(" + std::to_string(this->m_sol) + "*pi*x)";
      this->function_source = creer_fonction_exprtk(function_toml);

      this->a_x = 0;
      this->b_x = 1;
      this->h_x = (this->b_x - this->a_x) / (this->n_x - 1);
      
      this->list_cond_1D << 0, 0;
      this->list_val_cond_1D << 0.0, 0.0;
    }

    else if (this->sol_exacte == 1 && this->dimension == 2)
      {
        sol_exacte_activated = true;

        this->m_sol = toml::find<double>(this->tomlfile, "2D", "sol_exacte1", "m");
        const std::string m_str = std::to_string(this->m_sol);
        const std::string k_str = std::to_string(this->k);

        function_toml = "(2.0 * (" + m_str + "*pi)^2 - " + k_str + "^2) * sin(" + m_str + "*pi*x) * cos(" + m_str + "*pi*y) - (" + k_str + "^2) * (2.0*x + 1.0)";
        this->function_source = creer_fonction_exprtk(function_toml);

        this->a_x = 0;
        this->b_x = 1;
        this->h_x = (this->b_x - this->a_x) / (this->n_x - 1);

        this->a_y = 0;
        this->b_y = 1;
        this->h_y = (this->b_y - this->a_y) / (this->n_y - 1);

        this->list_cond_2D << 0, 0, 1, 1;
        this->list_val_cond_2D << 1.0, 3.0, 0.0, 0.0;
      }

    else if (this->sol_exacte == 2 && this->dimension == 2)
      {
        sol_exacte_activated = true;

        this->m_sol = toml::find<double>(this->tomlfile, "2D", "sol_exacte2", "m");
        const std::string m_str = std::to_string(this->m_sol);
        const std::string k_str = std::to_string(this->k);

        function_toml = "(2.0 * (" + m_str + "*pi)^2 - " + k_str + "^2) * sin(" + m_str + "*pi*x) * sin(" + m_str + "*pi*y)";
        this->function_source = creer_fonction_exprtk(function_toml);

        this->a_x = 0;
        this->b_x = 1;
        this->h_x = (this->b_x - this->a_x) / (this->n_x - 1);

        this->a_y = 0;
        this->b_y = 1;
        this->h_y = (this->b_y - this->a_y) / (this->n_y - 1);

        this->list_cond_2D << 0, 0, 0, 0;
        this->list_val_cond_2D << 0.0, 0.0, 0.0, 0.0;
      }
    
    else
    {
      sol_exacte_activated = false;
      
      function_toml = toml::find<std::string>(this->tomlfile, "function_source");
      this->function_source = creer_fonction_exprtk(function_toml);

      this->list_cond_1D = get_VectorXd_from_toml_int( this->tomlfile, "list_cond_1D" );
      this->list_val_cond_1D = get_VectorXd_from_toml_double( this->tomlfile, "list_val_cond_1D" );

      this->list_cond_2D = get_VectorXd_from_toml_int( this->tomlfile, "list_cond_2D" );
      this->list_val_cond_2D = get_VectorXd_from_toml_double( this->tomlfile, "list_val_cond_2D" );

      this->list_cond_3D = get_VectorXd_from_toml_int( this->tomlfile, "list_cond_3D" );
      this->list_val_cond_3D = get_VectorXd_from_toml_double( this->tomlfile, "list_val_cond_3D" );
    }

    
    //*************************************************************************


    if (this->sol_exacte_activated == true){ this->mode_perf = toml::find<bool>(this->tomlfile, "mode_perf"); }
    this->list_n_perf = get_VectorXd_from_toml_int( this->tomlfile, "list_n_perf");
    this->list_fix = get_VectorXd_from_toml_int( this->tomlfile, "list_fix");

    if (this->mode_perf == true){this->debug = false;}
    if (this->output != "") { this->save_output = true; }
}


void Parameters::print( std::ostream & output ) const
{
    output << "# ------------------------" << std::endl;

    output << "# Dimension : " << this->dimension << std::endl;
    output << "# Nombre max d'itérations : " << this->n_iter_max << std::endl;
    output << "# Tolérance des méthodes itératives : " << this->tol << std::endl;
    output << "# Nombre d'onde k : " << this->k << std::endl;
    output << "# Type d'algo : " << this->algo_type << std::endl;
    output << "# Type de préconditionneur : " << this->precond_type << std::endl;
    output << "# Solution exacte utilisée : " << this->sol_exacte_activated << std::endl;
    
    if (this->save_output) {
        output << "# Fichier de sortie : " << this->output << std::endl;
    }
    else {
        output << "# Pas de fichier de sortie." << std::endl;
    }
    
    output << "# Debug : " << this->debug << std::endl;
    output << "# ------------------------" << std::endl;
}
