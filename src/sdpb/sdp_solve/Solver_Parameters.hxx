#pragma once
// Parameters to control the behavior of an SDPSolver. See the manual
// for a detailed description of each.
//

#include "Search_Direction_Precision.hxx"
#include "Solver_Parameters/Memory_Limit.hxx"
#include "sdpb/sdpb_util/BigFloat.hxx"
#include "sdpb/sdpb_util/Environment.hxx"

#include <filesystem>
#include <boost/property_tree/ptree.hpp>
#include <boost/program_options.hpp>

#include <iostream>
#include <limits>

namespace Sdpb
{
// The constructor sets the defaults of the command-line options.
// 1e-30, 0.9 etc. are rounded to the precision at that moment: programs that
// make the parameters before and after Environment::set_precision() get
// slightly different iterations. sdpb makes them before.
struct Solver_Parameters
{
  int64_t max_iterations = 500;
  // In seconds
  int64_t max_runtime = std::numeric_limits<int64_t>::max();
  int64_t checkpoint_interval = 3600;
  Memory_Limit max_memory;
  bool find_primal_feasible = false, find_dual_feasible = false,
       detect_primal_feasible_jump = false, detect_dual_feasible_jump = false;
  Search_Direction_Precision search_direction_precision
    = Search_Direction_Precision::reduced;
  // In bits. It must be the argument of Environment::set_precision().
  size_t precision = 400;

  // Initialized from Environment - MemAvailable
  String_To_Memory_Limit_Translator memory_limit_translator;

  BigFloat duality_gap_threshold, primal_error_threshold, dual_error_threshold,
    initial_matrix_scale_primal, initial_matrix_scale_dual,
    feasible_centering_parameter, infeasible_centering_parameter,
    step_length_reduction, max_complementarity, min_primal_step, min_dual_step;

  std::filesystem::path checkpoint_in, checkpoint_out;
  explicit Solver_Parameters(const Environment &env);
  explicit Solver_Parameters(const String_To_Memory_Limit_Translator &memory);
  // Command-line options that set these parameters. Their defaults are the
  // current values; for the memory limit, its string: set it with
  // memory_limit_translator.from_string("3G").
  boost::program_options::options_description options();
};

std::ostream &operator<<(std::ostream &os, const Solver_Parameters &p);

boost::property_tree::ptree to_property_tree(const Solver_Parameters &p);
}
