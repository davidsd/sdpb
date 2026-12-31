#include "../Solver_Parameters.hxx"

#include "Memory_Limit.hxx"
#include "sdpb/sdpb_util/ostream/pretty_print_bytes.hxx"

#include <boost/program_options.hpp>

namespace Sdpb
{
namespace fs = std::filesystem;

Solver_Parameters::Solver_Parameters(const Environment &env)
    : Solver_Parameters(
        String_To_Memory_Limit_Translator(env.initial_node_mem_available()))
{}

Solver_Parameters::Solver_Parameters(
  const String_To_Memory_Limit_Translator &memory)
    : memory_limit_translator(memory),
      duality_gap_threshold("1e-30", 10),
      primal_error_threshold("1e-30", 10),
      dual_error_threshold("1e-30", 10),
      initial_matrix_scale_primal("1e20", 10),
      initial_matrix_scale_dual("1e20", 10),
      feasible_centering_parameter("0.1", 10),
      infeasible_centering_parameter("0.3", 10),
      step_length_reduction("0.9", 10),
      max_complementarity("1e100", 10),
      min_primal_step(0),
      min_dual_step(0)
{
  // We set default parameters using BigFloat("1e-10",10)
  // rather than a straight double precision 1e-10 so that results
  // are more reproducible at high precision.  Using double
  // precision defaults results in differences of about 1e-15 in
  // primalObjective after one step.

  // When availability is zero or unknown, defer the percentage. options() still
  // asks for a limit there: its notifier fails for the default.
  const std::string default_max_memory = "70%";
  max_memory = memory.mem_available_bytes == 0
                 ? Memory_Limit{default_max_memory, Memory_Limit::unresolved}
                 : memory_limit_translator.from_string(default_max_memory);
}

boost::program_options::options_description Solver_Parameters::options()
{
  boost::program_options::options_description result("Solver parameters");
  result.add_options()(
    "precision",
    boost::program_options::value<size_t>(&precision)->default_value(precision),
    "The precision, in the number of bits, for numbers in the "
    "computation, at most 1728. "
    "This should be less than or equal to the precision used when "
    "preprocessing the input PMP files with 'pmp2sdp'. SDPB rounds this up "
    "to a multiple of 64. Its matrices have at least 192 bits, and above 1024 "
    "they have 1216, 1472 or 1728. (Another build can have others.)");
  result.add_options()(
    "findPrimalFeasible",
    boost::program_options::bool_switch(&find_primal_feasible)
      ->default_value(find_primal_feasible),
    "Terminate once a primal feasible solution is found.");
  result.add_options()("findDualFeasible",
                       boost::program_options::bool_switch(&find_dual_feasible)
                         ->default_value(find_dual_feasible),
                       "Terminate once a dual feasible solution is found.");
  result.add_options()(
    "detectPrimalFeasibleJump",
    boost::program_options::bool_switch(&detect_primal_feasible_jump)
      ->default_value(detect_primal_feasible_jump),
    "Terminate if a primal-step of 1 is taken. SDPB checks first that this "
    "step leads to a primal feasible solution. If the precision is too low "
    "for that, it asks for a higher precision instead. If the problem has no "
    "dual objective, SDPB terminates only once the primal objective is "
    "below the objective constant. This rules out a dual feasible solution.");
  result.add_options()(
    "detectDualFeasibleJump",
    boost::program_options::bool_switch(&detect_dual_feasible_jump)
      ->default_value(detect_dual_feasible_jump),
    "Terminate if a dual-step of 1 is taken. SDPB checks first that this "
    "step leads to a dual feasible solution. If the precision is too low "
    "for that, it asks for a higher precision instead. If the primal "
    "objective vector vanishes, the dual objective must exceed the "
    "objective constant.");
  result.add_options()(
    "searchDirectionPrecision",
    boost::program_options::value<std::string>()
      ->notifier([this](const std::string &name) {
        search_direction_precision = to_search_direction_precision(name);
      })
      ->default_value(to_string(search_direction_precision)),
    "'reduced' or 'full'. With 'reduced', the matrices that serve only to "
    "find the direction of a step have only as many bits as it needs, which "
    "is up to twice as fast. With 'full', they have all bits of --precision, "
    "as in SDPB 3.1.0. See docs/Usage.md, "
    "'Precision of the search direction'.");
  result.add_options()("maxIterations",
                       boost::program_options::value<int64_t>(&max_iterations)
                         ->default_value(max_iterations),
                       "Maximum number of iterations to run the solver.");
  result.add_options()("maxRuntime",
                       boost::program_options::value<int64_t>(&max_runtime)
                         ->default_value(max_runtime),
                       "Maximum amount of time to run the solver in seconds. "
                       "SDPB stops earlier if another iteration and the last "
                       "checkpoint would not fit.");
  result.add_options()(
    "maxMemory",
    boost::program_options::value<std::string>()
      ->notifier([this](const std::string &s) {
        this->max_memory = memory_limit_translator.from_string(s);
      })
      ->default_value(max_memory.str),
    "Memory that SDPB may keep on each node, in bytes. SDPB keeps the memory "
    "of its matrices for reuse. Above this limit it returns unused memory to "
    "the system, which makes it slower. Memory in use can exceed the limit."
    " Optional suffixes: B (bytes), K/KB/KiB (kibibytes), M/MB/MiB "
    "(mebibytes), "
    "G/GB/GiB (gibibytes), % (percents of the memory available at program "
    "start: MemAvailable, or what the job's memory limit leaves if that is "
    "less)");
  result.add_options()(
    "dualityGapThreshold",
    boost::program_options::value<BigFloat>(&duality_gap_threshold)
      ->default_value(duality_gap_threshold),
    "Threshold for duality gap (roughly the difference in primal and dual "
    "objective) at which the solution is considered "
    "optimal. Corresponds to SDPA's epsilonStar.");
  result.add_options()(
    "primalErrorThreshold",
    boost::program_options::value<BigFloat>(&primal_error_threshold)
      ->default_value(primal_error_threshold),
    "Threshold for feasibility of the primal problem. Corresponds to "
    "SDPA's epsilonBar.");
  result.add_options()(
    "dualErrorThreshold",
    boost::program_options::value<BigFloat>(&dual_error_threshold)
      ->default_value(dual_error_threshold),
    "Threshold for feasibility of the dual problem. Corresponds to SDPA's "
    "epsilonBar.");
  result.add_options()(
    "initialMatrixScalePrimal",
    boost::program_options::value<BigFloat>(&initial_matrix_scale_primal)
      ->default_value(initial_matrix_scale_primal),
    "The primal matrix X begins at initialMatrixScalePrimal times the "
    "identity matrix. Corresponds to SDPA's lambdaStar.");
  result.add_options()(
    "initialMatrixScaleDual",
    boost::program_options::value<BigFloat>(&initial_matrix_scale_dual)
      ->default_value(initial_matrix_scale_dual),
    "The dual matrix Y begins at initialMatrixScaleDual times the "
    "identity matrix. Corresponds to SDPA's lambdaStar.");
  result.add_options()(
    "feasibleCenteringParameter",
    boost::program_options::value<BigFloat>(&feasible_centering_parameter)
      ->default_value(feasible_centering_parameter),
    "Shrink the complementarity X Y by this factor when the primal and "
    "dual "
    "problems are feasible. Corresponds to SDPA's betaStar.");
  result.add_options()(
    "infeasibleCenteringParameter",
    boost::program_options::value<BigFloat>(&infeasible_centering_parameter)
      ->default_value(infeasible_centering_parameter),
    "Shrink the complementarity X Y by this factor when either the primal "
    "or dual problems are infeasible. Corresponds to SDPA's betaBar.");
  result.add_options()(
    "stepLengthReduction",
    boost::program_options::value<BigFloat>(&step_length_reduction)
      ->default_value(step_length_reduction),
    "Shrink each newton step by this factor (smaller means slower, more "
    "stable convergence). Corresponds to SDPA's gammaStar.");
  result.add_options()(
    "minPrimalStep",
    boost::program_options::value<BigFloat>(&min_primal_step)
      ->default_value(min_primal_step),
    "Terminate if the primal step size becomes smaller than this value.");
  result.add_options()(
    "minDualStep",
    boost::program_options::value<BigFloat>(&min_dual_step)
      ->default_value(min_dual_step),
    "Terminate if the dual step size becomes smaller than this value.");
  result.add_options()(
    "maxComplementarity",
    boost::program_options::value<BigFloat>(&max_complementarity)
      ->default_value(max_complementarity),
    "Terminate if the complementarity mu = Tr(X Y)/dim(X) "
    "exceeds this value.");
  // Stream extraction into a path rejects an empty argument. So these two are
  // read as strings.
  result.add_options()(
    "checkpointDir,c",
    boost::program_options::value<std::string>()->notifier(
      [this](const std::string &path) { checkpoint_out = path; }),
    "Checkpoints are saved to this directory every checkpointInterval.  Set "
    "to the empty string to inhibit checkpoints.  Defaults to sdpDir with "
    "'.ck' extension.");
  result.add_options()(
    "initialCheckpointDir,i",
    boost::program_options::value<std::string>()->notifier(
      [this](const std::string &path) { checkpoint_in = path; }),
    "The initial checkpoint directory to load. Defaults to checkpointDir. "
    "Pass an empty string to start cold.");
  result.add_options()(
    "checkpointInterval",
    boost::program_options::value<int64_t>(&checkpoint_interval)
      ->default_value(checkpoint_interval),
    "Save checkpoints to checkpointDir every checkpointInterval "
    "seconds.");

  return result;
}

boost::property_tree::ptree to_property_tree(const Solver_Parameters &p)
{
  boost::property_tree::ptree result;

  result.put("maxIterations", p.max_iterations);
  result.put("maxRuntime", p.max_runtime);
  result.put("maxMemory", p.max_memory, p.memory_limit_translator);
  result.put("checkpointInterval", p.checkpoint_interval);
  result.put("findPrimalFeasible", p.find_primal_feasible);
  result.put("findDualFeasible", p.find_dual_feasible);
  result.put("detectPrimalFeasibleJump", p.detect_primal_feasible_jump);
  result.put("detectDualFeasibleJump", p.detect_dual_feasible_jump);
  result.put("searchDirectionPrecision",
             to_string(p.search_direction_precision));
  result.put("precision", p.precision);
  result.put("precision_actual", mpf_get_default_prec());
  result.put("dualityGapThreshold", p.duality_gap_threshold);
  result.put("primalErrorThreshold", p.primal_error_threshold);
  result.put("dualErrorThreshold", p.dual_error_threshold);
  result.put("initialMatrixScalePrimal", p.initial_matrix_scale_primal);
  result.put("initialMatrixScaleDual", p.initial_matrix_scale_dual);
  result.put("feasibleCenteringParameter", p.feasible_centering_parameter);
  result.put("infeasibleCenteringParameter", p.infeasible_centering_parameter);
  result.put("stepLengthReduction", p.step_length_reduction);
  result.put("maxComplementarity", p.max_complementarity);
  result.put("initialCheckpointDir", p.checkpoint_in.string());
  result.put("checkpointDir", p.checkpoint_out.string());

  return result;
}

std::ostream &operator<<(std::ostream &os, const Solver_Parameters &p)
{
  os << std::boolalpha << "maxIterations                = " << p.max_iterations
     << '\n'
     << "maxRuntime                   = " << p.max_runtime << '\n'
     << "checkpointInterval           = " << p.checkpoint_interval << '\n'
     << "maxMemory                    = " << p.max_memory << '\n'
     << "findPrimalFeasible           = " << p.find_primal_feasible << '\n'
     << "findDualFeasible             = " << p.find_dual_feasible << '\n'
     << "detectPrimalFeasibleJump     = " << p.detect_primal_feasible_jump
     << '\n'
     << "detectDualFeasibleJump       = " << p.detect_dual_feasible_jump
     << '\n'
     << "searchDirectionPrecision     = " << p.search_direction_precision
     << '\n'
     << "precision(actual)            = " << p.precision << "("
     << mpf_get_default_prec() << ")" << '\n'

     << "dualityGapThreshold          = " << p.duality_gap_threshold << '\n'
     << "primalErrorThreshold         = " << p.primal_error_threshold << '\n'
     << "dualErrorThreshold           = " << p.dual_error_threshold << '\n'
     << "initialMatrixScalePrimal     = " << p.initial_matrix_scale_primal
     << '\n'
     << "initialMatrixScaleDual       = " << p.initial_matrix_scale_dual
     << '\n'
     << "feasibleCenteringParameter   = " << p.feasible_centering_parameter
     << '\n'
     << "infeasibleCenteringParameter = " << p.infeasible_centering_parameter
     << '\n'
     << "stepLengthReduction          = " << p.step_length_reduction << '\n'
     << "maxComplementarity           = " << p.max_complementarity << '\n'
     << "initialCheckpointDir         = " << p.checkpoint_in << '\n'
     << "checkpointDir                = " << p.checkpoint_out << '\n';
  return os;
}
}
