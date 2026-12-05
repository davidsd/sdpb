#include "../Solver_Parameters.hxx"

#include "Memory_Limit.hxx"
#include "sdp_solve/SDP_Solver/run/multimodular/multimodular_blas.hxx"
#include "sdpb_util/assert.hxx"
#include "sdpb_util/ostream/pretty_print_bytes.hxx"
#include "sdpb_util/test_hooks.hxx"

#include <boost/program_options.hpp>

#include <cmath>
#include <limits>

namespace fs = std::filesystem;

Solver_Parameters::Solver_Parameters(const Environment &env)
    : memory_limit_translator(env.initial_node_mem_available())
{}

namespace
{
  // An option that is now the behaviour. value == nullptr: a switch; else
  // the one value accepted (compared as a number).
  struct Retired_Option
  {
    const char *name;
    const char *value;
    const char *instead;
  };
  const std::vector<Retired_Option> &retired()
  {
    static const std::vector<Retired_Option> r{
      {"multimodularTrsm", nullptr,
       "the behaviour (reference: SDPB_TEST_HOOKS=el_trsm)"},
      {"multimodularCholeskyQ", "64",
       "the behaviour, panel 64 (SDPB_TEST_HOOKS=q_cholesky_panel=N, "
       "el_cholesky_Q)"},
      {"qSolveRanks", "32",
       "the behaviour, 32 ranks (SDPB_TEST_HOOKS=q_solve_ranks=N)"},
      {"qCholeskyNodeDiag", nullptr,
       "the behaviour (SDPB_TEST_HOOKS=q_node_paths_off)"},
      {"qCholeskyNodeFactor", nullptr,
       "the behaviour (SDPB_TEST_HOOKS=q_node_paths_off)"},
      {"qSolveCache", nullptr,
       "the behaviour (SDPB_TEST_HOOKS=q_node_paths_off)"},
      {"batchCrt", nullptr,
       "the behaviour (SDPB_TEST_HOOKS=q_residues_reference)"},
      {"batchResidues", nullptr,
       "the behaviour (SDPB_TEST_HOOKS=q_residues_reference)"},
      {"residuesNoClear", nullptr,
       "the behaviour (SDPB_TEST_HOOKS=q_residues_reference)"},
      {"residuesStarVR", nullptr,
       "the behaviour (SDPB_TEST_HOOKS=q_residues_reference)"},
      {"groupedSyrk", nullptr,
       "the behaviour (SDPB_TEST_HOOKS=dense_syrk)"},
      {"sparseB", nullptr,
       "the behaviour: sdpb stores B by its nonzeros (dense B removed)"},
      {"stepLengthDouble", nullptr,
       "the behaviour (SDPB_TEST_HOOKS=hermitian_eig_step_length)"},
      {"stepLengthDoubleTol", "1e-10", "fixed at 1e-10"},
    };
    return r;
  }
}

boost::program_options::options_description
Solver_Parameters::retired_options()
{
  boost::program_options::options_description result("Retired options");
  for(const auto &o : retired())
    {
      if(o.value == nullptr)
        result.add_options()(
          o.name, boost::program_options::value<std::string>()
                    ->zero_tokens()
                    ->implicit_value(""),
          "");
      else
        result.add_options()(o.name,
                             boost::program_options::value<std::string>(), "");
    }
  return result;
}

void Solver_Parameters::check_retired_options(
  const boost::program_options::variables_map &vm)
{
  for(const auto &o : retired())
    {
      if(vm.count(o.name) == 0)
        continue;
      if(o.value == nullptr)
        continue;
      const std::string given = vm[o.name].as<std::string>();
      double g = 0;
      try
        {
          size_t used = 0;
          g = std::stod(given, &used);
          if(used != given.size())
            g = std::nan("");
        }
      catch(...)
        {
          g = std::nan("");
        }
      if(!(g == std::stod(o.value)))
        RUNTIME_ERROR("--", o.name, "=", given,
                      " is no longer an option. It is ", o.instead, ".");
    }
}

boost::program_options::options_description Solver_Parameters::options()
{
  boost::program_options::options_description result("Solver parameters");
  // We set default parameters using El::BigFloat("1e-10",10)
  // rather than a straight double precision 1e-10 so that results
  // are more reproducible at high precision.  Using double
  // precision defaults results in differences of about 1e-15 in
  // primalObjective after one step.

  result.add_options()(
    "precision",
    boost::program_options::value<size_t>(&precision)->default_value(400),
    "The precision, in the number of bits, for numbers in the "
    "computation. "
    " This should be less than or equal to the precision used when "
    "preprocessing the input PMP files with 'pmp2sdp'.  GMP will round "
    "this up to a multiple of 32 or 64, depending on the system.");
  result.add_options()(
    "stepLengthCheck",
    boost::program_options::bool_switch(&step_length_check)
      ->default_value(false),
    "Compute each block's step length both in double and by "
    "El::HermitianEig, use El::HermitianEig's, and print how they agree.");
  result.add_options()(
    "findPrimalFeasible",
    boost::program_options::bool_switch(&find_primal_feasible)
      ->default_value(false),
    "Terminate once a primal feasible solution is found.");
  result.add_options()("findDualFeasible",
                       boost::program_options::bool_switch(&find_dual_feasible)
                         ->default_value(false),
                       "Terminate once a dual feasible solution is found.");
  result.add_options()(
    "detectPrimalFeasibleJump",
    boost::program_options::bool_switch(&detect_primal_feasible_jump)
      ->default_value(false),
    "Terminate if a primal-step of 1 is taken. This often indicates that "
    "a "
    "primal feasible solution would be found if the precision were high "
    "enough. Try increasing either primalErrorThreshold or precision "
    "and run from the latest checkpoint.");
  result.add_options()(
    "detectDualFeasibleJump",
    boost::program_options::bool_switch(&detect_dual_feasible_jump)
      ->default_value(false),
    "Terminate if a dual-step of 1 is taken. This often indicates that a "
    "dual feasible solution would be found if the precision were high "
    "enough. Try increasing either dualErrorThreshold or precision "
    "and run from the latest checkpoint.");
  result.add_options()(
    "dualObjectiveStop",
    boost::program_options::value<std::string>()->notifier(
      [this](const std::string &s) {
        this->dual_objective_stop = El::BigFloat(s, 10);
      }),
    "Terminate once the dual is feasible (dualError < dualErrorThreshold) "
    "and dualObjective > this value. By weak duality the optimum is then "
    "above this value, e.g. a point is excluded when a positive optimum "
    "means that no allowed OPE coefficient exists. Off by default.");
  result.add_options()(
    "primalObjectiveStop",
    boost::program_options::value<std::string>()->notifier(
      [this](const std::string &s) {
        this->primal_objective_stop = El::BigFloat(s, 10);
      }),
    "Terminate once the primal is feasible (primalError < "
    "primalErrorThreshold) and primalObjective < this value. By weak "
    "duality the optimum is then below this value. Off by default.");
  result.add_options()(
    "maxIterations",
    boost::program_options::value<int64_t>(&max_iterations)->default_value(500),
    "Maximum number of iterations to run the solver.");
  result.add_options()("maxRuntime",
                       boost::program_options::value<int64_t>(&max_runtime)
                         ->default_value(std::numeric_limits<int64_t>::max()),
                       "Maximum amount of time to run the solver in seconds.");
  result.add_options()(
    "maxMemory",
    boost::program_options::value<std::string>()
      ->notifier([this](const std::string &s) {
        this->max_memory = memory_limit_translator.from_string(s);
      })
      ->default_value("80%"),
    "Maximum amount of memory that can be used for SDPB allocations "
    "on each node, in bytes."
    " Optional suffixes: B (bytes), K/KB/KiB (kilobytes), M/MB/MiB "
    "(megabytes), "
    "G/GB/GiB (gigabytes), % (percents of MemAvailable at program start)");
  result.add_options()(
    "maxSharedMemory",
    boost::program_options::value<std::string>()
      ->notifier([this](const std::string &s) {
        this->max_shared_memory = memory_limit_translator.from_string(s);
      })
      ->default_value("0"),
    "Maximum amount of memory that can be used for MPI shared windows "
    "on each node, in bytes. 0 means no separate limit."
    " Optional suffixes: B (bytes), K/KB/KiB (kilobytes), M/MB/MiB "
    "(megabytes), "
    "G/GB/GiB (gigabytes), % (percents of MemAvailable at program start)");
  result.add_options()(
    "dualityGapThreshold",
    boost::program_options::value<El::BigFloat>(&duality_gap_threshold)
      ->default_value(El::BigFloat("1e-30", 10)),
    "Threshold for duality gap (roughly the difference in primal and dual "
    "objective) at which the solution is considered "
    "optimal. Corresponds to SDPA's epsilonStar.");
  result.add_options()(
    "primalErrorThreshold",
    boost::program_options::value<El::BigFloat>(&primal_error_threshold)
      ->default_value(El::BigFloat("1e-30", 10)),
    "Threshold for feasibility of the primal problem. Corresponds to "
    "SDPA's epsilonBar.");
  result.add_options()(
    "dualErrorThreshold",
    boost::program_options::value<El::BigFloat>(&dual_error_threshold)
      ->default_value(El::BigFloat("1e-30", 10)),
    "Threshold for feasibility of the dual problem. Corresponds to SDPA's "
    "epsilonBar.");
  result.add_options()(
    "errorFloorFactor",
    boost::program_options::value<El::BigFloat>(&error_floor_factor)
      ->default_value(El::BigFloat(0)),
    "Precision-aware feasibility. With K > 0, the primal residue "
    "P = sum_p A_p x_p - X, the residue p = b - B^T x and the dual residue "
    "d = c - Tr(A Y) - B y each count as feasible below max(threshold, "
    "K * 2^-precision * S), where S is the size of the terms that cancel in "
    "it: max(|X| + sum |x_p| |A_p|) for P, max(|b| + |B^T| |x|) for p, "
    "max(|c| + |Tr(A Y)| + "
    "|B| |y|) for d. A fixed threshold below that arithmetic floor can never "
    "be met. A scale is computed only when K > 0 and its error is not "
    "already below the threshold, and is written to iterations.json "
    "(P-scale, p-scale, D-scale; 0 = not needed). 0: off, the thresholds "
    "are used as given (the default of outer_limits). sdpb's default: "
    "1e3 below 1024 bits of --precision on objective calls (b != "
    "0), 0 from 1024 bits on and on feasibility calls (b = 0); a value "
    "given here applies to every call.");
  result.add_options()(
    "initialMatrixScalePrimal",
    boost::program_options::value<El::BigFloat>(&initial_matrix_scale_primal)
      ->default_value(El::BigFloat("1e20", 10)),
    "The primal matrix X begins at initialMatrixScalePrimal times the "
    "identity matrix. Corresponds to SDPA's lambdaStar.");
  result.add_options()(
    "initialMatrixScaleDual",
    boost::program_options::value<El::BigFloat>(&initial_matrix_scale_dual)
      ->default_value(El::BigFloat("1e20", 10)),
    "The dual matrix Y begins at initialMatrixScaleDual times the "
    "identity matrix. Corresponds to SDPA's lambdaStar.");
  result.add_options()(
    "feasibleCenteringParameter",
    boost::program_options::value<El::BigFloat>(&feasible_centering_parameter)
      ->default_value(El::BigFloat("0.1", 10)),
    "Shrink the complementarity X Y by this factor when the primal and "
    "dual "
    "problems are feasible. Corresponds to SDPA's betaStar.");
  result.add_options()(
    "infeasibleCenteringParameter",
    boost::program_options::value<El::BigFloat>(
      &infeasible_centering_parameter)
      ->default_value(El::BigFloat("0.3", 10)),
    "Shrink the complementarity X Y by this factor when either the primal "
    "or dual problems are infeasible. Corresponds to SDPA's betaBar.");
  result.add_options()(
    "stepLengthReduction",
    boost::program_options::value<El::BigFloat>(&step_length_reduction)
      ->default_value(El::BigFloat("0.7", 10)),
    "Shrink each newton step by this factor (smaller means slower, more "
    "stable convergence). Corresponds to SDPA's gammaStar.");
  result.add_options()(
    "minPrimalStep",
    boost::program_options::value<El::BigFloat>(&min_primal_step)
      ->default_value(El::BigFloat(0)),
    "Terminate if the primal step size becomes smaller than this value.");
  result.add_options()(
    "minDualStep",
    boost::program_options::value<El::BigFloat>(&min_dual_step)
      ->default_value(El::BigFloat(0)),
    "Terminate if the dual step size becomes smaller than this value.");
  result.add_options()(
    "maxComplementarity",
    boost::program_options::value<El::BigFloat>(&max_complementarity)
      ->default_value(El::BigFloat("1e100", 10)),
    "Terminate if the complementarity mu = Tr(X Y)/dim(X) "
    "exceeds this value.");
  result.add_options()(
    "checkpointDir,c",
    boost::program_options::value<fs::path>(&checkpoint_out),
    "Checkpoints are saved to this directory every checkpointInterval.  Set "
    "to the empty string to inhibit checkpoints.  Defaults to sdpDir with "
    "'.ck' extension.");
  result.add_options()("initialCheckpointDir,i",
                       boost::program_options::value<fs::path>(&checkpoint_in),
                       "The initial checkpoint directory to load. Defaults to "
                       "checkpointDir.");
  result.add_options()(
    "checkpointInterval",
    boost::program_options::value<int64_t>(&checkpoint_interval)
      ->default_value(3600),
    "Save checkpoints to checkpointDir every checkpointInterval "
    "seconds.");

  return result;
}

void Solver_Parameters::apply_behaviour(const bool is_sdpa,
                                        const bool error_floor_factor_given)
{
  // the CPU methods: the Schur blocks' Cholesky and L^-1 B, and Q's
  // Cholesky (panel 64, fastest on 5-10 Expanse nodes; El's is 128), by
  // multimodular BLAS; the Q solves on 32 ranks; Q's diagonal blocks
  // gathered, factored and cached once per node; Q's residues and CRT by
  // BLAS, without clearing, from [STAR,VR] copies; Q's syrk by groups of
  // rows of P; the step length in double (B is always stored by its
  // nonzeros)
  multimodular_trsm = true;
  multimodular_cholesky_Q = 64;
  q_solve_ranks = 32;
  q_cholesky_node_diag = q_cholesky_node_factor = q_solve_cache = true;
  batch_crt = batch_residues = residues_no_clear = residues_star_vr = true;
  grouped_syrk = true;
  step_length_double = true;
  step_length_double_tol = 1e-10;
  // decimal inputs cut to the working precision + 20 guard digits (only
  // inputs written at a higher precision than the call's change)
  truncate_input_digits = true;
  // the block-local kernels on fixed-width floats with GMP's limb count of
  // the precision (El's above 960 bits, run.cxx)
  fixed_width_bilinear = fixed_width_search_direction
    = fixed_width_schur_complement = fixed_width_products
    = fixed_width_constraint_sums = fixed_width_cholesky = true;
  fixed_width_limbs = 0;
  // the L^-1 B solves of the blocks on grids of several ranks shared by all
  // ranks of the node (with the multimodular L^-1 B; the same values)
  shared_block_solve = true;

  // precision-aware feasibility below 1024 bits, on objective calls
  // (b != 0), unless given
  if(!error_floor_factor_given)
    {
      error_floor_factor
        = precision < 1024 ? El::BigFloat(1000) : El::BigFloat(0);
      error_floor_factor_objective_only = true;
    }
  if(test_hooks::on("el_trsm"))
    multimodular_trsm = false;
  if(test_hooks::on("el_cholesky_Q"))
    multimodular_cholesky_Q = 0;
  if(const auto v = test_hooks::get("q_cholesky_panel"))
    {
      multimodular_cholesky_Q = std::stoll(*v);
      ASSERT(multimodular_cholesky_Q > 0
               && multimodular_cholesky_Q <= std::numeric_limits<int>::max(),
             "SDPB_TEST_HOOKS=q_cholesky_panel=", *v,
             ": the panel width must be positive");
    }
  if(const auto v = test_hooks::get("q_solve_ranks"))
    {
      q_solve_ranks = std::stoll(*v);
      ASSERT(q_solve_ranks >= 0, "SDPB_TEST_HOOKS=q_solve_ranks=", *v);
    }
  if(test_hooks::on("q_node_paths_off"))
    q_cholesky_node_diag = q_cholesky_node_factor = q_solve_cache = false;
  if(test_hooks::on("q_residues_reference"))
    batch_crt = batch_residues = residues_no_clear = residues_star_vr
      = false;
  if(test_hooks::on("dense_syrk"))
    grouped_syrk = false;
  if(test_hooks::on("hermitian_eig_step_length"))
    step_length_double = false;
  if(test_hooks::on("full_input_digits"))
    truncate_input_digits = false;
  if(test_hooks::on("no_fixed_width"))
    fixed_width_bilinear = fixed_width_search_direction
      = fixed_width_schur_complement = fixed_width_products
      = fixed_width_constraint_sums = fixed_width_cholesky = false;
  if(test_hooks::on("no_shared_block_solve"))
    shared_block_solve = false;
  if(const auto v = test_hooks::get("fixed_width_limbs"))
    fixed_width_limbs = std::stoll(*v);

  if(is_sdpa)
    {
      // SDPA input runs El's kernels (its own solver and SDP, B dense)
      multimodular_trsm = false;
      multimodular_cholesky_Q = 0;
    }
  else if(multimodular_trsm || multimodular_cholesky_Q > 0)
    {
      // GMP's precision: --precision rounded up to whole limbs, as
      // Environment::set_precision() will set it (sdpb's main checks it again
      // with check_multimodular_precision)
      const long bits = long((precision + GMP_NUMB_BITS - 1) / GMP_NUMB_BITS)
                        * GMP_NUMB_BITS;
      if(!multimodular_precision_supported(Multimodular_Blas_Config(), bits))
        {
          if(El::mpi::Rank() == 0)
            PRINT_WARNING("--precision=", precision,
                          ": above the multimodular kernels' limit (3200 "
                          "bits); the Schur blocks and Q are factored by "
                          "El::Cholesky and El::Trsm.");
          multimodular_trsm = false;
          multimodular_cholesky_Q = 0;
        }
    }
}

boost::property_tree::ptree to_property_tree(const Solver_Parameters &p)
{
  boost::property_tree::ptree result;

  result.put("maxIterations", p.max_iterations);
  result.put("maxRuntime", p.max_runtime);
  result.put("maxMemory", p.max_memory, p.memory_limit_translator);
  result.put("maxSharedMemory", p.max_shared_memory,
             p.memory_limit_translator);
  result.put("checkpointInterval", p.checkpoint_interval);
  result.put("findPrimalFeasible", p.find_primal_feasible);
  result.put("multimodularTrsm", p.multimodular_trsm);
  result.put("multimodularCholeskyQ", p.multimodular_cholesky_Q);
  result.put("qSolveRanks", p.q_solve_ranks);
  result.put("qCholeskyNodeDiag", p.q_cholesky_node_diag);
  result.put("qCholeskyNodeFactor", p.q_cholesky_node_factor);
  result.put("qSolveCache", p.q_solve_cache);
  result.put("batchCrt", p.batch_crt);
  result.put("batchResidues", p.batch_residues);
  result.put("residuesNoClear", p.residues_no_clear);
  result.put("residuesStarVR", p.residues_star_vr);
  result.put("truncateInputDigits", p.truncate_input_digits);
  result.put("sharedBlockSolve", p.shared_block_solve);
  result.put("groupedSyrk", p.grouped_syrk);
  result.put("stepLengthDouble", p.step_length_double);
  result.put("stepLengthDoubleTol", p.step_length_double_tol);
  result.put("stepLengthCheck", p.step_length_check);
  result.put("fixedWidthBilinear", p.fixed_width_bilinear);
  result.put("fixedWidthSearchDirection", p.fixed_width_search_direction);
  result.put("fixedWidthSchurComplement", p.fixed_width_schur_complement);
  result.put("fixedWidthProducts", p.fixed_width_products);
  result.put("fixedWidthConstraintSums", p.fixed_width_constraint_sums);
  result.put("fixedWidthCholesky", p.fixed_width_cholesky);
  result.put("fixedWidthLimbs", p.fixed_width_limbs);
  result.put("findDualFeasible", p.find_dual_feasible);
  result.put("detectPrimalFeasibleJump", p.detect_primal_feasible_jump);
  result.put("detectDualFeasibleJump", p.detect_dual_feasible_jump);
  if(p.dual_objective_stop)
    result.put("dualObjectiveStop", *p.dual_objective_stop);
  if(p.primal_objective_stop)
    result.put("primalObjectiveStop", *p.primal_objective_stop);
  result.put("precision", p.precision);
  result.put("precision_actual", mpf_get_default_prec());
  result.put("dualityGapThreshold", p.duality_gap_threshold);
  result.put("primalErrorThreshold", p.primal_error_threshold);
  result.put("dualErrorThreshold", p.dual_error_threshold);
  result.put("errorFloorFactor", p.error_floor_factor);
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
     << "maxSharedMemory              = " << p.max_shared_memory << '\n'
     << "multimodularTrsm             = " << p.multimodular_trsm << '\n'
     << "multimodularCholeskyQ        = " << p.multimodular_cholesky_Q << '\n'
     << "qSolveRanks                  = " << p.q_solve_ranks << '\n'
     << "qCholeskyNodeDiag            = " << p.q_cholesky_node_diag << '\n'
     << "qCholeskyNodeFactor          = " << p.q_cholesky_node_factor
     << '\n'
     << "qSolveCache                  = " << p.q_solve_cache << '\n'
     << "batchCrt                     = " << p.batch_crt << '\n'
     << "batchResidues                = " << p.batch_residues << '\n'
     << "residuesNoClear              = " << p.residues_no_clear << '\n'
     << "residuesStarVR               = " << p.residues_star_vr << '\n'
     << "truncateInputDigits          = " << p.truncate_input_digits << '\n'
     << "sharedBlockSolve             = " << p.shared_block_solve << '\n'
     << "groupedSyrk                  = " << p.grouped_syrk << '\n'
     << "stepLengthDouble             = " << p.step_length_double << '\n'
     << "stepLengthDoubleTol          = " << p.step_length_double_tol << '\n'
     << "stepLengthCheck              = " << p.step_length_check << '\n'
     << "fixedWidthBilinear           = " << p.fixed_width_bilinear << '\n'
     << "fixedWidthSearchDirection    = " << p.fixed_width_search_direction
     << '\n'
     << "fixedWidthSchurComplement    = " << p.fixed_width_schur_complement
     << '\n'
     << "fixedWidthProducts           = " << p.fixed_width_products << '\n'
     << "fixedWidthConstraintSums     = " << p.fixed_width_constraint_sums
     << '\n'
     << "fixedWidthCholesky           = " << p.fixed_width_cholesky << '\n'
     << "fixedWidthLimbs              = " << p.fixed_width_limbs << '\n'
     << "findPrimalFeasible           = " << p.find_primal_feasible << '\n'
     << "findDualFeasible             = " << p.find_dual_feasible << '\n'
     << "detectPrimalFeasibleJump     = " << p.detect_primal_feasible_jump
     << '\n'
     << "detectDualFeasibleJump       = " << p.detect_dual_feasible_jump
     << '\n'
     << "dualObjectiveStop            = "
     << (p.dual_objective_stop ? El::BuildString(*p.dual_objective_stop)
                               : std::string("off"))
     << '\n'
     << "primalObjectiveStop          = "
     << (p.primal_objective_stop ? El::BuildString(*p.primal_objective_stop)
                                 : std::string("off"))
     << '\n'
     << "precision(actual)            = " << p.precision << "("
     << mpf_get_default_prec() << ")" << '\n'

     << "dualityGapThreshold          = " << p.duality_gap_threshold << '\n'
     << "primalErrorThreshold         = " << p.primal_error_threshold << '\n'
     << "dualErrorThreshold           = " << p.dual_error_threshold << '\n'
     << "errorFloorFactor             = " << p.error_floor_factor << '\n'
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
