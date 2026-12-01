#include "../Solver_Parameters.hxx"

#include "Memory_Limit.hxx"
#include "sdpb_util/assert.hxx"
#include "sdpb_util/ostream/pretty_print_bytes.hxx"
#include "sdpb_util/test_hooks.hxx"

#include <boost/program_options.hpp>

#include <limits>

namespace fs = std::filesystem;

Solver_Parameters::Solver_Parameters(const Environment &env)
    : memory_limit_translator(env.initial_node_mem_available())
{}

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
    "multimodularTrsm",
    boost::program_options::bool_switch(&multimodular_trsm)
      ->default_value(false),
    "Compute the Cholesky decompositions of the Schur complement blocks "
    "and L^{-1} B with multimodular BLAS (fixed-point integers, residues "
    "modulo primes, dgemm, CRT) instead of BigFloat El::Cholesky and "
    "El::Trsm. Backward errors are at the level of El's. Supports "
    "--precision up to 3200 bits; SDPB input only.");
  result.add_options()(
    "multimodularCholeskyQ",
    boost::program_options::value<int64_t>(&multimodular_cholesky_Q)
      ->default_value(0)
      ->notifier([](const int64_t value) {
        if(value < 0 || value > std::numeric_limits<int>::max())
          RUNTIME_ERROR("--multimodularCholeskyQ=", value,
                        ": the panel width must be 0 (off) or positive.");
      }),
    "Experimental: compute the Cholesky decomposition of Q as El does "
    "(same panels and redistributions), but with the diagonal blocks and "
    "the trailing updates by multimodular BLAS. The value is the panel "
    "width (64 was fastest on 5-10 Expanse nodes; El's default is 128); "
    "0 (default) uses El::Cholesky. Supports --precision up to 3200 bits; "
    "SDPB input only.");
  result.add_options()(
    "qSolveRanks",
    boost::program_options::value<int64_t>(&q_solve_ranks)
      ->default_value(0),
    "Experimental: solve with the Cholesky factor of Q on the first N ranks "
    "only (in node order); the factor is copied there, and dy is summed "
    "over all ranks and broadcast back. On many nodes the solves are much "
    "faster on one node's ranks (e.g. 32 or 64). Changes the iterates at "
    "working precision. 0 (default): all ranks.");
  result.add_options()(
    "qCholeskyNodeDiag",
    boost::program_options::bool_switch(&q_cholesky_node_diag)
      ->default_value(false),
    "Experimental, with --multimodularCholeskyQ: gather each diagonal block "
    "of Q's Cholesky decomposition once per node into shared memory, "
    "instead of once per rank. Same results bit for bit; faster on many "
    "nodes (~1 s/iteration at 10-16 nodes), not on one.");
  result.add_options()(
    "qCholeskyNodeFactor",
    boost::program_options::bool_switch(&q_cholesky_node_factor)
      ->default_value(false),
    "Experimental, with --multimodularCholeskyQ: share the factorization of "
    "each diagonal block of Q among the ranks of a node, instead of "
    "repeating it on every rank. Same results bit for bit.");
  result.add_options()(
    "qSolveCache",
    boost::program_options::bool_switch(&q_solve_cache)->default_value(false),
    "Experimental: in the solves with Q's Cholesky factor (four per "
    "iteration), copy each diagonal block of the factor to every rank once "
    "per iteration (once per node), instead of once per solve. Same results "
    "bit for bit. Best with --qSolveRanks.");
  result.add_options()(
    "batchCrt",
    boost::program_options::bool_switch(&batch_crt)->default_value(false),
    "Experimental: in the computation of Q, restore each node's part of Q "
    "from its residues column by column with an exact BLAS CRT, instead of "
    "one FLINT CRT per entry. Same Q bit for bit; costs one more shared "
    "window per node, of the output window's size in serialized BigFloats, "
    "counted in --maxSharedMemory and --maxMemory.");
  result.add_options()(
    "batchResidues",
    boost::program_options::bool_switch(&batch_residues)
      ->default_value(false),
    "Experimental: in the computation of Q, compute the residues of P "
    "modulo the primes by BLAS instead of one FLINT multi-mod per entry. "
    "Same residues, so the same Q bit for bit.");
  result.add_options()(
    "residuesNoClear",
    boost::program_options::bool_switch(&residues_no_clear)
      ->default_value(false),
    "Experimental: in the computation of Q, zero the residue windows only "
    "the first time each job schedule is used (their first touch); later "
    "the first BLAS pass overwrites Q's residues instead of adding to "
    "zeros. Same Q bit for bit.");
  result.add_options()(
    "residuesStarVR",
    boost::program_options::bool_switch(&residues_star_vr)
      ->default_value(false),
    "Experimental: in the computation of Q, copy blocks of P that are "
    "distributed over several process rows to [STAR,VR] first, so that "
    "each column's residues are written by one rank. Same Q bit for bit.");
  result.add_options()(
    "groupedSyrk",
    boost::program_options::bool_switch(&grouped_syrk)->default_value(false),
    "Experimental: in the computation of Q, take the product by groups of "
    "rows of P that have the same nonzero columns, over those columns only "
    "(the groups are found from P's exact zeros at every iteration, for "
    "each pass of the input window). Same Q bit for bit. Falls back to the "
    "dense product when the groups would save less than 5%.");
  result.add_options()(
    "sparseB",
    boost::program_options::bool_switch(&sparse_B)->default_value(false),
    "Experimental: store the free variable matrix B with its nonzero "
    "elements only. B is expanded block by block where it is used, so the "
    "results are unchanged; saves memory when B has many zeros.");
  result.add_options()(
    "stepLengthDouble",
    boost::program_options::bool_switch(&step_length_double)
      ->default_value(false),
    "Experimental: compute each block's smallest eigenvalue for the step "
    "lengths in double precision (LAPACK), and use SDPB's multiprecision "
    "eigenvalue only for a block whose double eigenvalue, with its error "
    "bound, could change the step length by more than "
    "stepLengthDoubleTol (relative). The GPU backend's scheme.");
  result.add_options()(
    "stepLengthDoubleTol",
    boost::program_options::value<double>(&step_length_double_tol)
      ->default_value(1e-10),
    "Experimental, with --stepLengthDouble: the relative error allowed in "
    "each block's step length (the GPU backend's SDPB_GPU_EIG_TOL).");
  result.add_options()(
    "stepLengthCheck",
    boost::program_options::bool_switch(&step_length_check)
      ->default_value(false),
    "Experimental: compute the step lengths both ways (default and "
    "--stepLengthDouble), use the default one, and print how they agree.");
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

void Solver_Parameters::apply_behaviour()
{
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
  // ranks of the node (with --multimodularTrsm; the same values)
  shared_block_solve = true;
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
  result.put("sparseB", p.sparse_B);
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
     << "sparseB                      = " << p.sparse_B << '\n'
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
