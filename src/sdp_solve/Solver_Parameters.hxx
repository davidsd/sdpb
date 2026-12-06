#pragma once
// Parameters to control the behavior of an SDPSolver. See the manual
// for a detailed description of each.
//

#include "Solver_Parameters/Memory_Limit.hxx"
#include "sdpb_util/Environment.hxx"

#include <El.hpp>
#include <filesystem>
#include <boost/property_tree/ptree.hpp>
#include <boost/program_options.hpp>

#include <iostream>
#include <optional>

struct Solver_Parameters
{
  int64_t max_iterations{}, max_runtime{}, checkpoint_interval{};
  Memory_Limit max_memory{}, max_shared_memory{};
  bool find_primal_feasible{}, find_dual_feasible{}, detect_primal_feasible_jump{},
    detect_dual_feasible_jump{};
  // The CPU methods below are sdpb's behaviour, not options: sdpb's
  // SDPB_Parameters calls apply_behaviour(), which turns them on (other
  // programs, e.g. outer_limits, keep the defaults here, El's paths). The
  // reference paths they replaced are test hooks (sdpb_util/test_hooks.hxx).
  // Per-block Cholesky and L^{-1}B by multimodular BLAS,
  // see sdp_solve/SDP_Solver/run/multimodular/Readme.md
  bool multimodular_trsm{};
  // Cholesky of Q with the trailing update by multimodular BLAS, panel
  // width = this value (0: El::Cholesky)
  int64_t multimodular_cholesky_Q{};
  // number of ranks for the Q solves (0, or not below the number of ranks:
  // all ranks), see sdp_solve/SDP_Solver/run/step/Q_Grids.hxx
  int64_t q_solve_ranks{};
  // with multimodular_cholesky_Q: each diagonal block gathered once per
  // node / its factorization shared by the node's ranks; and the Q solves
  // keep their copies of Q's diagonal blocks, made once per node (same bits
  // in all three)
  bool q_cholesky_node_diag{}, q_cholesky_node_factor{}, q_solve_cache{};
  // faster paths of Q's BigInt syrk, the same Q bit for bit, see
  // BigInt_Shared_Memory_Syrk_Context::Options
  bool batch_crt{}, batch_residues{}, residues_no_clear{}, residues_star_vr{};
  // Decimal inputs cut to the working precision, see
  // sdpb_util/input_digits.hxx
  bool truncate_input_digits{};
  // The node-shared Schur block solve (with multimodular_trsm), see
  // sdpb_util/node_shared_solve.hxx; in sdpb the behaviour
  // (apply_behaviour())
  bool shared_block_solve{};
  // Q's BigInt syrk by groups of rows of P with the same nonzero columns,
  // the same Q bit for bit
  bool grouped_syrk{};
  // each block's step eigenvalue in double, with El::HermitianEig only
  // where double can't resolve the step length to step_length_double_tol
  // (the GPU backend's scheme); and (--stepLengthCheck) a check of it
  // against El::HermitianEig
  bool step_length_double{}, step_length_check{};
  double step_length_double_tol = 1e-10;
  // The bilinear pairings on fixed-width floats of fixed_width_limbs limbs
  // (0: GMP's limb count of the precision), see
  // sdp_solve/SDP_Solver/run/compute_bilinear_pairings/fixed_width.hxx
  bool fixed_width_bilinear{};
  // The search direction's Z and dY on fixed-width floats (same limbs), see
  // .../compute_search_direction/fixed_width_solve.hxx
  bool fixed_width_search_direction{};
  // Same limbs: the Schur complement from the fixed-width pairings (needs
  // fixed_width_bilinear); XY and the corrector's dX dY; Tr(A_p Z) and
  // sum_p A_p a_p (Schur RHS, dX, primal residues); the Choleskys of X and Y
  // (see sdp_solve/SDP_Solver/run/fixed_width_stages.hxx)
  bool fixed_width_schur_complement{};
  bool fixed_width_products{};
  bool fixed_width_constraint_sums{};
  bool fixed_width_cholesky{};
  int64_t fixed_width_limbs{};
  size_t precision{};

  // Initialized from Environment - MemAvailable
  String_To_Memory_Limit_Translator memory_limit_translator;

  El::BigFloat duality_gap_threshold, primal_error_threshold,
    dual_error_threshold, initial_matrix_scale_primal,
    initial_matrix_scale_dual, feasible_centering_parameter,
    infeasible_centering_parameter, step_length_reduction, max_complementarity,
    min_primal_step, min_dual_step;

  // Decision stops (unset = off). By weak duality, a dual feasible point with
  // dualObjective > dual_objective_stop certifies optimum > dual_objective_stop,
  // and a primal feasible point with primalObjective < primal_objective_stop
  // certifies optimum < primal_objective_stop.
  std::optional<El::BigFloat> dual_objective_stop, primal_objective_stop;

  // --errorFloorFactor K. K > 0: a residue is feasible below
  // max(threshold, K * 2^-precision * the size of its cancelling terms); see
  // sdp_solve/SDP_Solver/run/error_floor.hxx. 0 (default): off.
  El::BigFloat error_floor_factor;
  // sdpb's default of error_floor_factor (not given on the
  // command line) applies to objective calls only, b != 0;
  // SDP_Solver::run uses 0 when b = 0. An explicit
  // --errorFloorFactor applies to every call.
  bool error_floor_factor_objective_only = false;

  std::filesystem::path checkpoint_in, checkpoint_out;
  explicit Solver_Parameters(const Environment &env);
  boost::program_options::options_description options();

  // Options that are now the behaviour. Accepted with the value the call
  // already uses (an old script asks for what it gets); any other value
  // stops the call, naming the test hook or rule that replaced it. Not shown
  // in --help.
  static boost::program_options::options_description retired_options();
  static void
  check_retired_options(const boost::program_options::variables_map &vm);
  // sdpb's behaviour that has no option, after the options are parsed: the
  // CPU methods above, decimal inputs cut to the working precision + 20
  // guard digits, and the fixed-width kernels (up to 960 bits). Test hooks
  // (SDPB_TEST_HOOKS, sdpb_util/test_hooks.hxx) run the reference paths
  // instead. The multimodular kernels are off where they don't apply (SDPA
  // input; a precision whose residues and CRT in double would not be exact).
  void apply_behaviour(bool is_sdpa, bool error_floor_factor_given);
};

std::ostream &operator<<(std::ostream &os, const Solver_Parameters &p);

boost::property_tree::ptree to_property_tree(const Solver_Parameters &p);
