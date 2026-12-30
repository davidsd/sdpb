target_sources(sdpb_lib PRIVATE
  SDP.cxx
  Block_Info.cxx
  parse_sdpa/parse_sdpa.cxx
  SDP_Solver/save_checkpoint.cxx
  SDP_Solver/run/compute_dual_residues_and_error.cxx
  SDP_Solver/run/step/compute_S.cxx
  SDP_Solver/run/step/compute_search_direction.cxx
  SDP_Solver/run/step/refine_point.cxx
  SDP_Solver/run/step/step.cxx
  SDP_Solver/run/run.cxx
  SDP_Solver/run/compute_primal_residues_and_error.cxx
  SDP_Solver/run/compute_objectives.cxx
  SDP_Solver/load_checkpoint/load_checkpoint.cxx
  SDP_Solver/SDP_Solver.cxx)
