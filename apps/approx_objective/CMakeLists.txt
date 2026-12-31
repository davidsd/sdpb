add_executable(approx_objective
  main.cxx
  Approx_Parameters.cxx
  check_solution.cxx
  setup_solver.cxx
  Approx_Objective/Approx_Objective.cxx)
target_link_libraries(approx_objective PRIVATE sdpb_lib)
