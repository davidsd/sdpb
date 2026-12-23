add_executable(sdpb
  main.cxx
  SDPB_App_Parameters.cxx)
target_link_libraries(sdpb PRIVATE sdpb_lib MPSolve::MPSolve)
