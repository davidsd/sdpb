add_executable(sdpb
  main.cxx
  SDPB_App_Parameters.cxx)
# 'sdpb --version' prints the version in mps/version.h. sdpb doesn't link to MPSolve.
add_library(mpsolve_headers INTERFACE IMPORTED)
set_target_properties(mpsolve_headers PROPERTIES INTERFACE_INCLUDE_DIRECTORIES "${MPSolve_INCLUDE_DIR}")
target_link_libraries(sdpb PRIVATE sdpb_lib mpsolve_headers)
