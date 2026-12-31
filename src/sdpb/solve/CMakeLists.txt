# Installed headers: solve.hxx, run_program.hxx and the headers they include
sdpb_installed_headers(
  SDPB_App_Parameters.hxx
  SDPB_Parameters.hxx
  Loaded_SDP.hxx
  Solution.hxx
  run_program.hxx
  solve.hxx)

# '--version' prints the version in mps/version.h. The library doesn't link to
# MPSolve, and searches its folder last.
set_source_files_properties(SDPB_App_Parameters.cxx TARGET_DIRECTORY sdpb_lib PROPERTIES
  COMPILE_OPTIONS "-idirafter;${MPSolve_INCLUDE_DIR}")

target_sources(sdpb_lib PRIVATE
  SDPB_App_Parameters.cxx
  SDPB_Parameters.cxx
  Loaded_SDP.cxx
  Solution.cxx
  launch.cxx
  run_program.cxx
  solve.cxx)
