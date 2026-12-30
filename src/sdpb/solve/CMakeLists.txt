# Installed headers: solve.hxx and the headers it includes
sdpb_installed_headers(
  SDPB_Parameters.hxx
  Solution.hxx
  solve.hxx)

target_sources(sdpb_lib PRIVATE
  SDPB_Parameters.cxx
  Solution.cxx
  launch.cxx
  solve.cxx)
