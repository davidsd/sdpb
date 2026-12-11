add_executable(pmp2sdp
  main.cxx
  Pmp2sdp_Parameters/Pmp2sdp_Parameters.cxx)
target_link_libraries(pmp2sdp PRIVATE sdpb_lib)
