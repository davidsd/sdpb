add_executable(ope_oracle
  Ellipsoid.cxx
  main.cxx
  replies.cxx)
target_link_libraries(ope_oracle PRIVATE sdpb_lib)
