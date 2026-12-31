# Programs. Their own headers are included from here, e.g.
# "approx_objective/Approx_Parameters.hxx"; the library's as "sdpb/...".
# src/ first, as in waf and the tests: apps/sdpb/ and src/sdpb/ share the
# prefix "sdpb/".
include_directories(${PROJECT_SOURCE_DIR}/src ${CMAKE_CURRENT_SOURCE_DIR})

add_subdirectory(pmp2sdp)
add_subdirectory(sdpb)
add_subdirectory(ope_oracle)
add_subdirectory(approx_objective)
add_subdirectory(pmp2functions)
add_subdirectory(spectrum)
