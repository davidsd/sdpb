# Programs. Their own headers are included from here, e.g.
# "outer_limits/Function.hxx"; the library's as "sdpb/...".
# src/ first, as in waf and the tests: apps/sdpb/ and src/sdpb/ share the
# prefix "sdpb/".
include_directories(${PROJECT_SOURCE_DIR}/src ${CMAKE_CURRENT_SOURCE_DIR})

add_subdirectory(pmp2sdp)
add_subdirectory(sdpb)
add_subdirectory(pvm2sdp)
add_subdirectory(sdp2input)
add_subdirectory(outer_limits)
add_subdirectory(approx_objective)
add_subdirectory(pmp2functions)
add_subdirectory(spectrum)
