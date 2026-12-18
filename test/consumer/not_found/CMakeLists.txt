# A project for which find_package(SDPB) must not find SDPB (test_cmake_package.cmake):
#   cmake -S test/consumer/not_found -B <dir> -DCMAKE_PREFIX_PATH=<SDPB prefix> -DEXPECTED=<regex>
#         [-DOTHER_BOOST_INCLUDE=<dir>] [-DFLINT_ROOT=<prefix>]
# OTHER_BOOST_INCLUDE: the include directory of a target Boost::headers that the project makes
# before find_package(SDPB), as find_package(Boost) would. Configuring fails unless SDPB is not
# found with a message that matches EXPECTED.
cmake_minimum_required(VERSION 3.21)
project(sdpb_not_found LANGUAGES CXX)

if(OTHER_BOOST_INCLUDE)
  add_library(Boost::headers INTERFACE IMPORTED)
  set_target_properties(Boost::headers PROPERTIES INTERFACE_INCLUDE_DIRECTORIES "${OTHER_BOOST_INCLUDE}")
endif()
find_package(SDPB QUIET)
if(SDPB_FOUND)
  message(FATAL_ERROR "SDPB found")
endif()
if(NOT SDPB_NOT_FOUND_MESSAGE MATCHES "${EXPECTED}")
  message(FATAL_ERROR "SDPB not found, but the message doesn't match \"${EXPECTED}\": ${SDPB_NOT_FOUND_MESSAGE}")
endif()
message(STATUS "SDPB not found, as expected: ${SDPB_NOT_FOUND_MESSAGE}")
