# The first word of a GMP number may be almost empty. L words cover
# 64*(L-1) bits. Compile only the requested widths, in increasing order.
# At 28 words factor_and_invert_accurately() may take 43 words, plus one
# product guard word (118 base-2^24 digits, 248 primes). At 29 it
# needs 120 digits and 252 primes, beyond Residue_Basis's 250.
# Above 17 words, for 1024 bits, only some widths: each one adds to the time
# of a build. A precision between them takes the next larger one.
set(SDPB_WORDS 4 5 6 7 8 9 10 11 12 13 14 15 16 17 20 24 28 CACHE STRING
  "Matrix kernel widths in 64-bit words, 4 through 28")
if(NOT SDPB_WORDS)
  message(FATAL_ERROR "SDPB_WORDS needs at least one matrix kernel width")
endif()
foreach(words IN LISTS SDPB_WORDS)
  if(NOT words MATCHES "^[1-9][0-9]*$" OR words LESS 4 OR words GREATER 28)
    message(FATAL_ERROR "SDPB_WORDS entry '${words}' must be an integer from 4 through 28 (Schur guard words must fit the residue basis)")
  endif()
endforeach()
list(REMOVE_DUPLICATES SDPB_WORDS)
list(SORT SDPB_WORDS COMPARE NATURAL)
list(TRANSFORM SDPB_WORDS REPLACE "(.+)" "M(\\1)" OUTPUT_VARIABLE words_macro)
list(JOIN words_macro " " words_macro)
file(CONFIGURE OUTPUT "${generated_dir}/sdpb_words.hxx"
  CONTENT "#pragma once\n#define SDPB_FOR_EACH_WORDS(M) @words_macro@\n" @ONLY)

sdpb_installed_headers(
  Matrix.hxx
  Residues_Of.hxx)

# Enable the vector kernels only for native builds on a suitable CPU.
# Cross builds can still select them through the target compiler flags.
if(NOT CMAKE_CROSSCOMPILING)
  include(CheckCXXSourceRuns)
  check_cxx_source_runs([=[
    int main() {
      return !(__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma"));
    }
  ]=] SDPB_HAVE_AVX2_FMA)
endif()

# Keep the instruction set local to the kernels. The object files belong
# to libsdpb, including for clients of the installed static library.
function(sdpb_matrix_objects target)
  add_library(${target} OBJECT ${ARGN})
  set_target_properties(${target} PROPERTIES POSITION_INDEPENDENT_CODE ON)
  target_include_directories(${target} PRIVATE "${PROJECT_SOURCE_DIR}/src")
  target_link_libraries(${target} PRIVATE ${SDPB_DEPENDENCIES} sdpb_options)
  set_target_properties(${target} PROPERTIES SDPB_NO_DEBUG_INFO ON)
  # As in the rest of the library. If a file is compiled without
  # BOOST_STACKTRACE_LINK, no stack trace shows source locations.
  target_compile_definitions(${target} PRIVATE
    $<TARGET_PROPERTY:sdpb_lib,INTERFACE_COMPILE_DEFINITIONS>)
  if(SDPB_HAVE_AVX2_FMA)
    # Without a processor to tune for, GCC 10 splits each unaligned load
    # and store of a vector in two.
    target_compile_options(${target} PRIVATE -mavx2 -mfma -mtune=native)
  endif()
  target_sources(sdpb_lib PRIVATE $<TARGET_OBJECTS:${target}>)
endfunction()

sdpb_matrix_objects(sdpb_matrix
  Cholesky_Factor.cxx
  Matrix.cxx
  Q_Cholesky.cxx
  Schur_Cholesky_Factor.cxx
  centrality_correction.cxx
  Staircase_Matrix.cxx
  kernels/parallel_for.cxx
  kernels/Residue_Basis.cxx
  resources.cxx)
# Otherwise the compiler decides which products and sums are fused into one
# rounding, and the last digits of the search direction depend on it.
set_source_files_properties(centrality_correction.cxx PROPERTIES
  COMPILE_OPTIONS -ffp-contract=off)

foreach(words IN LISTS SDPB_WORDS)
  sdpb_matrix_objects(sdpb_q_${words} kernels/q/Q_System.cxx)
  target_compile_definitions(sdpb_q_${words} PRIVATE SDPB_WORDS_COMPILED=${words})
  sdpb_matrix_objects(sdpb_traces_${words} kernels/sparse_traces.cxx)
  target_compile_definitions(sdpb_traces_${words} PRIVATE SDPB_WORDS_COMPILED=${words})
endforeach()

# Cholesky_Factor needs it for L and L + 1 words, factor_and_invert_accurately<L>()
# for L + 1 through L + L / 2 + 1
foreach(words IN LISTS SDPB_WORDS)
  math(EXPR last "${words} + ${words} / 2 + 1")
  foreach(factor_words RANGE ${words} ${last})
    if(NOT TARGET sdpb_factor_${factor_words})
      sdpb_matrix_objects(sdpb_factor_${factor_words} kernels/factor_and_invert.cxx)
      target_compile_definitions(sdpb_factor_${factor_words} PRIVATE SDPB_WORDS_COMPILED=${factor_words})
    endif()
  endforeach()
endforeach()
