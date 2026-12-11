# Writes <OUTPUT> defining SDPB_VERSION_STRING as <VERSION>, or, if it is empty, from 'git describe'.
# With PACKAGE_OUTPUT, also writes <PACKAGE_OUTPUT> setting SDPB_VERSION, for the installed CMake package.
# Runs at every build:
#   cmake -DVERSION=<version> -DSOURCE_DIR=<dir> -DGIT_EXECUTABLE=<git> -DOUTPUT=<file>
#         [-DPACKAGE_OUTPUT=<file>] -P SdpbVersion.cmake

if(VERSION)
  set(version "${VERSION}")
else()
  set(version unknown)
  if(GIT_EXECUTABLE)
    execute_process(COMMAND "${GIT_EXECUTABLE}" describe --tags --always --dirty
      WORKING_DIRECTORY "${SOURCE_DIR}"
      RESULT_VARIABLE result OUTPUT_VARIABLE git_version OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(result EQUAL 0)
      set(version "${git_version}")
    endif()
  endif()
endif()

# Writes <file> only on change, so that files including it are not recompiled; then prints
# [<message>]
function(write_if_changed file content)
  set(old_content "")
  if(EXISTS "${file}")
    file(READ "${file}" old_content)
  endif()
  if(NOT content STREQUAL old_content)
    file(WRITE "${file}" "${content}")
    if(ARGC GREATER 2)
      message(STATUS "${ARGV2}")
    endif()
  endif()
endfunction()

# Escape for a C string literal
string(REPLACE "\\" "\\\\" escaped "${version}")
string(REPLACE "\"" "\\\"" escaped "${escaped}")
write_if_changed("${OUTPUT}" "#pragma once\n#define SDPB_VERSION_STRING \"${escaped}\"\n"
  "SDPB version: ${version}")

if(PACKAGE_OUTPUT)
  # Also escape $ for a CMake string
  string(REPLACE "$" "\\$" escaped "${escaped}")
  write_if_changed("${PACKAGE_OUTPUT}" "set(SDPB_VERSION \"${escaped}\")\n")
endif()
