# Installed headers of sdpb_lib, included as "sdpb/<dir>/...":
# - sdpb_installed_headers(<header>...) in src/sdpb/<dir>/CMakeLists.txt adds headers of that
#   directory. The lists are the same as installed_headers in wscript:
#   dev/check_installed_headers.py checks both.
# - sdpb_install_library(<export> <component>) installs sdpb_lib with its headers.
# Included after add_library(sdpb_lib).

if(CMAKE_VERSION VERSION_LESS 3.23)
  include("${CMAKE_CURRENT_LIST_DIR}/SdpbInstalledHeadersOldCMake.cmake")
  return()
endif()

# The headers are a FILE_SET of sdpb_lib: CMake adds src/ to its include directories (and the
# install's include/ to those of SDPB::sdpb), and installs the headers with it.
target_sources(sdpb_lib PUBLIC FILE_SET HEADERS BASE_DIRS "${PROJECT_SOURCE_DIR}/src")

function(sdpb_installed_headers)
  target_sources(sdpb_lib PUBLIC FILE_SET HEADERS FILES ${ARGN})
endfunction()

function(sdpb_install_library export component)
  install(TARGETS sdpb_lib EXPORT ${export}
    ARCHIVE COMPONENT ${component}
    FILE_SET HEADERS COMPONENT ${component})
endfunction()
