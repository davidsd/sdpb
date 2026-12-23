# SdpbInstalledHeaders.cmake for CMake before 3.23, which has no FILE_SET: the include
# directories and the headers' install are explicit. Remove this file when SDPB requires 3.23.

target_include_directories(sdpb_lib PUBLIC "$<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/src>")

function(sdpb_installed_headers)
  foreach(header IN LISTS ARGN)
    file(RELATIVE_PATH path "${PROJECT_SOURCE_DIR}/src" "${CMAKE_CURRENT_SOURCE_DIR}/${header}")
    set_property(GLOBAL APPEND PROPERTY sdpb_installed_headers "${path}")
  endforeach()
endfunction()

function(sdpb_install_library export component)
  install(TARGETS sdpb_lib EXPORT ${export}
    ARCHIVE COMPONENT ${component}
    INCLUDES DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
  get_property(headers GLOBAL PROPERTY sdpb_installed_headers)
  foreach(header IN LISTS headers)
    get_filename_component(dir "${header}" DIRECTORY)
    install(FILES "${PROJECT_SOURCE_DIR}/src/${header}"
      DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/${dir}" COMPONENT ${component})
  endforeach()
endfunction()
