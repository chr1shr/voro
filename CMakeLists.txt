# Voro++ CMake build file
# By Chris H. Rycroft and the Rycroft Group
#
# This is an alternative to the GNU Make build. It can build static or shared
# libraries, and it installs a CMake package configuration file and a
# pkg-config file, so that other projects can find Voro++. Typical use:
#
#   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
#   cmake --build build -j 8
#   ctest --test-dir build
#   cmake --install build --prefix /usr/local

cmake_minimum_required(VERSION 3.10)

project(voro++ VERSION 1.0.0 LANGUAGES CXX)

# The shared library version. It changes whenever the binary interface
# changes. Version 0.4.6 was packaged with library versions 0 and 1 by
# different distributions, so version 1.0 uses 2 to avoid clashing with them.
set(VORO_SOVERSION "2")

# Build in release mode if no build type or flags are given
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CXX_FLAGS)
  set(CMAKE_BUILD_TYPE Release CACHE STRING
    "Choose the type of build: None Debug Release RelWithDebInfo MinSizeRel." FORCE)
endif()

include(GNUInstallDirs)

# Build the examples and tests by default only if this is the top-level
# project, and not when Voro++ is included in another project with
# add_subdirectory or FetchContent
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(VORO_TOP_LEVEL ON)
else()
  set(VORO_TOP_LEVEL OFF)
endif()

########################################################################
# User options                                                         #
########################################################################
option(BUILD_SHARED_LIBS "Build a shared library instead of a static one" OFF)
option(VORO_ENABLE_OPENMP "Enable multithreading with OpenMP, if available" ON)
option(VORO_BUILD_CMD_LINE "Build the voro++ command-line utility" ON)
option(VORO_BUILD_EXAMPLES "Build the example programs" ${VORO_TOP_LEVEL})
option(VORO_BUILD_TESTS "Build the regression tests" ${VORO_TOP_LEVEL})
option(VORO_ENABLE_DOXYGEN "Add a target for the Doxygen reference manual" ON)

########################################################################
# The library                                                          #
########################################################################
set(VORO_SOURCES
  src/cell_2d.cc src/cell_3d.cc src/common.cc src/container_2d.cc
  src/container_3d.cc src/container_tri.cc src/iter_2d.cc src/iter_3d.cc
  src/particle_list.cc src/unitcell.cc src/v_base_2d.cc src/v_base_3d.cc
  src/v_compute_2d.cc src/v_compute_3d.cc src/wall.cc src/wall_2d.cc
  src/wall_3d.cc)

set(VORO_HEADERS
  src/c_info.hh src/cell_2d.hh src/cell_3d.hh src/common.hh src/config.hh
  src/container_2d.hh src/container_3d.hh src/container_tri.hh
  src/iter_2d.hh src/iter_3d.hh src/particle_list.hh src/particle_order.hh
  src/rad_option.hh src/unitcell.hh src/v_base_2d.hh src/v_base_3d.hh
  src/v_compute_2d.hh src/v_compute_3d.hh src/voro++.hh src/wall.hh
  src/wall_2d.hh src/wall_3d.hh src/worklist_2d.hh src/worklist_3d.hh)

add_library(voro++ ${VORO_SOURCES})
add_library(VORO::voro++ ALIAS voro++)
set_target_properties(voro++ PROPERTIES
  VERSION ${PROJECT_VERSION}
  SOVERSION ${VORO_SOVERSION}
  POSITION_INDEPENDENT_CODE ON)

# The headers are used as #include "voro++.hh", from the source directory
# while building and from include/voro++ after installation
target_include_directories(voro++ PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/voro++>)

# OpenMP is linked publicly, since some multithreaded routines are defined in
# the headers and must be compiled in the same way in the calling program
if(VORO_ENABLE_OPENMP)
  find_package(OpenMP)
  if(OpenMP_CXX_FOUND)
    target_link_libraries(voro++ PUBLIC OpenMP::OpenMP_CXX)
  else()
    message(STATUS "OpenMP not found; building Voro++ without multithreading")
  endif()
endif()

########################################################################
# The command-line utility, examples, and tests                       #
########################################################################
if(VORO_BUILD_CMD_LINE)
  add_executable(voro++_cmd src/cmd_line.cc)
  target_link_libraries(voro++_cmd PRIVATE voro++)
  set_target_properties(voro++_cmd PROPERTIES OUTPUT_NAME voro++
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/src")
  install(TARGETS voro++_cmd RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()

if(VORO_BUILD_EXAMPLES)
  file(GLOB EXAMPLE_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/examples/*/*.cc)
  foreach(SOURCE ${EXAMPLE_SOURCES})
    get_filename_component(PROGNAME ${SOURCE} NAME_WE)
    get_filename_component(DIRPATH ${SOURCE} DIRECTORY)
    get_filename_component(DIRNAME ${DIRPATH} NAME)

    # The programs in no_release are for development and are not built
    if(NOT DIRNAME STREQUAL "no_release")
      set(TARGET example_${DIRNAME}_${PROGNAME})
      add_executable(${TARGET} ${SOURCE})
      target_link_libraries(${TARGET} PRIVATE voro++)
      set_target_properties(${TARGET} PROPERTIES OUTPUT_NAME ${PROGNAME}
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/examples/${DIRNAME}")
    endif()
  endforeach()
endif()

if(VORO_BUILD_TESTS)
  enable_testing()
  foreach(TEST cell_geometry cell_2d tessellation_3d tessellation_2d subset
               triclinic threads robustness_3d)
    add_executable(test_${TEST} tests/${TEST}.cc)
    target_link_libraries(test_${TEST} PRIVATE voro++)
    set_target_properties(test_${TEST} PROPERTIES
      RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/tests")
    add_test(NAME ${TEST} COMMAND test_${TEST})
  endforeach()
endif()

if(VORO_ENABLE_DOXYGEN)
  find_package(Doxygen)
  if(DOXYGEN_FOUND)
    add_custom_target(doxygen COMMAND ${DOXYGEN_EXECUTABLE} Doxyfile
      WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/src
      COMMENT "Building the Doxygen reference manual")
  endif()
endif()

########################################################################
# Installation                                                         #
########################################################################
install(TARGETS voro++ EXPORT VOROTargets
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(FILES ${VORO_HEADERS} DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/voro++)
install(FILES man/voro++.1 DESTINATION ${CMAKE_INSTALL_MANDIR}/man1)

# CMake package files, so that other projects can use find_package(VORO) and
# link to the target VORO::voro++
include(CMakePackageConfigHelpers)
set(VORO_CMAKE_DIR ${CMAKE_INSTALL_LIBDIR}/cmake/VORO)
install(EXPORT VOROTargets FILE VOROTargets.cmake NAMESPACE VORO::
  DESTINATION ${VORO_CMAKE_DIR})
configure_package_config_file(cmake/VOROConfig.cmake.in
  ${CMAKE_CURRENT_BINARY_DIR}/VOROConfig.cmake
  INSTALL_DESTINATION ${VORO_CMAKE_DIR})
write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/VOROConfigVersion.cmake
  VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/VOROConfig.cmake
  ${CMAKE_CURRENT_BINARY_DIR}/VOROConfigVersion.cmake
  DESTINATION ${VORO_CMAKE_DIR})

# A pkg-config file, for builds that don't use CMake
if(VORO_ENABLE_OPENMP AND OpenMP_CXX_FOUND)
  set(VORO_PC_CFLAGS "${OpenMP_CXX_FLAGS}")
  set(VORO_PC_LIBS "${OpenMP_CXX_FLAGS}")
else()
  set(VORO_PC_CFLAGS "")
  set(VORO_PC_LIBS "")
endif()
# The prefix in the pkg-config file is written relative to the file's own
# location, so that it stays correct if the installation prefix is chosen at
# install time with "cmake --install build --prefix ..."
if(IS_ABSOLUTE "${CMAKE_INSTALL_LIBDIR}" OR IS_ABSOLUTE "${CMAKE_INSTALL_INCLUDEDIR}")
  set(VORO_PC_PREFIX "${CMAKE_INSTALL_PREFIX}")
else()
  file(RELATIVE_PATH VORO_PC_REL "/${CMAKE_INSTALL_LIBDIR}/pkgconfig" "/")
  string(REGEX REPLACE "/$" "" VORO_PC_REL "${VORO_PC_REL}")
  set(VORO_PC_PREFIX "\${pcfiledir}/${VORO_PC_REL}")
endif()
configure_file(cmake/voro++.pc.in ${CMAKE_CURRENT_BINARY_DIR}/voro++.pc @ONLY)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/voro++.pc
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)
