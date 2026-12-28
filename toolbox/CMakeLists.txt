#-----------------------------------------------------------------------#
#  file: CMakeLists.txt  (MATLAB toolbox of Astro)                      #
#                                                                       #
#  Builds every MEX file of the toolbox from the self-contained copy of #
#  the sources in toolbox/src and from toolbox/src_mex, and puts them   #
#  in toolbox/bin.  The C++ sources are compiled once, in a static      #
#  library linked by every MEX file.                                    #
#                                                                       #
#  Typical use (from the toolbox directory, or with astro_build.m):     #
#                                                                       #
#    cmake -S . -B build -DMatlab_ROOT_DIR=/path/to/MATLAB              #
#    cmake --build build                                                #
#                                                                       #
#  Regenerate toolbox/src from the sibling checkouts of Astro,          #
#  UtilsLite, GenericContainer and quarticRootsFlocke:                  #
#                                                                       #
#    cmake --build build --target astro_toolbox_sources                 #
#                                                                       #
#  Copyright (C) 2016-2026                                              #
#      Enrico Bertolazzi                                                #
#      Dipartimento di Ingegneria Industriale                           #
#      Università degli Studi di Trento                                 #
#      email: enrico.bertolazzi@unitn.it                                #
#-----------------------------------------------------------------------#

cmake_minimum_required(VERSION 3.28)

# --------------------------------------------------------------------------
# Compiler policy shared by all the PINS components (C++20, Eigen alignment,
# warning level).  toolbox/cmake/CMakeLists_compiler.txt is a copy of the
# top-level file, refreshed by the astro_toolbox_sources target.
# --------------------------------------------------------------------------
if(EXISTS "${CMAKE_CURRENT_LIST_DIR}/../CMakeLists_compiler.txt")
  include("${CMAKE_CURRENT_LIST_DIR}/../CMakeLists_compiler.txt")
else()
  include("${CMAKE_CURRENT_LIST_DIR}/cmake/CMakeLists_compiler.txt")
endif()

project(
  AstroToolbox
  VERSION 1.0.0
  DESCRIPTION "MATLAB toolbox of the Astro astrodynamics library"
  LANGUAGES C CXX
)
pins_configure_compiler()

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# --------------------------------------------------------------------------
# MATLAB
# --------------------------------------------------------------------------
if(NOT Matlab_ROOT_DIR AND DEFINED ENV{Matlab_ROOT_DIR} AND NOT "$ENV{Matlab_ROOT_DIR}" STREQUAL "")
  set(Matlab_ROOT_DIR "$ENV{Matlab_ROOT_DIR}")
endif()
if(APPLE AND NOT Matlab_ROOT_DIR)
  file(GLOB _matlab_apps "/Applications/MATLAB_R*.app")
  if(_matlab_apps)
    list(SORT _matlab_apps ORDER DESCENDING)
    list(GET _matlab_apps 0 Matlab_ROOT_DIR)
  endif()
endif()
if(Matlab_ROOT_DIR)
  set(Matlab_ROOT_DIR "${Matlab_ROOT_DIR}" CACHE PATH "MATLAB root directory")
endif()
find_package(Matlab REQUIRED COMPONENTS MX_LIBRARY MEX_LIBRARY MAIN_PROGRAM)
message(STATUS "Matlab_ROOT_DIR = ${Matlab_ROOT_DIR}")

# --------------------------------------------------------------------------
# Regeneration of toolbox/src (replaces the old populate_toolbox.rb)
# --------------------------------------------------------------------------
# The toolbox is self-contained: toolbox/src holds the Astro sources and
# headers together with the part of UtilsLite (which brings Eigen, fmt and
# autodiff), GenericContainer and quarticRootsFlocke that Astro uses.  When the
# sibling checkouts are available the copy is refreshed at configure time
# (only the files that changed are written) and by the target
# astro_toolbox_sources; otherwise the copy already in toolbox/src is used.
set(ASTRO_ROOT_DIR "${CMAKE_CURRENT_SOURCE_DIR}/.." CACHE PATH "Astro library checkout (parent of toolbox)")
set(ASTRO_UTILSLITE_LOCAL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../UtilsLite" CACHE PATH "Local UtilsLite checkout")
set(ASTRO_QUARTIC_ROOTS_LOCAL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../quarticRootsFlocke" CACHE PATH "Local quarticRootsFlocke checkout")
# GenericContainer is cloned sometimes as "GC" and sometimes with the name of
# the upstream repository: the first directory that exists is used.
set(_gc_default_dir "${CMAKE_CURRENT_SOURCE_DIR}/../../GC")
foreach(_gc_candidate IN ITEMS "GC" "GenericContainer")
  if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../../${_gc_candidate}/include/GenericContainer/GenericContainer.hh")
    set(_gc_default_dir "${CMAKE_CURRENT_SOURCE_DIR}/../../${_gc_candidate}")
    break()
  endif()
endforeach()
set(ASTRO_GC_LOCAL_DIR "${_gc_default_dir}" CACHE PATH "Local GenericContainer checkout")
unset(_gc_default_dir)

set(_vendor_ready FALSE)
if(EXISTS "${ASTRO_ROOT_DIR}/src/Astro.cc"
   AND EXISTS "${ASTRO_UTILSLITE_LOCAL_DIR}/src/Utils.hh"
   AND EXISTS "${ASTRO_GC_LOCAL_DIR}/include/GenericContainer/GenericContainer.hh"
   AND EXISTS "${ASTRO_QUARTIC_ROOTS_LOCAL_DIR}/src/PolynomialRoots.hh")
  set(_vendor_ready TRUE)
endif()
option(ASTRO_TOOLBOX_REFRESH_SOURCES "Refresh toolbox/src from the sibling checkouts at configure time" ${_vendor_ready})

set(_vendor_cmd
  ${CMAKE_COMMAND}
    "-DASTRO_ROOT=${ASTRO_ROOT_DIR}"
    "-DUTILS_DIR=${ASTRO_UTILSLITE_LOCAL_DIR}"
    "-DGC_DIR=${ASTRO_GC_LOCAL_DIR}"
    "-DQUARTIC_DIR=${ASTRO_QUARTIC_ROOTS_LOCAL_DIR}"
    "-DTOOLBOX_DIR=${CMAKE_CURRENT_SOURCE_DIR}"
    "-DSTAGE_DIR=${CMAKE_CURRENT_BINARY_DIR}/vendor_stage"
    -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/astro_vendor_sources.cmake")

if(_vendor_ready)
  add_custom_target(astro_toolbox_sources
    COMMAND ${_vendor_cmd}
    COMMENT "Regenerating toolbox/src from the Astro, UtilsLite, GenericContainer and quarticRootsFlocke checkouts"
    VERBATIM)
  if(ASTRO_TOOLBOX_REFRESH_SOURCES)
    execute_process(COMMAND ${_vendor_cmd} RESULT_VARIABLE _vendor_rc)
    if(NOT _vendor_rc EQUAL 0)
      message(FATAL_ERROR "Regeneration of toolbox/src failed")
    endif()
  endif()
else()
  add_custom_target(astro_toolbox_sources
    COMMAND ${CMAKE_COMMAND} -E echo
      "astro_toolbox_sources: sibling checkouts of Astro/UtilsLite/GenericContainer/quarticRootsFlocke not found (set ASTRO_ROOT_DIR, ASTRO_UTILSLITE_LOCAL_DIR, ASTRO_GC_LOCAL_DIR, ASTRO_QUARTIC_ROOTS_LOCAL_DIR)"
    COMMAND ${CMAKE_COMMAND} -E false)
endif()

if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/src/Astro.cc")
  message(FATAL_ERROR "toolbox/src is empty: build the target astro_toolbox_sources first (needs the sibling checkouts)")
endif()

# --------------------------------------------------------------------------
# C++ library compiled once (Astro + the dependencies it needs)
# --------------------------------------------------------------------------
set(SRC_DIR "${CMAKE_CURRENT_SOURCE_DIR}/src")
file(GLOB ASTRO_TB_SOURCES CONFIGURE_DEPENDS "${SRC_DIR}/*.cc" "${SRC_DIR}/GenericContainer/*.cc")

add_library(astro_tb_core STATIC ${ASTRO_TB_SOURCES})
set_target_properties(astro_tb_core PROPERTIES
  POSITION_INDEPENDENT_CODE ON
  CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
target_include_directories(astro_tb_core SYSTEM PUBLIC
  "${SRC_DIR}/Utils/3rd" "${SRC_DIR}/Utils")
target_include_directories(astro_tb_core PUBLIC "${SRC_DIR}")
target_compile_definitions(astro_tb_core PUBLIC FMT_HEADER_ONLY
  $<$<OR:$<BOOL:${WIN32}>,$<BOOL:${MINGW}>>:_USE_MATH_DEFINES>)
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
  target_compile_options(astro_tb_core PUBLIC -stdlib=libc++)
  target_link_options(astro_tb_core PUBLIC -stdlib=libc++)
endif()
if(MSVC)
  target_compile_options(astro_tb_core PUBLIC /utf-8 /bigobj)
endif()

# --------------------------------------------------------------------------
# MEX files: one per dispatched wrapper (see toolbox/lib/*.m)
# --------------------------------------------------------------------------
set(ASTRO_MEX_LIST
  AstroMexWrapper             # class Astro
  AstroKeplerMexWrapper       # AstroKepler
  AstroDynamicsMexWrapper     # AstroDynamics
  AstroRocketMexWrapper       # AstroRocket
  AstroEnvironmentMexWrapper  # AstroEnvironment, AstroSunAnalytic
  AstroUnitsMexWrapper        # AstroUnits
  AstroTransferMexWrapper     # AstroTransfer (Lambert, DeltaV, ...)
)

set(ASTRO_BIN_DIR "${CMAKE_CURRENT_SOURCE_DIR}/bin")
file(MAKE_DIRECTORY "${ASTRO_BIN_DIR}")

# matlab_add_mex() would link the C++ MEX API entry points (cppMexFunction.map)
# that a classic `mexFunction` file does not define; the classic C entry point
# (c_mexapi_version.c + c_exportsmexfileversion.map) is used instead.
set(_mex_version_c "${Matlab_ROOT_DIR}/extern/version/c_mexapi_version.c")
set(_mex_export_map "${Matlab_EXTERN_LIBRARY_DIR}/c_exportsmexfileversion.map")

foreach(_mex IN LISTS ASTRO_MEX_LIST)
  add_library(mex_${_mex} MODULE "${CMAKE_CURRENT_SOURCE_DIR}/src_mex/mex_${_mex}.cc" "${_mex_version_c}")
  set_source_files_properties("${_mex_version_c}" PROPERTIES COMPILE_OPTIONS -w)
  set_target_properties(mex_${_mex} PROPERTIES
    PREFIX "" OUTPUT_NAME ${_mex} SUFFIX ".${Matlab_MEX_EXTENSION}"
    CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF
    LIBRARY_OUTPUT_DIRECTORY         "${ASTRO_BIN_DIR}"
    LIBRARY_OUTPUT_DIRECTORY_DEBUG   "${ASTRO_BIN_DIR}"
    LIBRARY_OUTPUT_DIRECTORY_RELEASE "${ASTRO_BIN_DIR}"
    RUNTIME_OUTPUT_DIRECTORY         "${ASTRO_BIN_DIR}"
    RUNTIME_OUTPUT_DIRECTORY_DEBUG   "${ASTRO_BIN_DIR}"
    RUNTIME_OUTPUT_DIRECTORY_RELEASE "${ASTRO_BIN_DIR}")
  target_include_directories(mex_${_mex} SYSTEM PRIVATE ${Matlab_INCLUDE_DIRS})
  target_include_directories(mex_${_mex} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src_mex")
  target_compile_definitions(mex_${_mex} PRIVATE MATLAB_MEX_FILE MATLAB_DEFAULT_RELEASE=R2018a)
  target_link_libraries(mex_${_mex} PRIVATE astro_tb_core ${Matlab_MEX_LIBRARY} ${Matlab_MX_LIBRARY} ${CMAKE_DL_LIBS})
  if(APPLE)
    target_link_options(mex_${_mex} PRIVATE "-Wl,-exported_symbols_list,${_mex_export_map}")
  elseif(UNIX)
    target_link_options(mex_${_mex} PRIVATE "-Wl,--version-script,${_mex_export_map}" -static-libgcc -static-libstdc++)
  endif()
endforeach()

add_custom_target(astro_toolbox_mex)
foreach(_mex IN LISTS ASTRO_MEX_LIST)
  add_dependencies(astro_toolbox_mex mex_${_mex})
endforeach()

# --------------------------------------------------------------------------
# MATLAB test suite:  ctest  (or  cmake --build build --target astro_toolbox_test)
# --------------------------------------------------------------------------
enable_testing()
set(_matlab_cmd "setup; results = run_all_tests; assert(all([results.Passed]))")
if(Matlab_MAIN_PROGRAM)
  add_test(
    NAME astro_matlab_tests
    COMMAND "${Matlab_MAIN_PROGRAM}" -batch "${_matlab_cmd}"
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
  add_custom_target(astro_toolbox_test
    COMMAND "${Matlab_MAIN_PROGRAM}" -batch "${_matlab_cmd}"
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    DEPENDS astro_toolbox_mex
    COMMENT "Running the MATLAB test suite"
    VERBATIM)
endif()
