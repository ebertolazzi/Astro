#-----------------------------------------------------------------------#
#  file: astro_vendor_sources.cmake                                     #
#                                                                       #
#  Regenerates the self-contained copy of the C++ sources used to build #
#  the MATLAB toolbox (toolbox/src).  Run in script mode:               #
#                                                                       #
#    cmake -DASTRO_ROOT=<Astro checkout>                                #
#          -DUTILS_DIR=<UtilsLite checkout>                             #
#          -DGC_DIR=<GenericContainer checkout>                         #
#          -DQUARTIC_DIR=<quarticRootsFlocke checkout>                  #
#          -DTOOLBOX_DIR=<Astro/toolbox> -DSTAGE_DIR=<scratch dir>      #
#          -P astro_vendor_sources.cmake                                #
#                                                                       #
#  (the CMake target `astro_toolbox_sources` of toolbox/CMakeLists.txt  #
#  does exactly this).  Only the files that really change are touched,  #
#  so an up-to-date copy does not trigger a rebuild; files of toolbox/  #
#  src that are no longer part of the copy are removed.                 #
#-----------------------------------------------------------------------#

cmake_minimum_required(VERSION 3.28)

foreach(_v ASTRO_ROOT UTILS_DIR GC_DIR QUARTIC_DIR TOOLBOX_DIR STAGE_DIR)
  if(NOT DEFINED ${_v} OR "${${_v}}" STREQUAL "")
    message(FATAL_ERROR "astro_vendor_sources: ${_v} is not defined")
  endif()
endforeach()

foreach(_f
    "${ASTRO_ROOT}/src/Astro.cc"
    "${ASTRO_ROOT}/include/Astro.hh"
    "${UTILS_DIR}/src/Utils.hh"
    "${GC_DIR}/include/GenericContainer/GenericContainer.hh"
    "${QUARTIC_DIR}/src/PolynomialRoots.hh")
  if(NOT EXISTS "${_f}")
    message(FATAL_ERROR "astro_vendor_sources: missing ${_f}")
  endif()
endforeach()

set(DEST "${TOOLBOX_DIR}/src")
file(REMOVE_RECURSE "${STAGE_DIR}")
file(MAKE_DIRECTORY "${STAGE_DIR}")

# copy the files matching the globs ARGN into <stage>/<sub>, skipping the
# paths matching the regular expression EXCLUDE_REGEX (if given)
function(stage_files SUB EXCLUDE_REGEX)
  set(_files)
  foreach(_g IN LISTS ARGN)
    file(GLOB _gl "${_g}")
    list(APPEND _files ${_gl})
  endforeach()
  if(NOT "${EXCLUDE_REGEX}" STREQUAL "")
    list(FILTER _files EXCLUDE REGEX "${EXCLUDE_REGEX}")
  endif()
  if(NOT _files)
    message(FATAL_ERROR "astro_vendor_sources: nothing to copy for '${SUB}' from ${ARGN}")
  endif()
  file(COPY ${_files} DESTINATION "${STAGE_DIR}/${SUB}")
endfunction()

# --- Astro library: sources and public headers ---------------------------
# NB: Astro_autodiff.cc is needed even without automatic differentiation:
# it instantiates x_position<0>, ... (the scalar x_position(double) of Astro
# is the dual number of order 0).
stage_files("" "" "${ASTRO_ROOT}/src/*.cc")
stage_files("" "" "${ASTRO_ROOT}/include/Astro.hh")
file(COPY "${ASTRO_ROOT}/include/Astro" DESTINATION "${STAGE_DIR}")

# --- UtilsLite: header-only except Utils_fmt.cc (Eigen, fmt, autodiff) ---
stage_files("" "Utils_nonlinear_system|Utils_TinyAD|Utils_CLI11|Utils_TRON-saved"
  "${UTILS_DIR}/src/*.hh" "${UTILS_DIR}/src/Utils_fmt.cc")
stage_files("Utils" "" "${UTILS_DIR}/src/Utils/*.hxx")
stage_files("Utils/3rd" "" "${UTILS_DIR}/src/Utils/3rd/BS_thread_pool.hpp")
foreach(_d Eigen fmt autodiff)
  file(COPY "${UTILS_DIR}/src/Utils/3rd/${_d}" DESTINATION "${STAGE_DIR}/Utils/3rd")
endforeach()
file(GLOB _lic "${UTILS_DIR}/licenses3rd/*")
if(_lic)
  file(COPY ${_lic} DESTINATION "${STAGE_DIR}/licenses3rd")
endif()

# --- GenericContainer: core sources + headers ------------------------------
stage_files("" "" "${GC_DIR}/include/GenericContainer.hh")
stage_files("GenericContainer" "GenericContainer_ffi|GenericContainerInterface_C"
  "${GC_DIR}/src/*.cc" "${GC_DIR}/include/GenericContainer/*.hh"
  "${GC_DIR}/include/GenericContainer/*.h")

# --- quarticRootsFlocke (PolynomialRoots) ---------------------------------
stage_files("" "" "${QUARTIC_DIR}/src/*.cc" "${QUARTIC_DIR}/src/*.hh"
  "${QUARTIC_DIR}/src/*.hxx")

# --- synchronise toolbox/src with the stage (touch only what changed) ----
file(GLOB_RECURSE _new RELATIVE "${STAGE_DIR}" "${STAGE_DIR}/*")
set(_removed 0)
set(_updated 0)
if(EXISTS "${DEST}")
  file(GLOB_RECURSE _old RELATIVE "${DEST}" "${DEST}/*")
  set(_keep ${_new})
  foreach(_f IN LISTS _old)
    if(NOT _f IN_LIST _keep)
      file(REMOVE "${DEST}/${_f}")
      math(EXPR _removed "${_removed}+1")
    endif()
  endforeach()
endif()
foreach(_f IN LISTS _new)
  set(_do TRUE)
  if(EXISTS "${DEST}/${_f}")
    file(SHA1 "${STAGE_DIR}/${_f}" _h1)
    file(SHA1 "${DEST}/${_f}" _h2)
    if(_h1 STREQUAL _h2)
      set(_do FALSE)
    endif()
  endif()
  if(_do)
    get_filename_component(_dir "${DEST}/${_f}" DIRECTORY)
    file(MAKE_DIRECTORY "${_dir}")
    file(COPY_FILE "${STAGE_DIR}/${_f}" "${DEST}/${_f}")
    math(EXPR _updated "${_updated}+1")
  endif()
endforeach()
file(REMOVE_RECURSE "${STAGE_DIR}")

# --- license and shared compiler policy ----------------------------------
file(COPY_FILE "${ASTRO_ROOT}/license.txt" "${TOOLBOX_DIR}/license.txt" ONLY_IF_DIFFERENT)
file(MAKE_DIRECTORY "${TOOLBOX_DIR}/cmake")
file(COPY_FILE "${ASTRO_ROOT}/CMakeLists_compiler.txt"
     "${TOOLBOX_DIR}/cmake/CMakeLists_compiler.txt" ONLY_IF_DIFFERENT)

list(LENGTH _new _n)
message(STATUS "astro_toolbox_sources: ${DEST}: ${_n} files, ${_updated} written, ${_removed} removed")
