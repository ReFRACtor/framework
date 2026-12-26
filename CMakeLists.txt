# Cmake will complain unless this is before project. 3.27 as the skeleton;
# its policies make FindPython3 take the first python on the path (the
# environment's) rather than the newest one on the system.
cmake_minimum_required(VERSION 3.27)

# This must be called before project() since it sets this variable as empty into the cache
set(CMAKE_BUILD_TYPE Release CACHE STRING "Type of build to create, Release (optimized) by default")

# Define the name of our project
project(refractor)

# Version number
set(REFRACTOR_MAJOR_VERSION "2.0.0")

# Mark that we are using
enable_language(Fortran)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Always write compile_commands.json in the build directory. clangd and the
# other clang tools read it (see script/make_compile_commands.py).
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Conda has a separate set of debug flags defined, which is more than just
# adding a -g. If we are doing a debug rather than release build, use those
# flags if we find them.
set(DEBUG_CXXFLAGS "$ENV{DEBUG_CXXFLAGS}" CACHE STRING "Flags to use in Debug")
set(DEBUG_CFLAGS "$ENV{DEBUG_CFLAGS}" CACHE STRING "Flags to use in Debug")
set(DEBUG_FFLAGS "$ENV{DEBUG_FFLAGS}" CACHE STRING "Flags to use in Debug")
if(CMAKE_BUILD_TYPE STREQUAL "Debug")
  if(DEBUG_CXXFLAGS)
    set(CMAKE_CXX_FLAGS "${DEBUG_CXXFLAGS}")
  endif(DEBUG_CXXFLAGS)
  if(DEBUG_CFLAGS)
    set(CMAKE_C_FLAGS "${DEBUG_CFLAGS}")
  endif(DEBUG_CFLAGS)
  # Conda's DEBUG_CXXFLAGS and DEBUG_CFLAGS are written for its gcc; clang
  # (the clang configuration, env/clang16) stops on the one gcc-only option
  # in them.
  foreach(_rf_lang C CXX)
    if(CMAKE_${_rf_lang}_COMPILER_ID MATCHES "Clang")
      string(REPLACE "-fvar-tracking-assignments" "" CMAKE_${_rf_lang}_FLAGS
        "${CMAKE_${_rf_lang}_FLAGS}")
    endif()
  endforeach()
  if(DEBUG_FFLAGS)
    # Suppress warning about comparing reals. This is often a bad thing
    # to do, but the fortran code we have does this the "right" way, e.g.
    # checking for identical to zero as a flag value.
    set(CMAKE_Fortran_FLAGS "${DEBUG_FFLAGS}  -Wno-compare-reals")
  endif(DEBUG_FFLAGS)
endif(CMAKE_BUILD_TYPE STREQUAL "Debug")

# A debug build without conda's DEBUG_CXXFLAGS: CMake starts CMAKE_CXX_FLAGS
# from CXXFLAGS, which in a conda environment have -O2, and adds only -g for
# Debug. Use -Og then, as DEBUG_CXXFLAGS do.
if(CMAKE_CXX_FLAGS MATCHES "(^| )-O[1-3s]( |$)")
  add_compile_options($<$<AND:$<CONFIG:Debug>,$<COMPILE_LANGUAGE:C,CXX>>:-Og>)
endif()

# libstdc++'s checks of preconditions (operator[] in range, front() of a
# non-empty container, ...), in every build type: measured in Release
# their cost is within the run-to-run noise.
option(REFRACTOR_GLIBCXX_ASSERTIONS "Compile framework's C++ with libstdc++'s precondition checks (_GLIBCXX_ASSERTIONS)" ON)
if(REFRACTOR_GLIBCXX_ASSERTIONS)
  add_compile_definitions($<$<COMPILE_LANGUAGE:CXX>:_GLIBCXX_ASSERTIONS>)
endif()

# Warnings for framework's own C++ (the library and test_all, not the SWIG
# wrapper or the third party code), in every build type: before 2.0 they
# came only from conda's DEBUG_CXXFLAGS. -DREFRACTOR_WERROR=ON makes them
# errors.
# The shared projects' set (cxx-python-skeleton).
set(REFRACTOR_WARNINGS -Wall -Wextra -Wpedantic -Wshadow -Wold-style-cast
  -Wsuggest-override -Wnon-virtual-dtor -Wconversion -Wsign-conversion
  -Wcast-qual -Wformat=2 -Wdeprecated-copy-dtor)
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  list(APPEND REFRACTOR_WARNINGS -Wduplicated-cond -Wduplicated-branches
    -Wlogical-op)
endif()
option(REFRACTOR_WERROR "Treat warnings in framework's own C++ as errors" OFF)
if(REFRACTOR_WERROR)
  list(APPEND REFRACTOR_WARNINGS -Werror)
endif()

# Anaconda enables the -fopenmp flag for fortran with its standard compiler
# flags. This causes problems with lidort (which was fairly hard to track
# down). -fopenmp implies -frecursive which makes every function in fortran
# recursive. A side effect of this is all variables are declared on the stack
# instead of the heap. lidort uses a large number of variables, which
# completely exhausts the stack. This is particularly hard to track down
# because the effect of the exhausting the stack is a segmentation fault,
# so you don't immediately know the stack is the problem. To avoid this,
# we explicitely turn of openmp even if the flag is initially turn it on.

if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  add_definitions("-fno-openmp")
endif(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")

# Another annoying thing Anaconda does on the mac is add
# -Wl,-dead_strip_dylibs. Not really clear why this would be imposed on all
# environments, but it is at least currently done. This causes
# "lazy symbol bindings failed" errors, in particular libgsl does lazy
# bindings iwht libgslcblas. It is common to include libraries on the link
# line for reasons other than directly providing symbols, so we really want
# the CMake rule to determine what libraries to include rather than having
# the linker toss libraries out it "thinks" it doesn't need. We strip
# the option out if it gets set by the passed in LDFLAGS from the Anaconda
# environment.
if(CMAKE_EXE_LINKER_FLAGS)
    string(REPLACE "-Wl,-dead_strip_dylibs" "" CMAKE_EXE_LINKER_FLAGS
           ${CMAKE_EXE_LINKER_FLAGS})
endif()

if(CMAKE_MODULE_LINKER_FLAGS)
    string(REPLACE "-Wl,-dead_strip_dylibs" "" CMAKE_MODULE_LINKER_FLAGS
           ${CMAKE_MODULE_LINKER_FLAGS})
endif()

if(CMAKE_SHARED_LINKER_FLAGS)
    string(REPLACE "-Wl,-dead_strip_dylibs" "" CMAKE_SHARED_LINKER_FLAGS
           ${CMAKE_SHARED_LINKER_FLAGS})
endif()

# Give every library and program we link a GNU Build ID, so a test can tell
# whether it loads the librefractor.so just built or an older installed one
# (test/check_build_id.sh). add_link_options needs CMake 3.13.
if(NOT APPLE)
  add_link_options(-Wl,--build-id)
endif()

# Sanitizers: -DREFRACTOR_SANITIZERS=ON for AddressSanitizer and
# UndefinedBehaviorSanitizer, or a comma separated list (e.g. address).
# Adapted from cxx-python-skeleton's SKELETON_SANITIZERS. Run by hand in its
# own build directory and environment prefix (an ASan librefractor.so
# installed in a shared prefix breaks every other build's python import).
#
# * Only the C and C++ code built here gets the flags, through
#   add_compile_options/add_link_options. Never through CMAKE_*_FLAGS:
#   thirdparty/ passes CMAKE_Fortran_FLAGS on to the RT libraries it builds
#   (LIDORT, VLIDORT, 2stream). Fortran isn't instrumented at all, neither
#   those vendored libraries nor lib/'s own Fortran (mostly vendored RT code
#   too, and the generated interface wrappers): gfortran's checks there are
#   -fcheck=all (in conda's DEBUG_FFLAGS), the RT code already runs close to
#   the stack limit (see -fno-openmp above), and an uninstrumented library
#   works under ASan.
# * The SWIG wrapper module (bindings/python) gets ASan only, not UBSan: it
#   is 300 generated modules (which F5 replaces), slow to compile under
#   UBSan, and the code it calls is checked in librefractor.so.
# * The tests set the sanitizer options (test/run_suite.sh, with
#   script/lsan.supp and script/ubsan.supp), and the python tests preload
#   the runtimes (test/pytest_wrap.sh), since python itself isn't built
#   with them.
set(REFRACTOR_SANITIZERS "" CACHE STRING
  "Sanitizers to build with: ON for address,undefined, or a comma separated list")
if(REFRACTOR_SANITIZERS STREQUAL "ON")
  set(REFRACTOR_SANITIZERS address,undefined CACHE STRING "" FORCE)
elseif(REFRACTOR_SANITIZERS MATCHES "^(OFF|NO|FALSE|0)$")
  set(REFRACTOR_SANITIZERS "" CACHE STRING "" FORCE)
endif()
# The compile options added, kept so bindings/python can take them off the
# SWIG wrapper (REFRACTOR_SANITIZER_COMPILE_OPTIONS), and what it gets instead
# (REFRACTOR_SANITIZER_WRAPPER_OPTIONS: address only).
set(REFRACTOR_SANITIZER_COMPILE_OPTIONS "")
set(REFRACTOR_SANITIZER_WRAPPER_OPTIONS "")
set(REFRACTOR_SANITIZER_PRELOAD "")
if(REFRACTOR_SANITIZERS)
  set(_rf_san_flags -fsanitize=${REFRACTOR_SANITIZERS} -fno-omit-frame-pointer)
  include(CheckCXXSourceCompiles)
  set(CMAKE_REQUIRED_FLAGS "-fsanitize=${REFRACTOR_SANITIZERS} -fno-omit-frame-pointer")
  set(CMAKE_REQUIRED_LINK_OPTIONS ${_rf_san_flags})
  check_cxx_source_compiles("int main() { return 0; }" REFRACTOR_SANITIZERS_LINK)
  unset(CMAKE_REQUIRED_FLAGS)
  unset(CMAKE_REQUIRED_LINK_OPTIONS)
  if(NOT REFRACTOR_SANITIZERS_LINK)
    message(FATAL_ERROR "${CMAKE_CXX_COMPILER} can't build with ${_rf_san_flags}")
  endif()
  set(_rf_c_cxx "$<OR:$<COMPILE_LANGUAGE:C>,$<COMPILE_LANGUAGE:CXX>>")
  foreach(_rf_flag ${_rf_san_flags})
    list(APPEND REFRACTOR_SANITIZER_COMPILE_OPTIONS "$<${_rf_c_cxx}:${_rf_flag}>")
  endforeach()
  add_compile_options(${REFRACTOR_SANITIZER_COMPILE_OPTIONS})
  add_link_options(${_rf_san_flags})
  if(",${REFRACTOR_SANITIZERS}," MATCHES ",address,")
    set(REFRACTOR_SANITIZER_WRAPPER_OPTIONS "$<${_rf_c_cxx}:-fsanitize=address>"
      "$<${_rf_c_cxx}:-fno-omit-frame-pointer>")
  endif()
  foreach(_rf_san address:asan undefined:ubsan)
    string(REPLACE ":" ";" _rf_san ${_rf_san})
    list(GET _rf_san 0 _rf_san_name)
    list(GET _rf_san 1 _rf_san_lib)
    if(",${REFRACTOR_SANITIZERS}," MATCHES ",${_rf_san_name},")
      execute_process(COMMAND ${CMAKE_CXX_COMPILER} -print-file-name=lib${_rf_san_lib}.so
        OUTPUT_VARIABLE _rf_san_path OUTPUT_STRIP_TRAILING_WHITESPACE)
      list(APPEND REFRACTOR_SANITIZER_PRELOAD ${_rf_san_path})
    endif()
  endforeach()
  string(REPLACE ";" " " REFRACTOR_SANITIZER_PRELOAD "${REFRACTOR_SANITIZER_PRELOAD}")
endif()
# The test environments, as shell lines configured into test/run_suite.sh
# (the C++ tests check for leaks) and test/pytest_wrap.sh (the python tests
# don't: python doesn't free everything at exit), and as CMake lines into
# test/unit_tests.cmake for its test_all --list_content. Empty without
# sanitizers.
set(REFRACTOR_SANITIZER_CXX_ENV_SH "")
set(REFRACTOR_SANITIZER_PYTHON_ENV_SH "")
set(REFRACTOR_SANITIZER_CXX_ENV_CMAKE "")
if(REFRACTOR_SANITIZERS)
  set(_rf_ubsan "print_stacktrace=1:halt_on_error=1:suppressions=${PROJECT_SOURCE_DIR}/script/ubsan.supp")
  set(_rf_lsan "suppressions=${PROJECT_SOURCE_DIR}/script/lsan.supp")
  set(_rf_head "# Built with -DREFRACTOR_SANITIZERS=${REFRACTOR_SANITIZERS}\nexport UBSAN_OPTIONS=\"${_rf_ubsan}\"\nexport LSAN_OPTIONS=\"${_rf_lsan}\"\n")
  set(REFRACTOR_SANITIZER_CXX_ENV_SH
    "${_rf_head}export ASAN_OPTIONS=\"fast_unwind_on_malloc=0\"\n")
  set(REFRACTOR_SANITIZER_PYTHON_ENV_SH
    "${_rf_head}export ASAN_OPTIONS=\"detect_leaks=0\"\nexport LD_PRELOAD=\"${REFRACTOR_SANITIZER_PRELOAD}\"\n")
  set(REFRACTOR_SANITIZER_CXX_ENV_CMAKE
    "set(ENV{UBSAN_OPTIONS} \"${_rf_ubsan}\")\nset(ENV{LSAN_OPTIONS} \"${_rf_lsan}\")\nset(ENV{ASAN_OPTIONS} \"fast_unwind_on_malloc=0\")\n")
endif()

# The time limit of a C++ test suite (test/unit_tests.cmake), past which it
# is stopped and fails. The slowest suites take a few minutes in Debug, but
# up to 40 times that with the sanitizers (first_order_rt_lambertian: 156 s
# in Debug, 6229 s under ASan and UBSan, 2026-12-06), so their builds get
# four times the limit.
if(REFRACTOR_SANITIZERS)
  set(REFRACTOR_UNIT_TEST_TIMEOUT 14400)
else()
  set(REFRACTOR_UNIT_TEST_TIMEOUT 3600)
endif()

# Test coverage: -DREFRACTOR_COVERAGE=ON builds the code built here (C, C++
# and lib/'s Fortran, not the RT libraries thirdparty/ builds) with -O0 -g
# --coverage, after the build type's flags so -O0 wins. As for the
# sanitizers, add_compile_options, not CMAKE_*_FLAGS. The report
# (script/coverage.sh) comes with FT1.
option(REFRACTOR_COVERAGE "Build for test coverage (-O0 --coverage)" OFF)
if(REFRACTOR_COVERAGE)
  add_compile_options(-O0 -g --coverage)
  add_link_options(--coverage)
endif()

# When we are using debug mode, turn on the blitz range checking, but not
# with the undefined sanitizer: gcc is far too slow with both (the skeleton
# took over half an hour on one file).
if(",${REFRACTOR_SANITIZERS}," MATCHES ",(undefined|vptr),")
  message(STATUS "No Blitz bounds checks (-DBZ_DEBUG) with the undefined sanitizer: gcc is too slow with both")
else()
  set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -DBZ_DEBUG")
endif()

# Blitz wants pthreads
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -pthread")


# use, i.e. don't skip the full RPATH for the build tree
SET(CMAKE_SKIP_BUILD_RPATH  FALSE)

# By default install into the build directory
if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
    set(CMAKE_INSTALL_PREFIX "${CMAKE_BINARY_DIR}/install" CACHE PATH "..." FORCE)
    message(STATUS "Setting install prefix to: " ${CMAKE_INSTALL_PREFIX})
    message(STATUS "Specify -DCMAKE_INSTALL_PREFIX to cmake to change")
else()
    message(STATUS "Using install prefix: " ${CMAKE_INSTALL_PREFIX})
endif()

# The conda environment the libraries come from: in a conda package build
# (conda-build and rattler-build set CONDA_BUILD) that is the host
# environment, PREFIX; CONDA_PREFIX is then the build environment, with the
# compilers. Otherwise the active environment, CONDA_PREFIX.
if(DEFINED ENV{CONDA_BUILD} AND DEFINED ENV{PREFIX})
  set(REFRACTOR_CONDA_PREFIX "$ENV{PREFIX}")
elseif(DEFINED ENV{CONDA_PREFIX})
  set(REFRACTOR_CONDA_PREFIX "$ENV{CONDA_PREFIX}")
endif()

SET(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib")
# For some reason on the Mac we don't automatically figure out that CONDA
# should be on the rpath. So add that. This seems like a bug, the reading of
# CMAKE_INSTALL_RPATH_USE_LINK_PATH seems to indicate it should do this 
# automatically. But it doesn't, so go ahead and set this
if(REFRACTOR_CONDA_PREFIX)
  list(APPEND CMAKE_INSTALL_RPATH "${REFRACTOR_CONDA_PREFIX}/lib")
endif()

# add the automatically determined parts of the RPATH
# which point to directories outside the build tree to the install RPATH
SET(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

# Check that required functions exist and define macros to include their use
INCLUDE (CheckFunctionExists)

set(CMAKE_REQUIRED_LIBRARIES ${CMAKE_REQUIRED_LIBRARIES} m)
check_function_exists(feenableexcept HAVE_FEENABLEEXCEPT)
if(HAVE_FEENABLEEXCEPT)
    add_definitions(-DHAVE_FEENABLEEXCEPT)
endif()

# For modules not available in standard cmake modules
list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake/Modules/")

# Expose options that user should supply
set(DEFAULT_ABSCO_DIR "${CMAKE_SOURCE_DIR}/test/unit/data/in/absco")
set(ABSCO_DIR ${DEFAULT_ABSCO_DIR} CACHE PATH "Base path of Absoprtion Coefficient tables are located")
if(ABSCO_DIR STREQUAL DEFAULT_ABSCO_DIR)
    message(WARNING "ABSCO_DIR option not supplied, using internal path with reduced size ABSCO files. Standard unit tests should all pass. Long unit tests using L2_FP_LONG_CHECK will fail without full sized ABSCO files (distributed separately).")
endif()

# The OSS data files (sel, lut, solar and default profile files) the OSS tests
# read, refractor_test_data/OSP/OSS_FM; only used when REFRACTOR_OSS is on
set(OSS_DATA_DIR "" CACHE PATH "Directory of the OSS data files (refractor_test_data/OSP/OSS_FM), for the OSS tests")

# Obtain the CM version of the source code
execute_process(COMMAND python ${PROJECT_SOURCE_DIR}/support/refractor/framework/version_util.py ${PROJECT_SOURCE_DIR}
    OUTPUT_VARIABLE REFRACTOR_CM_VERSION OUTPUT_STRIP_TRAILING_WHITESPACE
)

# Place compiled Fortran modules into a common directory
set_property(GLOBAL PROPERTY Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules)
include_directories(${CMAKE_BINARY_DIR}/modules)

# Create install directory to silence a warning message about having a
# nonexistent directory on the include line
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/modules)
 
# Add thirdparty packages to build
add_subdirectory(thirdparty)

# Blitz's bzconfig.h includes blitz/llvm/bzconfig.h under clang, which
# conda-forge's libblitz doesn't install (its build only made the gnu one).
# The gnu configuration describes clang as well, so a header in the build
# directory forwards to it. Only for this build: the installed
# RefractorConfig.cmake doesn't name it.
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang" AND BLITZ_INCLUDE_DIR
   AND NOT EXISTS "${BLITZ_INCLUDE_DIR}/blitz/llvm/bzconfig.h"
   AND EXISTS "${BLITZ_INCLUDE_DIR}/blitz/gnu/bzconfig.h")
  set(_rf_blitz_shim "${CMAKE_BINARY_DIR}/blitz_clang_shim")
  file(WRITE "${_rf_blitz_shim}/blitz/llvm/bzconfig.h"
    "// Written by CMake: conda-forge's libblitz has no clang configuration\n#include <blitz/gnu/bzconfig.h>\n")
  include_directories(SYSTEM "${_rf_blitz_shim}")
  message(STATUS "Blitz has no blitz/llvm/bzconfig.h: clang uses its gnu one (${_rf_blitz_shim})")
endif()

# Set up the refractor library
add_subdirectory(lib)

# Add thirdparty dependencies to refractor library
add_dependencies(refractor thirdparty)

# Add the binary tree to the search path for include files so that we will find version.h
# Also include paths set from lib/ dir
include_directories(${PROJECT_BINARY_DIR} ${FP_INCLUDES})
include_directories(SYSTEM ${THIRDPARTY_INCLUDES})

# Include Lua configs and input rules
add_subdirectory(input)

# Add Python binding rules
option(BUILD_PYTHON_BINDING "Build Python SWIG bindings" ON)
option(PIP_DEVELOP_MODE "Install Python in editable mode" OFF)
if(BUILD_PYTHON_BINDING) 
    add_subdirectory(bindings/python)
endif()

# Install support utils
install(DIRECTORY "support/utils/" DESTINATION bin
    USE_SOURCE_PERMISSIONS)

# Install cmake modules
install(DIRECTORY "cmake/Modules" DESTINATION cmake)

# Build documentation for project
add_subdirectory(doc)

# Add unit and full tests
add_subdirectory(test)

# Configure and install enviroment setup script
# Install to base of installation prefix
# Put here at the end so any variables created by subdirectories
# can be included.
configure_file (
    "${PROJECT_SOURCE_DIR}/script/setup_fp_env.sh.in"
    "${PROJECT_BINARY_DIR}/setup_fp_env.sh"
)

install(FILES "${PROJECT_BINARY_DIR}/setup_fp_env.sh" DESTINATION "${CMAKE_INSTALL_PREFIX}")

# Set up cmake project config file install and include locations 
set(INSTALL_CMAKE_DIR "${CMAKE_INSTALL_PREFIX}/cmake")
set(INSTALL_INCLUDE_DIR "${CMAKE_INSTALL_PREFIX}/include")
set(INSTALL_SHARE_DIR "${CMAKE_INSTALL_PREFIX}/share")

# Add refractor (and python if building) targets to the build-tree export set
if(BUILD_PYTHON_BINDING) 
    export(TARGETS refractor swig_wrap FILE "${PROJECT_BINARY_DIR}/RefractorTargets.cmake")
else()
    export(TARGETS refractor FILE "${PROJECT_BINARY_DIR}/RefractorTargets.cmake")
endif()
export(PACKAGE Refractor)

# Create the RefractorConfig.cmake and RefractorConfigVersion.cmake files
file(RELATIVE_PATH REL_INCLUDE_DIR "${INSTALL_CMAKE_DIR}" "${INSTALL_INCLUDE_DIR}")
file(RELATIVE_PATH REL_SHARE_DIR "${INSTALL_CMAKE_DIR}" "${INSTALL_SHARE_DIR}")
# ... for the build tree
set(CONF_INCLUDE_DIRS "${PROJECT_SOURCE_DIR}" "${PROJECT_BINARY_DIR}")
configure_file(cmake/Config/RefractorConfig.cmake.in "${PROJECT_BINARY_DIR}/RefractorConfig.cmake" @ONLY)
# ... for the install tree
set(CONF_INCLUDE_DIRS "\${REFRACTOR_CMAKE_DIR}/${REL_INCLUDE_DIR}/refractor"
  "\${REFRACTOR_CMAKE_DIR}/${REL_SHARE_DIR}/refractor/swig"
   ${THIRDPARTY_INCLUDES})
configure_file(cmake/Config/RefractorConfig.cmake.in "${PROJECT_BINARY_DIR}${CMAKE_FILES_DIRECTORY}/RefractorConfig.cmake" @ONLY)
# ... for both
configure_file(cmake/Config/RefractorConfigVersion.cmake.in  "${PROJECT_BINARY_DIR}/RefractorConfigVersion.cmake" @ONLY)

# Install RefractorConfig.cmake and RefractorConfigVersion.cmake
install(FILES
  "${PROJECT_BINARY_DIR}${CMAKE_FILES_DIRECTORY}/RefractorConfig.cmake"
  "${PROJECT_BINARY_DIR}/RefractorConfigVersion.cmake"
  DESTINATION "${INSTALL_CMAKE_DIR}")
# Install the export set for use with the install-tree
install(EXPORT RefractorTargets DESTINATION  "${INSTALL_CMAKE_DIR}")

# Install "binaries" from bin/
install(DIRECTORY ${PROJECT_SOURCE_DIR}/bin/ DESTINATION bin
    USE_SOURCE_PERMISSIONS
    FILES_MATCHING PATTERN "*.py")

# "ninja format" formats framework's C++ in the source tree, "ninja
# format-check" fails if a file isn't formatted. They need the clang-format of
# env/linux.
add_custom_target(format
  COMMAND ${PROJECT_SOURCE_DIR}/script/format.sh ${PROJECT_SOURCE_DIR}
  VERBATIM USES_TERMINAL)
add_custom_target(format-check
  COMMAND ${PROJECT_SOURCE_DIR}/script/format.sh --check ${PROJECT_SOURCE_DIR}
  VERBATIM USES_TERMINAL)
# clang-tidy on all of lib/, in a build directory of env/linux
add_custom_target(lint
  COMMAND ${PROJECT_SOURCE_DIR}/script/lint.sh
  WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
  VERBATIM USES_TERMINAL)
