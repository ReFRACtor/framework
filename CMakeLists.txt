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

# How framework's own code is compiled and linked: the library, the tests and
# the SWIG wrapper link this target (privately, so none of it reaches code
# built against the library). The code thirdparty/ builds doesn't.
add_library(refractor_build_options INTERFACE)

# A debug build without conda's DEBUG_CXXFLAGS: CMake starts CMAKE_CXX_FLAGS
# from CXXFLAGS, which in a conda environment have -O2, and adds only -g for
# Debug. Use -Og then, as DEBUG_CXXFLAGS do.
if(CMAKE_CXX_FLAGS MATCHES "(^| )-O[1-3s]( |$)")
  target_compile_options(refractor_build_options INTERFACE
    $<$<AND:$<CONFIG:Debug>,$<COMPILE_LANGUAGE:C,CXX>>:-Og>)
endif()

# libstdc++'s checks of preconditions (operator[] in range, front() of a
# non-empty container, ...), in every build type: measured in Release
# their cost is within the run-to-run noise.
option(REFRACTOR_GLIBCXX_ASSERTIONS "Compile framework's C++ with libstdc++'s precondition checks (_GLIBCXX_ASSERTIONS)" ON)
if(REFRACTOR_GLIBCXX_ASSERTIONS)
  target_compile_definitions(refractor_build_options INTERFACE
    $<$<COMPILE_LANGUAGE:CXX>:_GLIBCXX_ASSERTIONS>)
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
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
  # -Wpedantic's warning about __COUNTER__, which Boost.Test's macros use
  list(APPEND REFRACTOR_WARNINGS -Wno-c2y-extensions)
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
  target_compile_options(refractor_build_options INTERFACE
    $<$<COMPILE_LANGUAGE:Fortran>:-fno-openmp>)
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
# (test/check_build_id.sh).
if(NOT APPLE)
  target_link_options(refractor_build_options INTERFACE -Wl,--build-id)
endif()

# Sanitizers: -DREFRACTOR_SANITIZERS=ON for AddressSanitizer and
# UndefinedBehaviorSanitizer, or a comma separated list (e.g. address).
# Adapted from cxx-python-skeleton's SKELETON_SANITIZERS. Run by hand in its
# own build directory and environment prefix (an ASan librefractor.so
# installed in a shared prefix breaks every other build's python import).
#
# * Only the C and C++ code built here gets the flags, through the target
#   refractor_sanitizers. Never through CMAKE_*_FLAGS:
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
# The library and the tests link refractor_sanitizers, the SWIG wrapper
# refractor_wrapper_sanitizers: compiled with address only (if it is one of
# them), but linked with all the runtimes, which librefractor.so needs. Both
# are empty without sanitizers.
add_library(refractor_sanitizers INTERFACE)
add_library(refractor_wrapper_sanitizers INTERFACE)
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
  target_compile_options(refractor_sanitizers INTERFACE
    "$<$<COMPILE_LANGUAGE:C,CXX>:${_rf_san_flags}>")
  target_link_options(refractor_sanitizers INTERFACE ${_rf_san_flags})
  if(",${REFRACTOR_SANITIZERS}," MATCHES ",address,")
    target_compile_options(refractor_wrapper_sanitizers INTERFACE
      "$<$<COMPILE_LANGUAGE:C,CXX>:-fsanitize=address;-fno-omit-frame-pointer>")
  endif()
  target_link_options(refractor_wrapper_sanitizers INTERFACE ${_rf_san_flags})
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
# sanitizers, not through CMAKE_*_FLAGS. script/coverage.sh makes the report.
option(REFRACTOR_COVERAGE "Build for test coverage (-O0 --coverage)" OFF)
if(REFRACTOR_COVERAGE)
  target_compile_options(refractor_build_options INTERFACE -O0 -g --coverage)
  target_link_options(refractor_build_options INTERFACE --coverage)
endif()

# glibc's checks of buffer sizes in the optimized builds. Conda means every
# compile to have them, but its flag is in CPPFLAGS, which CMake doesn't read.
# Not with the sanitizers, which have their own checks of the same calls.
if(NOT REFRACTOR_SANITIZERS AND NOT REFRACTOR_COVERAGE)
  target_compile_options(refractor_build_options INTERFACE
    "$<$<AND:$<CONFIG:Release,RelWithDebInfo>,$<COMPILE_LANGUAGE:C,CXX>>:-U_FORTIFY_SOURCE;-D_FORTIFY_SOURCE=2>")
endif()

# When we are using debug mode, turn on the blitz range checking, but not
# with the undefined sanitizer: gcc is far too slow with both (the skeleton
# took over half an hour on one file).
if(",${REFRACTOR_SANITIZERS}," MATCHES ",(undefined|vptr),")
  message(STATUS "No Blitz bounds checks (-DBZ_DEBUG) with the undefined sanitizer: gcc is too slow with both")
else()
  set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -DBZ_DEBUG")
endif()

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
    target_compile_definitions(refractor_build_options INTERFACE HAVE_FEENABLEEXCEPT)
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
# (the configured python when one is given; find_package(Python3) comes later)
if(Python3_EXECUTABLE)
    set(_version_python ${Python3_EXECUTABLE})
else()
    set(_version_python python3)
endif()
execute_process(COMMAND ${_version_python} ${PROJECT_SOURCE_DIR}/python/refractor/framework/version_util.py ${PROJECT_SOURCE_DIR}
    OUTPUT_VARIABLE REFRACTOR_CM_VERSION OUTPUT_STRIP_TRAILING_WHITESPACE
    RESULT_VARIABLE _version_result
)
if(NOT _version_result EQUAL 0 OR REFRACTOR_CM_VERSION STREQUAL "")
    set(REFRACTOR_CM_VERSION "unknown")
endif()

# Place compiled Fortran modules into a common directory
set_property(GLOBAL PROPERTY Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules)
target_include_directories(refractor_build_options INTERFACE ${CMAKE_BINARY_DIR}/modules)

# Create install directory to silence a warning message about having a
# nonexistent directory on the include line
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/modules)
 
# Add thirdparty packages to build
add_subdirectory(thirdparty)

# The C++ SDK: the headers, the .i files and the CMake package
# (find_package(Refractor), then link refractor::refractor), the install
# component "sdk"
option(REFRACTOR_INSTALL_SDK "Install the headers and the CMake package" ON)

# Set up the refractor library
add_subdirectory(lib)

# Include Lua configs and input rules
add_subdirectory(input)

# Add Python binding rules
option(BUILD_PYTHON_BINDING "Build Python SWIG bindings" ON)
option(PIP_DEVELOP_MODE "Install Python in editable mode" OFF)
if(BUILD_PYTHON_BINDING) 
    add_subdirectory(bindings/python)
endif()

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
    @ONLY
)

install(FILES "${PROJECT_BINARY_DIR}/setup_fp_env.sh" DESTINATION "${CMAKE_INSTALL_PREFIX}")

# The CMake package: test/sdk_consumer is a project that uses it
if(REFRACTOR_INSTALL_SDK)
    include(CMakePackageConfigHelpers)
    set(REFRACTOR_CMAKE_DIR lib/cmake/Refractor)
    configure_package_config_file(cmake/Config/RefractorConfig.cmake.in
        "${PROJECT_BINARY_DIR}/RefractorConfig.cmake"
        INSTALL_DESTINATION ${REFRACTOR_CMAKE_DIR})
    write_basic_package_version_file("${PROJECT_BINARY_DIR}/RefractorConfigVersion.cmake"
        VERSION ${REFRACTOR_MAJOR_VERSION} COMPATIBILITY SameMajorVersion)
    install(FILES
        "${PROJECT_BINARY_DIR}/RefractorConfig.cmake"
        "${PROJECT_BINARY_DIR}/RefractorConfigVersion.cmake"
        cmake/Modules/FindBlitz.cmake
        $<$<BOOL:${HAVE_LUA}>:${PROJECT_SOURCE_DIR}/cmake/Modules/FindLuabind.cmake>
        DESTINATION ${REFRACTOR_CMAKE_DIR} COMPONENT sdk)
    install(EXPORT RefractorTargets NAMESPACE refractor::
        DESTINATION ${REFRACTOR_CMAKE_DIR} COMPONENT sdk)
endif()

# The licences: framework's, and those of the RT codes this build installs
set(_licenses share/licenses/refractor-framework)
set(_rt_licenses thirdparty/vlidort-2.8/docs)
install(FILES LICENSE.txt DESTINATION ${_licenses})
if(BUILD_LIDORT OR BUILD_VLIDORT OR BUILD_TWOSTREAM)
    install(FILES ${_rt_licenses}/GNU_General_3p0.txt DESTINATION ${_licenses}/thirdparty)
endif()
if(BUILD_LIDORT)
    install(FILES thirdparty/lidort-3.8/docs/LIDORT_3.8.3_License_statement.txt
        DESTINATION ${_licenses}/thirdparty)
endif()
if(BUILD_VLIDORT)
    install(FILES ${_rt_licenses}/VLIDORT_2.8.3_License_statement.txt
        DESTINATION ${_licenses}/thirdparty)
endif()
# Both have the first order code and LAPACK routines in them
if(BUILD_LIDORT OR BUILD_VLIDORT)
    install(FILES
        ${_rt_licenses}/FO_1.5.3_License_statement.txt
        ${_rt_licenses}/LAPACK_Modified_BSD_License.txt
        DESTINATION ${_licenses}/thirdparty)
endif()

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
