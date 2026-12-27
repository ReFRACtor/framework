# Find the Blitz++ library: BLITZ_FOUND and the target Blitz::Blitz. Also
# installed beside RefractorConfig.cmake, for code built against framework.
#
# Looked for in BLITZ_DIR (a CMake or environment variable), then where CMake
# looks for everything (CMAKE_PREFIX_PATH, ...). Framework's own build sets
# REFRACTOR_CONDA_PREFIX, the conda environment, used when BLITZ_DIR isn't
# given.
if(NOT BLITZ_DIR AND REFRACTOR_CONDA_PREFIX)
  set(BLITZ_DIR ${REFRACTOR_CONDA_PREFIX})
endif()

find_path(BLITZ_INCLUDE_DIR blitz/array.h
  HINTS $ENV{BLITZ_DIR} ${BLITZ_DIR}
  PATH_SUFFIXES include)
find_library(BLITZ_LIBRARY
  NAMES blitz
  HINTS $ENV{BLITZ_DIR} ${BLITZ_DIR}
  PATH_SUFFIXES lib64 lib)
mark_as_advanced(BLITZ_INCLUDE_DIR BLITZ_LIBRARY)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(Blitz DEFAULT_MSG BLITZ_LIBRARY BLITZ_INCLUDE_DIR)

if(BLITZ_FOUND AND NOT TARGET Blitz::Blitz)
  add_library(Blitz::Blitz UNKNOWN IMPORTED)
  set_target_properties(Blitz::Blitz PROPERTIES
    IMPORTED_LOCATION "${BLITZ_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${BLITZ_INCLUDE_DIR}")

  # Blitz's bzconfig.h includes blitz/llvm/bzconfig.h under clang, which
  # conda-forge's libblitz doesn't install (its build only made the gnu one).
  # The gnu configuration describes clang as well, so a header in the build
  # directory forwards to it.
  if(CMAKE_CXX_COMPILER_ID MATCHES "Clang"
     AND NOT EXISTS "${BLITZ_INCLUDE_DIR}/blitz/llvm/bzconfig.h"
     AND EXISTS "${BLITZ_INCLUDE_DIR}/blitz/gnu/bzconfig.h")
    set(_blitz_shim "${CMAKE_BINARY_DIR}/blitz_clang_shim")
    file(CONFIGURE OUTPUT "${_blitz_shim}/blitz/llvm/bzconfig.h" CONTENT
      "// Written by CMake: this libblitz has no clang configuration\n#include <blitz/gnu/bzconfig.h>\n")
    set_property(TARGET Blitz::Blitz APPEND PROPERTY
      INTERFACE_INCLUDE_DIRECTORIES "${_blitz_shim}")
    message(STATUS "Blitz has no blitz/llvm/bzconfig.h: clang uses its gnu one (${_blitz_shim})")
  endif()
endif()
