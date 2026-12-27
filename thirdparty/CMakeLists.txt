cmake_minimum_required(VERSION 3.27)
enable_language(Fortran)

include(ExternalProject)

# Make the imported targets found below visible in all of the project, not only
# in this directory
set(CMAKE_FIND_PACKAGE_TARGETS_GLOBAL ON)

# What framework's own code links but code built against framework doesn't
# need: the RT libraries, the Fortran runtime, AER OSS. The rest is named where
# the refractor library is made (lib/CMakeLists.txt).
add_library(refractor_thirdparty INTERFACE)
# Lua support: empty without it
add_library(refractor_lua INTERFACE)

find_program(CMAKE_LIBTOOL NAMES glibtool libtool)
find_program(CMAKE_INSTALL NAMES ginstall install)

# Use these directory for where files get installed
if(NOT THIRDPARTY_INSTALL_PREFIX)
    set(THIRDPARTY_INSTALL_PREFIX ${CMAKE_INSTALL_PREFIX})
endif()

set(THIRDPARTY_BIN_DIR ${THIRDPARTY_INSTALL_PREFIX}/bin)
set(THIRDPARTY_LIB_DIR ${THIRDPARTY_INSTALL_PREFIX}/lib)
set(THIRDPARTY_INCLUDE_DIR ${THIRDPARTY_INSTALL_PREFIX}/include)
# The RT libraries' Fortran modules, when they aren't built here
target_include_directories(refractor_thirdparty SYSTEM INTERFACE ${THIRDPARTY_INCLUDE_DIR})

# Create install directory to silence a warning message about having a
# nonexistent directory on the include line
file(MAKE_DIRECTORY ${THIRDPARTY_INCLUDE_DIR})

# Set up where to put Fortran modules
get_property(THIRDPARTY_MODULE_DIR GLOBAL PROPERTY Fortran_MODULE_DIRECTORY)

# Need to check against empty string since the variable is always defined
if("${THIRDPARTY_MODULE_DIR}" STREQUAL "")
    set(THIRDPARTY_MODULE_DIR ${CMAKE_BINARY_DIR}/modules)
endif()

# Build type and Fortran flags for the RT libraries built from source here
# (LIDORT, VLIDORT, 2stream). They are optimized even in a Debug build, since
# the RT code is most of the run time of the tests; set THIRDPARTY_DEBUG to
# build them with the debug flags when debugging the RT code itself. In a
# Debug build the top level CMakeLists.txt replaces CMAKE_Fortran_FLAGS with
# DEBUG_FFLAGS, so the optimized build takes the cached value, which has the
# normal flags.
option(THIRDPARTY_DEBUG "Build LIDORT, VLIDORT and 2stream with debug flags" OFF)
if(THIRDPARTY_DEBUG)
    set(THIRDPARTY_BUILD_TYPE Debug)
    if(DEBUG_FFLAGS)
        set(THIRDPARTY_Fortran_FLAGS "${DEBUG_FFLAGS} -Wno-compare-reals")
    else()
        set(THIRDPARTY_Fortran_FLAGS "$CACHE{CMAKE_Fortran_FLAGS}")
    endif()
elseif(CMAKE_BUILD_TYPE STREQUAL "Debug")
    set(THIRDPARTY_BUILD_TYPE Release)
    set(THIRDPARTY_Fortran_FLAGS "$CACHE{CMAKE_Fortran_FLAGS}")
else()
    set(THIRDPARTY_BUILD_TYPE ${CMAKE_BUILD_TYPE})
    set(THIRDPARTY_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}")
endif()

# If using gfortran include the quadmath and gfortran libraries if found
# Not all distributions seem to seperate these out 
if(${CMAKE_Fortran_COMPILER_ID} STREQUAL "GNU")
    find_library(LIB_QUADMATH NAMES quadmath libquadmath)
    if(NOT ${LIB_QUADMATH} MATCHES "-NOTFOUND")
        message(STATUS "Linking with libquadmath: ${LIB_QUADMATH}")
        target_link_libraries(refractor_thirdparty INTERFACE ${LIB_QUADMATH})
    endif()

    find_library(LIB_GFORTRAN NAMES gfortran libgfortran)
    if(NOT ${LIB_GFORTRAN} MATCHES "-NOTFOUND")
        message(STATUS "Linking with libgfortran: ${LIB_GFORTRAN}")
        target_link_libraries(refractor_thirdparty INTERFACE ${LIB_GFORTRAN})
    endif()
endif()

##########################################################
# Find required third party libraries we won't be building

# Set up GSL
# Use hint GSL_ROOT_DIR to specify directory containing GSL
find_package(GSL REQUIRED)

if(GSL_VERSION VERSION_LESS 2.2.1)
    message(FATAL_ERROR "GSL version >= 2.2.1 required, found ${GSL_VERSION}")
endif()

# Set up HDF5 using the C and C++ bindings
find_package(HDF5 REQUIRED COMPONENTS C CXX)

# Blitz wants pthreads. The flag, not only the library: -pthread also defines
# _REENTRANT.
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)

# Set up Boost

# We want to use the Conda version if it is available, and the user hasn't
# otherwise specified a different version (REFRACTOR_CONDA_PREFIX: the host
# environment in a conda package build)
if(NOT BOOST_ROOT AND REFRACTOR_CONDA_PREFIX)
  set(BOOST_ROOT ${REFRACTOR_CONDA_PREFIX})
endif()
# CMake >= 3.27 (CMP0144 NEW) only honors the mixed-case Boost_ROOT hint
# variable, not the legacy upper-case BOOST_ROOT set above. Mirror it so
# Boost is found the same way on old and new CMake.
if(BOOST_ROOT AND NOT Boost_ROOT)
  set(Boost_ROOT ${BOOST_ROOT})
endif()
if(POLICY CMP0144)
  cmake_policy(SET CMP0144 NEW)
endif()
# Boost >= 1.70 ships its own CMake package config; use that instead of
# CMake's bundled (and now removed-in-a-future-version) FindBoost module.
if(POLICY CMP0167)
  cmake_policy(SET CMP0167 NEW)
endif()
find_package(Boost 1.72 REQUIRED COMPONENTS date_time iostreams filesystem system serialization timer)

# boost timer depends on librt, which for some reason don't get added
# by the find package. Look for this, and if we find it add it in.
#find_library(LIB_RT NAMES rt librt HINT ${CONDA_BUILD_SYSROOT}/lib64)
find_library(LIB_RT NAMES rt librt)
if(NOT ${LIB_RT} MATCHES "-NOTFOUND")
  message(STATUS "Linking with librt: ${LIB_RT}")
  target_link_libraries(refractor_thirdparty INTERFACE ${LIB_RT})
endif()

# Set up Eigen
find_package(Eigen3 REQUIRED CONFIG)

# AER OSS (the muses-oss conda package's liboss), only when asked for: the
# supplement's environments have the package for refractor-muses, and a build
# there that found it would compile and test code its users don't call
# (env/Makefile VARIANT=oss turns it on)
option(REFRACTOR_OSS "Build the AER OSS forward model classes (needs liboss)" OFF)
if(REFRACTOR_OSS)
    find_package(OSS REQUIRED)
else()
    set(OSS_FOUND FALSE)
endif()
if(OSS_FOUND)
    message(STATUS "AER OSS FM will be built.")
    target_include_directories(refractor_thirdparty SYSTEM INTERFACE ${OSS_INCLUDE_DIRS})
    target_link_libraries(refractor_thirdparty INTERFACE ${OSS_LIBRARIES})
else()
    message(STATUS "Note: NOT building OSS specific modules")
endif()
# Expose whether we found OSS so we can optionally build our OSS FM
set(OSS_FOUND ${OSS_FOUND} PARENT_SCOPE)

################################################
# Configure packages we will possibly build here
if(NOT BUILD_BLITZ)
    find_package(Blitz)
endif()
if(NOT TARGET Blitz::Blitz)
    message(STATUS "Building blitz from source")
    include(blitz/blitz.cmake)
    list(APPEND THIRDPARTY_TARGETS blitz)
    add_library(Blitz::Blitz UNKNOWN IMPORTED GLOBAL)
    set_target_properties(Blitz::Blitz PROPERTIES
        IMPORTED_LOCATION ${THIRDPARTY_LIB_DIR}/libblitz${CMAKE_SHARED_LIBRARY_SUFFIX}
        INTERFACE_INCLUDE_DIRECTORIES ${THIRDPARTY_INCLUDE_DIR})
    add_dependencies(Blitz::Blitz blitz)
endif()

# A Lua found here is used only if Lua support is on (luabind found or
# built, below): otherwise the system's Lua headers, found outside the
# environment, would be on every compile line.
find_package(Lua 5.2)
if(LUA_FOUND AND (NOT BUILD_LUA))
    set(_rf_found_lua TRUE)
elseif(BUILD_LUA)
    message(STATUS "Building Lua from source")
    include(lua/lua.cmake)
    set(LUA_LIBRARIES ${THIRDPARTY_LIB_DIR}/liblua${CMAKE_SHARED_LIBRARY_SUFFIX} CACHE PATH "Built lua libraries" FORCE)
    list(APPEND THIRDPARTY_TARGETS lua)
    target_link_libraries(refractor_lua INTERFACE ${THIRDPARTY_LIB_DIR}/liblua${CMAKE_SHARED_LIBRARY_SUFFIX})

    # Override the value put into the CACHE by find_package
    set(LUA_INCLUDE_DIR ${THIRDPARTY_INCLUDE_DIR} CACHE PATH "Location of Lua includes" FORCE)
else()
    message(STATUS "Lua NOT found and NOT configured to be built")
endif()

find_package(Luabind)
if(_rf_found_lua AND (LUABIND_FOUND OR BUILD_LUABIND))
    target_include_directories(refractor_lua SYSTEM INTERFACE ${LUA_INCLUDE_DIR})
    target_link_libraries(refractor_lua INTERFACE ${LUA_LIBRARIES})
endif()
if(LUABIND_FOUND AND (NOT BUILD_LUABIND))
    target_include_directories(refractor_lua SYSTEM INTERFACE ${LUABIND_INCLUDE_DIRS})
    target_link_libraries(refractor_lua INTERFACE ${LUABIND_LIBRARIES})
    target_compile_definitions(refractor_lua INTERFACE HAVE_LUA)

    set(HAVE_LUA TRUE PARENT_SCOPE)
elseif(BUILD_LUABIND)
    message(STATUS "Building Luabind from source")
    message(STATUS "Lua support enabled")
    include(luabind/luabind.cmake)
    if(BUILD_LUA OR (NOT LUA_FOUND))
        add_dependencies(luabind lua)
    endif()
    list(APPEND THIRDPARTY_TARGETS luabind)
    target_include_directories(refractor_lua SYSTEM INTERFACE ${THIRDPARTY_INCLUDE_DIR})
    target_link_libraries(refractor_lua INTERFACE ${THIRDPARTY_LIB_DIR}/libluabind${CMAKE_SHARED_LIBRARY_SUFFIX})
    target_compile_definitions(refractor_lua INTERFACE HAVE_LUA)

    set(HAVE_LUA TRUE PARENT_SCOPE)
else()
    message(STATUS "Luabind NOT found and NOT configured to be built")
    message(STATUS "Lua support NOT enabled")
endif()

find_package(Twostream)
if(TWOSTREAM_FOUND AND (NOT BUILD_TWOSTREAM))
    target_link_libraries(refractor_thirdparty INTERFACE ${TWOSTREAM_LIBRARIES})
else()
    message(STATUS "Building 2stream from source")
    include(2stream/2stream.cmake)
    list(APPEND THIRDPARTY_TARGETS twostream)
    target_link_libraries(refractor_thirdparty INTERFACE ${THIRDPARTY_LIB_DIR}/libtwostream${CMAKE_SHARED_LIBRARY_SUFFIX})
endif()

# Duplicates the setting of these properties as done in lidort-*/CMakeLists.txt
# because that cmake file is treated as an external project and not exposed to
# the main cmake enviroment. We want to have these parameter defined at the 
# top level as well, but allow the LIDORT cmake files to still remain independent
#
# Configure overridable LIDORT parameters file
if(NOT DEFINED LIDORT_MAXLAYER OR "${LIDORT_MAXLAYER}" STREQUAL "")
    set(LIDORT_MAXLAYER 70 CACHE STRING "Maximum number of LIDORT layers" FORCE)
endif()

if(NOT DEFINED LIDORT_MAXATMOSWFS OR "${LIDORT_MAXATMOSWFS}" STREQUAL "")
    set(LIDORT_MAXATMOSWFS 7 CACHE STRING "Maximum number of LIDORT atmospheric weighting functions" FORCE)
endif()

# Geometry dimensions, see lidort-3.8/CMakeLists.txt
if(NOT DEFINED LIDORT_MAXBEAMS OR "${LIDORT_MAXBEAMS}" STREQUAL "")
    set(LIDORT_MAXBEAMS 4 CACHE STRING "Maximum number of LIDORT solar zenith angles" FORCE)
endif()

if(NOT DEFINED LIDORT_MAX_USER_STREAMS OR "${LIDORT_MAX_USER_STREAMS}" STREQUAL "")
    set(LIDORT_MAX_USER_STREAMS 4 CACHE STRING "Maximum number of LIDORT viewing zenith angles (and doublet geometries)" FORCE)
endif()

if(NOT DEFINED LIDORT_MAX_USER_RELAZMS OR "${LIDORT_MAX_USER_RELAZMS}" STREQUAL "")
    set(LIDORT_MAX_USER_RELAZMS 3 CACHE STRING "Maximum number of LIDORT relative azimuth angles" FORCE)
endif()

# Expose these variables to the main cmake
set(LIDORT_MAXLAYER ${LIDORT_MAXLAYER} PARENT_SCOPE)
set(LIDORT_MAXATMOSWFS ${LIDORT_MAXATMOSWFS} PARENT_SCOPE)
set(LIDORT_MAXBEAMS ${LIDORT_MAXBEAMS} PARENT_SCOPE)
set(LIDORT_MAX_USER_STREAMS ${LIDORT_MAX_USER_STREAMS} PARENT_SCOPE)
set(LIDORT_MAX_USER_RELAZMS ${LIDORT_MAX_USER_RELAZMS} PARENT_SCOPE)

# The refractor LIDORT interface Fortran (types, masters and their I/O) is
# compiled against the LIDORT parameter module, which ninja does not track as
# a dependency. When a dimension changes in an existing build tree, drop those
# objects so they are rebuilt with the new layout (see the VLIDORT note below).
set(LIDORT_DIMS_STAMP "${LIDORT_MAXLAYER} ${LIDORT_MAXATMOSWFS} ${LIDORT_MAXBEAMS} ${LIDORT_MAX_USER_STREAMS} ${LIDORT_MAX_USER_RELAZMS}")
set(LIDORT_DIMS_FILE "${CMAKE_BINARY_DIR}/lidort_dims.stamp")
set(LIDORT_DIMS_OLD "")
if(EXISTS "${LIDORT_DIMS_FILE}")
    file(READ "${LIDORT_DIMS_FILE}" LIDORT_DIMS_OLD)
endif()
if(NOT "${LIDORT_DIMS_OLD}" STREQUAL "${LIDORT_DIMS_STAMP}")
    file(GLOB_RECURSE LIDORT_STALE_OBJECTS "${CMAKE_BINARY_DIR}/lib/CMakeFiles/refractor.dir/lidort_*.F90.o")
    if(LIDORT_STALE_OBJECTS)
        message(STATUS "LIDORT dimensions changed, rebuilding the LIDORT interface code")
        file(REMOVE ${LIDORT_STALE_OBJECTS})
    endif()
    file(WRITE "${LIDORT_DIMS_FILE}" "${LIDORT_DIMS_STAMP}")
endif()

find_package(Lidort)
if(LIDORT_FOUND AND (NOT BUILD_LIDORT))
    target_link_libraries(refractor_thirdparty INTERFACE ${LIDORT_LIBRARIES})
    message(STATUS "Using installed LIDORT, the LIDORT_MAX* dimension options do not apply to it")
else()
    message(STATUS "Building lidort from source")
    include(lidort-3.8/lidort.cmake)
    list(APPEND THIRDPARTY_TARGETS lidort)
    target_link_libraries(refractor_thirdparty INTERFACE ${THIRDPARTY_LIB_DIR}/liblidort${CMAKE_SHARED_LIBRARY_SUFFIX})
endif()

# Duplicates the setting of these properties as done in vlidort-*/CMakeLists.txt
# because that cmake file is treated as an external project and not exposed to
# the main cmake enviroment. We want to have these parameter defined at the 
# top level as well, but allow the VLIDORT cmake files to still remain independent
#
# Configure overridable VLIDORT parameters file
if(NOT DEFINED VLIDORT_MAXLAYER OR "${VLIDORT_MAXLAYER}" STREQUAL "")
    set(VLIDORT_MAXLAYER 70 CACHE STRING "Maximum number of VLIDORT layers" FORCE)
endif()

if(NOT DEFINED VLIDORT_MAXATMOSWFS OR "${VLIDORT_MAXATMOSWFS}" STREQUAL "")
    set(VLIDORT_MAXATMOSWFS 7 CACHE STRING "Maximum number of VLIDORT atmospheric weighting functions" FORCE)
endif()

# Geometry dimensions, see vlidort-2.8/CMakeLists.txt
if(NOT DEFINED VLIDORT_MAX_SZANGLES OR "${VLIDORT_MAX_SZANGLES}" STREQUAL "")
    set(VLIDORT_MAX_SZANGLES 8 CACHE STRING "Maximum number of VLIDORT solar zenith angles" FORCE)
endif()

if(NOT DEFINED VLIDORT_MAX_USER_VZANGLES OR "${VLIDORT_MAX_USER_VZANGLES}" STREQUAL "")
    set(VLIDORT_MAX_USER_VZANGLES 1 CACHE STRING "Maximum number of VLIDORT viewing zenith angles (and doublet geometries)" FORCE)
endif()

if(NOT DEFINED VLIDORT_MAX_USER_RELAZMS OR "${VLIDORT_MAX_USER_RELAZMS}" STREQUAL "")
    set(VLIDORT_MAX_USER_RELAZMS 1 CACHE STRING "Maximum number of VLIDORT relative azimuth angles" FORCE)
endif()

# Expose these variables to the main cmake
set(VLIDORT_MAXLAYER ${VLIDORT_MAXLAYER} PARENT_SCOPE)
set(VLIDORT_MAXATMOSWFS ${VLIDORT_MAXATMOSWFS} PARENT_SCOPE)
set(VLIDORT_MAX_SZANGLES ${VLIDORT_MAX_SZANGLES} PARENT_SCOPE)
set(VLIDORT_MAX_USER_VZANGLES ${VLIDORT_MAX_USER_VZANGLES} PARENT_SCOPE)
set(VLIDORT_MAX_USER_RELAZMS ${VLIDORT_MAX_USER_RELAZMS} PARENT_SCOPE)

# The refractor VLIDORT interface Fortran (types, masters and their I/O) is
# compiled against the VLIDORT parameter module, which ninja does not track as
# a dependency. When a dimension changes in an existing build tree, drop those
# objects so they are rebuilt with the new layout (a stale object would read
# and write the wrong offsets).
set(VLIDORT_DIMS_STAMP "${VLIDORT_MAXLAYER} ${VLIDORT_MAXATMOSWFS} ${VLIDORT_MAX_SZANGLES} ${VLIDORT_MAX_USER_VZANGLES} ${VLIDORT_MAX_USER_RELAZMS}")
set(VLIDORT_DIMS_FILE "${CMAKE_BINARY_DIR}/vlidort_dims.stamp")
set(VLIDORT_DIMS_OLD "")
if(EXISTS "${VLIDORT_DIMS_FILE}")
    file(READ "${VLIDORT_DIMS_FILE}" VLIDORT_DIMS_OLD)
endif()
if(NOT "${VLIDORT_DIMS_OLD}" STREQUAL "${VLIDORT_DIMS_STAMP}")
    file(GLOB_RECURSE VLIDORT_STALE_OBJECTS "${CMAKE_BINARY_DIR}/lib/CMakeFiles/refractor.dir/*vlidort_*.F90.o")
    if(VLIDORT_STALE_OBJECTS)
        message(STATUS "VLIDORT dimensions changed, rebuilding the VLIDORT interface code")
        file(REMOVE ${VLIDORT_STALE_OBJECTS})
    endif()
    file(WRITE "${VLIDORT_DIMS_FILE}" "${VLIDORT_DIMS_STAMP}")
endif()

find_package(Vlidort)
if(VLIDORT_FOUND AND (NOT BUILD_VLIDORT))
    target_link_libraries(refractor_thirdparty INTERFACE ${VLIDORT_LIBRARIES})
    message(STATUS "Using installed VLIDORT, the VLIDORT_MAX_* dimension options do not apply to it")
else()
    message(STATUS "Building vlidort from source")
    include(vlidort-2.8/vlidort.cmake)
    list(APPEND THIRDPARTY_TARGETS vlidort)
    target_link_libraries(refractor_thirdparty INTERFACE ${THIRDPARTY_LIB_DIR}/libvlidort${CMAKE_SHARED_LIBRARY_SUFFIX})
endif()

# Custom target that makes it easier to compile all third party independently
add_custom_target(thirdparty DEPENDS ${THIRDPARTY_TARGETS})

# Expose third party variables to parent scope
set(THIRDPARTY_INSTALL_PREFIX ${THIRDPARTY_INSTALL_PREFIX} PARENT_SCOPE)
set(THIRDPARTY_BIN_DIR ${THIRDPARTY_BIN_DIR} PARENT_SCOPE)
set(THIRDPARTY_LIB_DIR ${THIRDPARTY_LIB_DIR} PARENT_SCOPE)
set(THIRDPARTY_INCLUDE_DIR ${THIRDPARTY_INCLUDE_DIR} PARENT_SCOPE)
