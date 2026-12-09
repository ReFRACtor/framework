set(BLITZ_NAME blitz)

# Location of tar file to build
set(BLITZ_URL ${CMAKE_CURRENT_SOURCE_DIR}/blitz/blitz-7bcf9cf.tar.gz)

# Set up arguments to cmake call
# 1. Use toolchain file to set cmake options that fix compilation issues
# 2. Set the install path to the third party install path
# 3. Build the same Blitz as the libblitz conda package of
#    afids-conda-package: thread safe, and no Boost.Serialization (which
#    changes the headers, and whose serialize functions would clash with
#    ours for Blitz arrays)
# 4. Blitz's cmake_policy(VERSION 3.1) is an error in CMake 4, which
#    CMAKE_POLICY_VERSION_MINIMUM gets past (older CMake ignores it)
set(CMAKE_ARGS -DCMAKE_TOOLCHAIN_FILE=${CMAKE_CURRENT_SOURCE_DIR}/blitz/toolchain_file.cmake -DCMAKE_INSTALL_PREFIX=${CMAKE_INSTALL_PREFIX} -DBZ_THREADSAFE=ON -DENABLE_SERIALISATION=OFF -DCMAKE_POLICY_VERSION_MINIMUM=3.5 )

# If we are building under conda, we are esentially cross compiling and we want to avoid looking in system paths.
# Further, under conda cmake sets CMAKE_INSTALL_LIBDIR to "lib64" when we expect lib
# We set both: -DCMAKE_FIND_USE_CMAKE_SYSTEM_PATH=FALSE -DCMAKE_INSTALL_LIBDIR=lib to work around.
if(DEFINED ENV{CONDA_PREFIX})
    MESSAGE("Detected source build of blitz under conda. Adding workarounds to CMAKE_ARGS.")
    set(CMAKE_ARGS ${CMAKE_ARGS} -DCMAKE_FIND_USE_CMAKE_SYSTEM_PATH=FALSE -DCMAKE_INSTALL_LIBDIR=lib )
endif()

# fix-gcc-warnings.patch is the patch of the libblitz conda package in
# afids-conda-package (libblitz/fix-gcc-warnings.patch), which fixes the
# -Warray-bounds and -Wmaybe-uninitialized warnings from GCC 12 and later.
ExternalProject_Add(${BLITZ_NAME}
    URL ${BLITZ_URL}
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    BUILD_BYPRODUCTS ${THIRDPARTY_LIB_DIR}/libblitz${CMAKE_SHARED_LIBRARY_SUFFIX}
    PATCH_COMMAND patch -p1 -i ${CMAKE_CURRENT_SOURCE_DIR}/blitz/fix-gcc-warnings.patch
    CONFIGURE_COMMAND COMMAND ${CMAKE_COMMAND} ${CMAKE_ARGS} ../blitz
)

# Blitz installs blitz/<vendor>/bzconfig.h only for the compiler it was
# built with, and blitz/bzconfig.h picks one by compiler, so clang (e.g.
# clangd) finds no blitz/llvm/bzconfig.h. The conda package generates the
# llvm header with a second configure run with clang++, whose feature tests
# come out the same as gcc's, so install the gnu header for clang too. On
# macOS clang builds blitz, so the llvm header is already there.
if(NOT APPLE)
    ExternalProject_Add_Step(${BLITZ_NAME} llvm_bzconfig
        COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_INSTALL_PREFIX}/include/blitz/llvm
        COMMAND ${CMAKE_COMMAND} -E copy ${CMAKE_INSTALL_PREFIX}/include/blitz/gnu/bzconfig.h ${CMAKE_INSTALL_PREFIX}/include/blitz/llvm/bzconfig.h
        DEPENDEES install
    )
endif()
