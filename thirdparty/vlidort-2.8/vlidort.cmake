# Built in place from the source tree (not copied), and the build step is
# always run, so edits to the Fortran here are picked up by the next build of
# framework. The library's own build knows what is out of date.
ExternalProject_Add(vlidort
    SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/vlidort-2.8
    BUILD_ALWAYS TRUE
    BUILD_BYPRODUCTS ${THIRDPARTY_LIB_DIR}/libvlidort${CMAKE_SHARED_LIBRARY_SUFFIX}
    CONFIGURE_COMMAND ${CMAKE_COMMAND}
        -DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}
        # Search our own module directory before any -I in the flags: an
        # installed copy of this library's .mod files (e.g. a conda package
        # under the prefix) would otherwise be found first, since -J is
        # searched after -I, and the build would use stale parameters.
        -DCMAKE_Fortran_FLAGS=-I${THIRDPARTY_MODULE_DIR}\ ${THIRDPARTY_Fortran_FLAGS}
        -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
        -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
        -DCMAKE_BUILD_TYPE=${THIRDPARTY_BUILD_TYPE}
        -DCMAKE_INSTALL_PREFIX=${THIRDPARTY_INSTALL_PREFIX}
        -DCMAKE_Fortran_MODULE_DIRECTORY=${THIRDPARTY_MODULE_DIR}
        -DVLIDORT_MAXLAYER=${VLIDORT_MAXLAYER}
        -DVLIDORT_MAXATMOSWFS=${VLIDORT_MAXATMOSWFS}
        -DVLIDORT_MAX_SZANGLES=${VLIDORT_MAX_SZANGLES}
        -DVLIDORT_MAX_USER_VZANGLES=${VLIDORT_MAX_USER_VZANGLES}
        -DVLIDORT_MAX_USER_RELAZMS=${VLIDORT_MAX_USER_RELAZMS}
        -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
        <SOURCE_DIR>
)
