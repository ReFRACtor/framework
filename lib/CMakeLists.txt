# The refractor library, and the objects of its unit tests, which live beside
# the code (test/CMakeLists.txt makes the test programs from them). Each
# directory below adds its own sources to the two targets.
add_library(refractor SHARED)
add_library(refractor::refractor ALIAS refractor)
add_library(refractor_test_objects OBJECT EXCLUDE_FROM_ALL)

# refractor_swig_files([EXCLUDE <file>...])
# Add this directory's .i files (all that are below it) to the modules
# bindings/python wraps, the global property REFRACTOR_SWIG_INTERFACE_FILES,
# and the directory to those SWIG looks in, REFRACTOR_SWIG_INCLUDE_DIRS.
function(refractor_swig_files)
    cmake_parse_arguments(PARSE_ARGV 0 arg "" "" "EXCLUDE")
    file(GLOB_RECURSE files ${CMAKE_CURRENT_SOURCE_DIR}/*.i)
    list(TRANSFORM arg_EXCLUDE PREPEND ${CMAKE_CURRENT_SOURCE_DIR}/)
    list(REMOVE_ITEM files ${arg_EXCLUDE})
    set_property(GLOBAL APPEND PROPERTY REFRACTOR_SWIG_INTERFACE_FILES ${files})
    set_property(GLOBAL APPEND PROPERTY REFRACTOR_SWIG_INCLUDE_DIRS ${CMAKE_CURRENT_SOURCE_DIR})
endfunction()

set(refractor_dirs RadiativeTransfer Implementation Interface Lua Support StateMapping Example Heritage)
foreach(sub_dir IN LISTS refractor_dirs)
    add_subdirectory(${sub_dir})
    # Headers include each other by bare name, from any directory
    target_include_directories(refractor PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/${sub_dir}>)
endforeach()

# The rules shared with other projects. Its CMakeLists.txt files, which are
# shared too, hand their lists up in variables.
set(SWIG_INTERFACE_FILES "")
set(SWIG_INCLUDE_FILES "")
set(SWIG_INCLUDE_DIR "")
add_subdirectory(swig_rules)
set_property(GLOBAL APPEND PROPERTY REFRACTOR_SWIG_INTERFACE_FILES ${SWIG_INTERFACE_FILES})
set_property(GLOBAL APPEND PROPERTY REFRACTOR_SWIG_INCLUDE_DIRS ${CMAKE_CURRENT_SOURCE_DIR} ${SWIG_INCLUDE_DIR})
target_sources(refractor PRIVATE ${SWIG_EXTRA_SOURCE_FILES})
foreach(dir IN LISTS SWIG_INCLUDE_DIR)
    target_include_directories(refractor PUBLIC $<BUILD_INTERFACE:${dir}>)
endforeach()

# Code outside framework includes the installed headers as "refractor/x.h"
target_include_directories(refractor PUBLIC $<INSTALL_INTERFACE:include>)

# What the headers use, so what code built against them needs too
target_compile_features(refractor PUBLIC cxx_std_23)
target_link_libraries(refractor PUBLIC
    Blitz::Blitz
    Boost::headers
    Boost::date_time
    Boost::iostreams
    Boost::filesystem
    Boost::system
    Boost::serialization
    Boost::timer
    Eigen3::Eigen
    GSL::gsl
    HDF5::HDF5
    Threads::Threads)
# Blitz stops the compile of a strict (-std=c++23) source without it
target_compile_options(refractor PUBLIC $<$<COMPILE_LANGUAGE:C,CXX>:-pthread>)

# Where the linker finds the libraries librefractor.so itself links (the RT
# libraries, the Fortran runtime), when it links a program with the installed
# one. Conda's linker doesn't look at librefractor.so's own RPATH.
if(NOT APPLE)
    target_link_options(refractor INTERFACE
        $<INSTALL_INTERFACE:-Wl,-rpath-link,$<INSTALL_PREFIX>/lib>)
endif()

# What only the library itself needs
target_link_libraries(refractor PRIVATE
    refractor_build_options
    refractor_sanitizers
    refractor_thirdparty
    refractor_lua
    ${CMAKE_DL_LIBS}) # dladdr, for the stack trace
target_compile_options(refractor PRIVATE $<$<COMPILE_LANGUAGE:CXX>:${REFRACTOR_WARNINGS}>)
add_dependencies(refractor thirdparty)

# Exception::stacktrace() uses std::stacktrace when it links (with -lstdc++exp
# for gcc, and --exclude-libs so that static library's symbols stay out of
# librefractor's exports: geocal's library has them too, and both can be in one
# Python), else Boost.Stacktrace (addresses and exported names).
# -DREFRACTOR_STD_STACKTRACE=OFF forces the fallback.
option(REFRACTOR_STD_STACKTRACE "Use std::stacktrace for Exception::stacktrace() when it works" ON)
if(REFRACTOR_STD_STACKTRACE)
    include(CheckCXXSourceCompiles)
    set(stacktrace_source
        "#include <stacktrace>\n#include <string>\nint main() { return std::to_string(std::stacktrace::current()).empty(); }\n")
    set(CMAKE_REQUIRED_LINK_OPTIONS "")
    check_cxx_source_compiles("${stacktrace_source}" STACKTRACE_LINKS_ALONE)
    if(NOT STACKTRACE_LINKS_ALONE)
        set(CMAKE_REQUIRED_LIBRARIES stdc++exp)
        set(CMAKE_REQUIRED_LINK_OPTIONS -Wl,--exclude-libs,libstdc++exp.a)
        check_cxx_source_compiles("${stacktrace_source}" STACKTRACE_LINKS_STDCXXEXP)
        if(STACKTRACE_LINKS_STDCXXEXP)
            target_link_libraries(refractor PRIVATE stdc++exp)
            target_link_options(refractor PRIVATE ${CMAKE_REQUIRED_LINK_OPTIONS})
        endif()
    endif()
    unset(CMAKE_REQUIRED_LIBRARIES)
    unset(CMAKE_REQUIRED_LINK_OPTIONS)
    if(STACKTRACE_LINKS_ALONE OR STACKTRACE_LINKS_STDCXXEXP)
        target_compile_definitions(refractor PRIVATE FP_HAVE_STD_STACKTRACE)
    endif()
endif()

# librefractor.so.2: code linked with one major release doesn't load another's
string(REGEX MATCH "^[0-9]+" _soversion "${REFRACTOR_MAJOR_VERSION}")
set_target_properties(refractor PROPERTIES
    VERSION ${REFRACTOR_MAJOR_VERSION}
    SOVERSION ${_soversion})

#####
# Install
install(TARGETS refractor
    EXPORT RefractorTargets
    RUNTIME DESTINATION bin
    LIBRARY DESTINATION lib)

# The headers and .i files, all in one directory each. Not a FILE_SET: that
# would put include/refractor on the include path of code built against the
# library, which is to include "refractor/x.h".
if(REFRACTOR_INSTALL_SDK)
    # The OSS classes are only in a build with REFRACTOR_OSS
    set(_oss_headers "")
    if(NOT OSS_FOUND)
        set(_oss_headers PATTERN "oss_*.h" EXCLUDE)
    endif()
    foreach(sub_dir IN LISTS refractor_dirs)
        # Lua's need Luabind, which only a build with Lua has
        if(sub_dir STREQUAL "Lua" AND NOT HAVE_LUA)
            continue()
        endif()
        # The trailing / installs what is in the directory, not the directory.
        # The headers left out are for the unit tests only.
        install(DIRECTORY ${sub_dir}/ DESTINATION include/refractor COMPONENT sdk
            FILES_MATCHING
                PATTERN "*.h"
                PATTERN "*_fixture.h" EXCLUDE
                PATTERN "unit_test*.h" EXCLUDE
                PATTERN "*_test_support.h" EXCLUDE
                PATTERN "*_test_double.h" EXCLUDE
                PATTERN "expected_failure_support.h" EXCLUDE
                PATTERN "serialize_all_instances.h" EXCLUDE
                PATTERN "thermal_jacobian_check.h" EXCLUDE
                PATTERN "ascii_table_file.h" EXCLUDE
                PATTERN "golden_archive.h" EXCLUDE
                ${_oss_headers}
                PATTERN "spectrum_doxygen.h" EXCLUDE
                PATTERN "l_rad_fortran" EXCLUDE
                PATTERN "pca_fortran" EXCLUDE)
        install(DIRECTORY ${sub_dir}/ DESTINATION share/refractor/swig COMPONENT sdk
            FILES_MATCHING PATTERN "*.i"
                PATTERN "l_rad_fortran" EXCLUDE
                PATTERN "pca_fortran" EXCLUDE)
    endforeach()
    # Those that only compile inside a SWIG wrapper, after Python.h, go with
    # the .i files that include them
    set(wrapper_headers ${SWIG_EXTRA_HEADER_FILES})
    list(FILTER wrapper_headers INCLUDE REGEX
        "/(python_ref_ptr_cleanup|swig_to_python|swig_type_mapper)\\.h$")
    list(REMOVE_ITEM SWIG_EXTRA_HEADER_FILES ${wrapper_headers})
    install(FILES ${SWIG_EXTRA_HEADER_FILES} DESTINATION include/refractor COMPONENT sdk)
    install(FILES fp_common.i fp_shared_ptr.i ${SWIG_INCLUDE_FILES} ${wrapper_headers}
        DESTINATION share/refractor/swig COMPONENT sdk)
endif()
