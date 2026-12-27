if(HAVE_LUA)
    # Direct source code to include Lua support
    add_definitions(-DHAVE_LUA)
endif()

# Initialize variables used in subdirectories
set(FP_SOURCE_FILES "")
set(FP_TEST_FILES "")
set(SWIG_INTERFACE_FILES "")
set(SWIG_INCLUDE_DIR "")

# Install all common include files
#
# The top level lib folder has some header and interface files we need to install
file(GLOB LIB_INCLUDE_FILES ${CMAKE_CURRENT_SOURCE_DIR}/*.h)
file(GLOB SWIG_INCLUDE_FILES_ADD ${CMAKE_CURRENT_SOURCE_DIR}/*.i)
list(APPEND SWIG_INCLUDE_FILES ${SWIG_INCLUDE_FILES_ADD})
install(FILES ${LIB_INCLUDE_FILES} DESTINATION include/refractor)

foreach(sub_dir RadiativeTransfer Implementation Interface Lua Support StateMapping Example Heritage)
    list(APPEND FP_INCLUDES ${CMAKE_CURRENT_SOURCE_DIR}/${sub_dir})
    add_subdirectory(${sub_dir})

    # Install all include files except excluded patterns such as unit test files
    #
    # The trailing / on the sub_dir makes all files get coppied to the same destination path
    # instead of having the directory (ie Interface/) copied to the destination path
    install(DIRECTORY ${sub_dir}/ DESTINATION include/refractor
        FILES_MATCHING 
            PATTERN "*.h" 
            PATTERN "*.hpp" 
            PATTERN "*_fixture.h" EXCLUDE
            PATTERN "unit_test*.h" EXCLUDE
            PATTERN "*_test_support.h" EXCLUDE
            PATTERN "*_test_double.h" EXCLUDE
            PATTERN "expected_failure_support.h" EXCLUDE
            PATTERN "ascii_table_file.h" EXCLUDE
            PATTERN "l_rad_fortran" EXCLUDE
            PATTERN "spectrum_doxygen.h" EXCLUDE)
    install(DIRECTORY ${sub_dir}/ DESTINATION share/refractor/swig
        FILES_MATCHING 
            PATTERN "*.i")
endforeach(sub_dir)

include_directories(SYSTEM ${THIRDPARTY_INCLUDES})
include_directories(${FP_INCLUDES})

# Set up the swig_rules
add_subdirectory(swig_rules)
include_directories(${SWIG_INCLUDE_DIR})

install(FILES  ${SWIG_EXTRA_HEADER_FILES} DESTINATION include/refractor)
add_library(refractor SHARED ${FP_SOURCE_FILES} ${SWIG_EXTRA_SOURCE_FILES})
target_link_libraries(refractor ${THIRDPARTY_LIBRARIES})
target_compile_options(refractor PRIVATE $<$<COMPILE_LANGUAGE:CXX>:${REFRACTOR_WARNINGS}>)
target_compile_definitions(refractor PRIVATE SWIG_MAPPER_NAMESPACE=FullPhysics)
target_compile_definitions(refractor PRIVATE SWIG_HAVE_BOOST_SERIALIZATION)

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
    set(stacktrace_link "")
    set(CMAKE_REQUIRED_LINK_OPTIONS "")
    check_cxx_source_compiles("${stacktrace_source}" STACKTRACE_LINKS_ALONE)
    if(NOT STACKTRACE_LINKS_ALONE)
        set(CMAKE_REQUIRED_LIBRARIES stdc++exp)
        set(CMAKE_REQUIRED_LINK_OPTIONS -Wl,--exclude-libs,libstdc++exp.a)
        check_cxx_source_compiles("${stacktrace_source}" STACKTRACE_LINKS_STDCXXEXP)
        if(STACKTRACE_LINKS_STDCXXEXP)
            set(stacktrace_link stdc++exp)
            target_link_options(refractor PRIVATE ${CMAKE_REQUIRED_LINK_OPTIONS})
        endif()
    endif()
    unset(CMAKE_REQUIRED_LIBRARIES)
    unset(CMAKE_REQUIRED_LINK_OPTIONS)
    if(STACKTRACE_LINKS_ALONE OR STACKTRACE_LINKS_STDCXXEXP)
        target_compile_definitions(refractor PRIVATE FP_HAVE_STD_STACKTRACE)
    endif()
    target_link_libraries(refractor ${stacktrace_link})
endif()
# dladdr, in both versions of the stack trace
target_link_libraries(refractor ${CMAKE_DL_LIBS})


# Expose to the parent scope
set(FP_INCLUDES ${FP_INCLUDES} PARENT_SCOPE)
set(FP_TEST_FILES ${FP_TEST_FILES} PARENT_SCOPE)
set(SWIG_INTERFACE_FILES ${SWIG_INTERFACE_FILES} PARENT_SCOPE)
set(SWIG_INCLUDE_DIR ${SWIG_INCLUDE_DIR} PARENT_SCOPE)
set(SWIG_INCLUDE_FILES ${SWIG_INCLUDE_FILES} PARENT_SCOPE)

# Install SWIG files
install(FILES ${SWIG_INCLUDE_FILES} DESTINATION share/refractor/swig)

# Create installation rules
install(TARGETS refractor
    EXPORT RefractorTargets
    RUNTIME DESTINATION bin
    LIBRARY DESTINATION lib)
