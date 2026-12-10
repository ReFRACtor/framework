# Enable ctest
enable_testing()

if(HAVE_LUA)
    # Direct source code to include Lua support
    add_definitions(-DHAVE_LUA)
endif()

# Find some binaries needed by the tests, create a wrapper using these paths
find_program(MAKE_BIN make)
find_program(RUBY_BIN ruby)
find_program(H5LS_BIN h5ls)
get_filename_component(HDF5_BIN ${H5LS_BIN} DIRECTORY)

set(CTEST_WRAP ${CMAKE_CURRENT_BINARY_DIR}/ctest_wrap.sh)
configure_file (
    ctest_wrap.sh.in
    ${CTEST_WRAP}
)

# Create test case fixtures default properties file from CMake variables
configure_file (
    unit/global_fixture_default.cc.in 
    "${CMAKE_CURRENT_BINARY_DIR}/global_fixture_default.cc"
)

set(FP_TEST_FILES ${FP_TEST_FILES} "${CMAKE_CURRENT_BINARY_DIR}/global_fixture_default.cc")

# Define the LIDORT and VLIDORT compilation option variables into macros so they can be used by other
# pieces of the code. These are defined and loaded in the thirdparty cmake file
add_definitions(-DLIDORT_MAXLAYER=${LIDORT_MAXLAYER} -DLIDORT_MAXATMOSWFS=${LIDORT_MAXATMOSWFS}
                -DLIDORT_MAXBEAMS=${LIDORT_MAXBEAMS} -DLIDORT_MAX_USER_STREAMS=${LIDORT_MAX_USER_STREAMS}
                -DLIDORT_MAX_USER_RELAZMS=${LIDORT_MAX_USER_RELAZMS})
add_definitions(-DVLIDORT_MAXLAYER=${VLIDORT_MAXLAYER} -DVLIDORT_MAXATMOSWFS=${VLIDORT_MAXATMOSWFS}
                -DVLIDORT_MAX_SZANGLES=${VLIDORT_MAX_SZANGLES} -DVLIDORT_MAX_USER_VZANGLES=${VLIDORT_MAX_USER_VZANGLES}
                -DVLIDORT_MAX_USER_RELAZMS=${VLIDORT_MAX_USER_RELAZMS})

# Under some conditions we need to explicitly link to libstdc++ for a successfull test_all build
find_library(LIB_STDCPP NAMES stdc++)
if(NOT ${LIB_STDCPP} MATCHES "-NOTFOUND")
    message(STATUS "Linking with libstdc++: ${LIB_STDCPP}")
    list(APPEND FP_LIBRARIES ${LIB_STDCPP})
else()
    message(WARNING "Could not find libstdc++")
endif()

#####
# conda's LDFLAGS put -Wl,-rpath,<env>/lib on every link, ahead of CMake's
# rpath, so test_all would load the *installed* librefractor.so instead of
# the build directory's. Take it out for test_all (the only program linked
# in this directory), so the build tree comes first; INSTALL_RPATH below
# still has the prefix for the RT and other libraries.
if(CMAKE_EXE_LINKER_FLAGS)
    string(REPLACE "-Wl,-rpath,${CMAKE_INSTALL_PREFIX}/lib" "" CMAKE_EXE_LINKER_FLAGS
           "${CMAKE_EXE_LINKER_FLAGS}")
endif()

#####
# Create unit test binary, do not include it in the make all target
add_executable(test_all EXCLUDE_FROM_ALL ${FP_TEST_FILES} unit/test_all.cc)
target_link_libraries(test_all refractor ${FP_LIBRARIES} ${THIRDPARTY_LIBRARIES})
target_include_directories(test_all PRIVATE ${SWIG_INCLUDE_DIR})
target_compile_options(test_all PRIVATE $<$<COMPILE_LANGUAGE:CXX>:${REFRACTOR_WARNINGS}>)
set_target_properties(test_all PROPERTIES INSTALL_RPATH "${PROJECT_BINARY_DIR}/lib;${CMAKE_INSTALL_PREFIX}/lib")
if(DEFINED ENV{CONDA_PREFIX})
  set_property(TARGET test_all APPEND PROPERTY INSTALL_RPATH "$ENV{CONDA_PREFIX}/lib")
endif(DEFINED ENV{CONDA_PREFIX})
set_target_properties(test_all PROPERTIES BUILD_WITH_INSTALL_RPATH TRUE)
#####
# Define unit tests. The unit/<suite> tests are made when ctest starts, from
# test_all --list_content (unit_tests.cmake, in this directory's
# TEST_INCLUDE_FILES), each run by run_suite.sh. unit_tests.cmake also adds
# unit_library_build_id, the check that test_all loads the librefractor.so
# just built (check_build_id.sh).
configure_file(run_suite.sh.in ${CMAKE_CURRENT_BINARY_DIR}/run_suite.sh @ONLY)
configure_file(unit_tests.cmake.in ${CMAKE_CURRENT_BINARY_DIR}/unit_tests.cmake @ONLY)
set_property(DIRECTORY APPEND PROPERTY TEST_INCLUDE_FILES
  ${CMAKE_CURRENT_BINARY_DIR}/unit_tests.cmake)

# Every lib/**/*_test.cc is compiled into test_all or listed in
# unit/tests_not_built.txt (check_test_files.cmake). The list of the test
# sources built, and the conditions of tests_not_built.txt that are on here:
string(REPLACE ";" "\n" _test_files_built "${FP_TEST_FILES}")
file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/test_files_built.txt "${_test_files_built}\n")
file(STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/unit/tests_not_built.txt _not_built_lines)
set(_test_conditions_on "")
foreach(_line IN LISTS _not_built_lines)
  if(_line MATCHES "^[^# ]+ +([A-Za-z0-9_]+) ")
    set(_cond ${CMAKE_MATCH_1})
    if(NOT _cond STREQUAL "never" AND ${_cond})
      list(APPEND _test_conditions_on ${_cond})
    endif()
  endif()
endforeach()
if(_test_conditions_on)
  list(REMOVE_DUPLICATES _test_conditions_on)
endif()
string(REPLACE ";" "," _test_conditions_on "${_test_conditions_on}")
add_test(NAME unit_test_files_built
  COMMAND ${CMAKE_COMMAND} -DSOURCE_DIR=${PROJECT_SOURCE_DIR}
    -DBUILT_LIST=${CMAKE_CURRENT_BINARY_DIR}/test_files_built.txt
    "-DCONDITIONS_ON=${_test_conditions_on}"
    -P ${CMAKE_CURRENT_SOURCE_DIR}/check_test_files.cmake)

# The build variant (env/Makefile VARIANT=multiview sets it), which selects the
# expected-skips file; empty for the default build
set(REFRACTOR_TEST_VARIANT "" CACHE STRING "Build variant for the expected skips file (multiview or empty)")
# After the unit tests: the test cases that skipped are the expected ones
# (script/test_suites.py skips; not run when RUN_TESTS limits the tests)
configure_file(skip_check.sh.in ${CMAKE_CURRENT_BINARY_DIR}/skip_check.sh @ONLY)
set(SKIP_CHECK /bin/bash ${CMAKE_CURRENT_BINARY_DIR}/skip_check.sh)

# Target to run only unit tests (^unit[/_]: the suites and unit_library_build_id,
# unit_test_files_built)
add_custom_target(unit_test COMMAND ${CTEST_WRAP} -R "^unit[/_]" COMMAND ${SKIP_CHECK} VERBATIM
    DEPENDS test_all)

# Target to run all tests
add_custom_target(all_test COMMAND ${CTEST_WRAP} COMMAND ${SKIP_CHECK}
    DEPENDS test_all python_install)

#####
# Set up full tests
set(FULL_TEST_RUN_DIR ${CMAKE_CURRENT_BINARY_DIR}/full)
file(MAKE_DIRECTORY ${FULL_TEST_RUN_DIR})

# Get lists of full tests
include(${CMAKE_CURRENT_SOURCE_DIR}/full/test_regular_list.cmake)

foreach(test_name ${FULL_TEST_REGULAR_LIST})
    add_test(NAME full/regular/${test_name}
        COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/full/${test_name}/run_test
        WORKING_DIRECTORY ${FULL_TEST_RUN_DIR})
endforeach()

# Target to run only regular full tests
add_custom_target(full_test_regular COMMAND ${CTEST_WRAP} -R ^full/regular)

# Add full test target that depends on regular and Python tests if Python bindings are built
add_custom_target(full_test DEPENDS full_test_regular)

#####
# Python related tests

if(BUILD_PYTHON_BINDING)
    # This target does an install so that Python modules are available to tests
    add_custom_target(python_install
        COMMAND ${CMAKE_COMMAND} --build ${PROJECT_BINARY_DIR} --target install
        DEPENDS python)

    set(PYTEST_WRAP ${CMAKE_CURRENT_BINARY_DIR}/pytest_wrap.sh)
    configure_file(pytest_wrap.sh.in ${PYTEST_WRAP})

    set(PYTEST_TEST_RUN_DIR ${CMAKE_CURRENT_BINARY_DIR}/pytest)
    file(MAKE_DIRECTORY ${PYTEST_TEST_RUN_DIR})

    add_test(NAME python_pytest 
        COMMAND ${PYTEST_WRAP} ${PROJECT_SOURCE_DIR}/python/test
        WORKING_DIRECTORY ${PYTEST_TEST_RUN_DIR})
    # The whole python suite takes 5 to 30 minutes; past this it is stopped
    # (a hang must not run for hours unseen)
    set_tests_properties(python_pytest PROPERTIES TIMEOUT 14400)

    add_custom_target(python_test
        COMMAND ${CTEST_WRAP} -R python_pytest
        DEPENDS python_install)

endif()
