# Code kept for history or compatibility, see README

# Files in the current directory to include in the library
set(DIR_SOURCES
    composite_initial_guess.cc
    connor_cost_function.cc
    connor_error_analysis.cc
    connor_iteration_log.cc
    connor_solver.cc
    cost_function.cc
    example_level_1b_info.cc
    initial_guess.cc
    initial_guess_value.cc
    level_1b_info.cc
    log_timing.cc
    merra_aerosol.cc
    output_hdf_iteration.cc
)

set(TEST_SOURCES
    composite_initial_guess_test.cc
    connor_cost_function_test.cc
    connor_error_analysis_test.cc
    connor_iteration_log_test.cc
    connor_solver_test.cc
    example_level_1b_info_test.cc
    initial_guess_value_test.cc
    log_timing_test.cc
    merra_aerosol_test.cc
    output_hdf_iteration_test.cc
    serialize_all_instances_heritage.cc
    solver_finished_fixture.cc
)

# Full path already included
file(GLOB_RECURSE SWIG_SOURCES *.i)
list(APPEND SWIG_INTERFACE_FILES ${SWIG_SOURCES})

# Add current source directory to source file names
foreach(source_name ${DIR_SOURCES})
    set(FP_SOURCE_FILES ${FP_SOURCE_FILES} ${CMAKE_CURRENT_SOURCE_DIR}/${source_name})
endforeach(source_name)

foreach(source_name ${TEST_SOURCES})
    set(FP_TEST_FILES ${FP_TEST_FILES} ${CMAKE_CURRENT_SOURCE_DIR}/${source_name})
endforeach(source_name)

# Expose the list of source files to the parent cmake file
set(FP_SOURCE_FILES ${FP_SOURCE_FILES} PARENT_SCOPE)
set(FP_TEST_FILES ${FP_TEST_FILES} PARENT_SCOPE)
set(SWIG_INTERFACE_FILES ${SWIG_INTERFACE_FILES} PARENT_SCOPE)
