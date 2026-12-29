# Code kept for history or compatibility, see README

target_sources(refractor PRIVATE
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
    output.cc
    output_hdf.cc
    output_hdf_iteration.cc
)

target_sources(refractor_test_objects PRIVATE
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
    output_hdf_test.cc
    output_test.cc
    serialize_all_instances_heritage.cc
    solver_finished_fixture.cc
)

refractor_swig_files()
