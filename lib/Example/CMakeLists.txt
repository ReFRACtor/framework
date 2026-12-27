target_sources(refractor PRIVATE
    example_level_1b.cc
    example_met_file.cc
    example_observation_id.cc
)

target_sources(refractor_test_objects PRIVATE
    example_level_1b_test.cc
    example_met_file_test.cc
)

refractor_swig_files()
