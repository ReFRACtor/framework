target_sources(refractor PRIVATE
    state_mapping.cc
    state_mapping_at_indexes.cc
    state_mapping_basis_matrix.cc
    state_mapping_composite.cc
    state_mapping_gaussian.cc
    state_mapping_interpolate.cc
    state_mapping_linear.cc
    state_mapping_log.cc
    state_mapping_offset.cc
    state_mapping_scale.cc
)

target_sources(refractor_test_objects PRIVATE
    state_mapping_at_indexes_test.cc
    state_mapping_basis_matrix_test.cc
    state_mapping_interpolate_test.cc
    state_mapping_composite_test.cc
    state_mapping_gaussian_test.cc
    state_mapping_offset_test.cc
    state_mapping_scale_test.cc
    state_mapping_test.cc
)

refractor_swig_files()
