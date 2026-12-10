# Python tests that test SWIG itself (plan F0 step 8)

Made 2026-12-10 by reading `python/test` (a sub-agent's list, spot-checked by the lead). F4 and F5 compare the
nanobind results with the SWIG-era junit files in this directory; the tests below are expected to change or go
away there, and each such change still goes in the expected differences file with its reason
(`script/compare_pytest.py --expected`).

## Tests of SWIG itself (won't carry over): 37

- `swig_vector_test.py` (20 functions, most parametrized over the `vector_*` classes): the std_vector.i wrappers:
  `test_every_vector_has_a_spec`, `test_every_template_of_the_i_files_is_exported`,
  `test_templates_of_the_i_files_are_in_the_swig_modules`, `test_empty`, `test_from_list`,
  `test_index_and_negative_index`, `test_iteration`, `test_slice_and_delete`,
  `test_slice_starting_beyond_the_end_is_empty`, `test_erase_leaves_the_pushed_arrays_alone`,
  `test_pop_clear_copy`, `test_push_back_set_item_insert`, `test_vector_spectrum_push_back`,
  `test_resize_assign_front_back_swap`, `test_primitive_conversions`, `test_primitive_ranges_are_not_converted`,
  `test_wrong_element_type_is_rejected`, `test_push_back_of_a_derived_instance_aborts` (SWIG's
  `Assertion 'own' failed`), `test_default_element_of_spectral_vectors_crashes`,
  `test_every_vector_has_a_cpp_path_or_is_listed`.
- `swig_smoke_test.py` (8): `test_every_class_accounted_for`, `test_no_stale_exceptions`, `test_counts`,
  `test_abstract_classes`, `test_every_attribute_is_read` (the `%python_attribute` table),
  `test_protected_attribute_total_aod_aborts` (`'self' is not a director`), `test_absorber_absco_derived_attributes`,
  `test_pressure_imp_base_cache_exported`.
- `swig_director_test.py` (4): `test_director_count`, `test_every_kept_director_accounted`,
  `test_pickling_director_is_registered`, `test_vector_observer_exported`.
- `pca_eigensolver_test.py` (3): `test_bad_element`, `test_bad_iterator`, `test_incorrect_dimensions` (the
  `iter_to_vector_of_arrays` typemap messages, verbatim).
- `downstream_contract_test.py` (2): `test_cache_valid_of_a_plain_cache_invalidated_observer_aborts`,
  `test_protected_apply_raman_effect_on_a_non_python_object_aborts` (both the SWIG director abort).

## Tests with a SWIG-specific part (the rest is behavior to keep): 49

- `swig_vector_test.py` (6): `test_cpp_vector_int_in_and_out`, `test_cpp_vector_string_in_and_out`,
  `test_cpp_vector_array_ad_3_in_and_out`, `test_cpp_vector_double_with_unit_in`,
  `test_cpp_vectors_of_shared_ptr_in_as_list_and_as_vector_object`, `test_cpp_vector_generic_object_returned`:
  they build `rf.vector_*` objects; the list and tuple round trips are behavior.
- `swig_smoke_test.py` (4): `test_construct`, `test_str`, `test_pickle`, `test_attributes`: behavior, but
  parametrized from the `.i` files' tables.
- `swig_director_test.py` (8): `test_override_called_from_cpp`, `test_exception_raised_through_cpp`,
  `test_kept_alive_by_cpp`, `test_pickle_python_subclass`, `test_muses_bases` (scenarios from the director table),
  `test_override_under_property_name_bug_34`, `test_ils_grating_half_width_as_number`,
  `test_gas_absorption_rejected_by_absorber_absco` (the `_v_*` dispatch names).
- `swig_interface_test.py` (3): `test_second_class`, `test_header_only_class`, `test_class_using_another`.
- `swig_array_test.py` (10): `test_returned_array_properties`, `test_wrong_rank_is_a_type_error`,
  `test_wrong_dtype_into_double_is_converted`, `test_wrong_dtype_is_rejected_when_numpy_cannot_convert`,
  `test_wrong_dtype_into_int_truncates_and_wraps`, `test_wrong_dtype_into_bool_is_nonzero`,
  `test_array_ad_as_numpy_object_array`, `test_array_ad_rank_4_has_no_numpy_object_array`,
  `test_auto_derivative_array_has_no_numpy_typemap`, `test_list_of_arrays_in_and_out`: today's typemap behavior.
- `factory_creator_forward_model_test.py::test_spectrum_effect_list_empty_channel` (`__module__` starts with
  `refractor.framework_swig`); `factory_param_test.py::test_object_vector`, `factory_test.py::test_object_vector`,
  `factory_creator_util_test.py::test_as_vector_string` (`rf.vector_*`, SWIG's messages).
- `none_argument_test.py` (4): `test_none_for_a_value_is_a_type_error` (its `rf.vector_int().append(None)` case),
  `test_none_argument_crashes`, `test_spectrum_none_crashes`, `test_connor_solver_solve_none_array_crashes` (pin
  SWIG's None-to-null `shared_ptr`, bug 33).
- `observation_director_test.py::test_director`; `observer_test.py::test_stokes_vector_notification_matches_stokes`
  and `test_stokes_vector_notification_registration` (import `refractor.framework_swig.*` modules).
- `downstream_contract_test.py` (7): `test_every_rf_name_exists` (`vector_*` names),
  `test_linear_interpolate_auto_derivative_subclass_and_reduce`,
  `test_raman_subclass_calls_protected_apply_raman_effect_and_init` (`rf.vector_*`),
  `test_sub_state_identifier_under_its_plain_name_on_a_python_subclass`,
  `test_state_mapping_plain_name_override_is_called`, `test_absco_subclass_with_v_property_overrides`,
  `test_v_overrides_are_what_the_property_returns_and_cpp_calls` (the `_v_*` convention).

Judged behavioral, left out: `swig_cast_test.py`, `swig_pickle_test.py`, `swig_shelve_test.py`,
`swig_interface_test.py::test_passing_numpy_array`, `swig_vector_test.py::test_cpp_director_example_vector_list_roundtrip`,
the Blitz abort tests, and the two lifetime tests in `swig_array_test.py` (their bugs are in the C++).
