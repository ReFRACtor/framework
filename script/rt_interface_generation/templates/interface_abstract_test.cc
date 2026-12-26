#include "unit_test_support.h"
#include "{{ types_h }}"
#include "{{ masters_h }}"
#include <type_traits>

using namespace FullPhysics;

/* Written by {{ generated_by }}: do not edit */

BOOST_FIXTURE_TEST_SUITE({{ suite_name }}, GlobalFixture)

// The derived classes free Fortran memory in their destructors, so
// deleting one through its base has to reach them.
// Origin: plan F1 step 2a, handoff question 35
BOOST_AUTO_TEST_CASE(virtual_destructor)
{
{%- for name in class_names %}
  BOOST_CHECK(std::has_virtual_destructor<{{ name }}>::value);
{%- endfor %}
}

BOOST_AUTO_TEST_SUITE_END()
