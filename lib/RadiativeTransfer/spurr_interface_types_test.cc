#include "unit_test_support.h"
#include "spurr_interface_types.h"
#include "spurr_interface_masters.h"
#include <type_traits>

using namespace FullPhysics;

/* Written by script/rt_interface_generation/create_spurr_ms_abstract_interface.py from templates/interface_abstract_test.cc: do not edit */

BOOST_FIXTURE_TEST_SUITE(spurr_interface_types, GlobalFixture)

// The derived classes free Fortran memory in their destructors, so
// deleting one through its base has to reach them.
// Origin: plan F1 step 2a, handoff question 35
BOOST_AUTO_TEST_CASE(virtual_destructor)
{
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Type_Structure>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Pars_Base>::value);
  BOOST_CHECK(
      std::has_virtual_destructor<Spurr_Brdf_Lin_Sup_Inputs_Base>::value);
  BOOST_CHECK(
      std::has_virtual_destructor<Spurr_Brdf_Lin_Sup_Outputs_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Brdf_Sup_Inputs_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Brdf_Sup_Outputs_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<
              Spurr_Brdf_Input_Exception_Handling_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<
              Spurr_Brdf_Output_Exception_Handling_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Sleave_Sup_Inputs_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Fixed_Lincontrol_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Fixed_Linoptical_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Fixed_Lininputs_Base>::value);
  BOOST_CHECK(
      std::has_virtual_destructor<Spurr_Modified_Lincontrol_Base>::value);
  BOOST_CHECK(
      std::has_virtual_destructor<Spurr_Modified_Lininputs_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Linatmos_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Linsurf_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Linoutputs_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Lin_Sup_Brdf_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Lin_Sup_Sleave_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Lin_Sup_Ss_Surf_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Lin_Sup_Ss_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Lin_Sup_Inout_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Main_Outputs_Base>::value);
  BOOST_CHECK(
      std::has_virtual_destructor<Spurr_Wladjusted_Outputs_Base>::value);
  BOOST_CHECK(
      std::has_virtual_destructor<Spurr_Exception_Handling_Base>::value);
  BOOST_CHECK(
      std::has_virtual_destructor<Spurr_Input_Exception_Handling_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Outputs_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Sup_Brdf_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Sup_Sleave_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Sup_Ss_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Sup_Inout_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Fixed_Boolean_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Fixed_Control_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Fixed_Sunrays_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Fixed_Uservalues_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Fixed_Chapman_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Fixed_Optical_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Fixed_Write_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Fixed_Inputs_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Modified_Boolean_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Modified_Control_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Modified_Sunrays_Base>::value);
  BOOST_CHECK(
      std::has_virtual_destructor<Spurr_Modified_Uservalues_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Modified_Chapman_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Modified_Optical_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Modified_Inputs_Base>::value);
  BOOST_CHECK(
      std::has_virtual_destructor<Spurr_Brdf_Lin_Sup_Masters_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Brdf_Sup_Masters_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Inputs_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Masters_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_L_Inputs_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Lcs_Masters_Base>::value);
  BOOST_CHECK(std::has_virtual_destructor<Spurr_Lps_Masters_Base>::value);
  BOOST_CHECK(
      std::has_virtual_destructor<Spurr_Brdf_Sup_Accessories_Base>::value);
}

BOOST_AUTO_TEST_SUITE_END()
