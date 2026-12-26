#include "spurr_failure_message.h"
#include "lidort_interface_masters.h"
#include "unit_test_support.h"
#include "vlidort_interface_masters.h"

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(spurr_failure_message_test, GlobalFixture)

namespace {
// The exceptions hold only what the Fortran filled in (handoff question
// 32): no names of status fields, no empty strings of the
// full print
bool only_messages(const std::string& w)
{
  return w.find("ts_") == std::string::npos &&
         w.find("bs_") == std::string::npos &&
         w.find("\"\"") == std::string::npos &&
         w.find("Exception_Handling") == std::string::npos &&
         w.find("Successful") == std::string::npos;
}
}

// A failure of the input check: each message and its action. A master
// with its default inputs has no source and no direction.
BOOST_AUTO_TEST_CASE(input_check)
{
  auto expected = [](const std::string& name) {
    return [name](const Exception& e) {
      std::string w = e.what();
      std::size_t message = w.find(
          "Bad input: DO_SOLAR_SOURCES,DO_THERMAL_EMISSION both not set\n  ");
      return w.find(name + " Error at") != std::string::npos &&
             message != std::string::npos && only_messages(w);
    };
  };
  Lidort_Lps_Masters lidort;
  BOOST_CHECK_EXCEPTION(lidort.run(false), Exception, expected("LIDORT"));
  VLidort_Lps_Masters vlidort;
  BOOST_CHECK_EXCEPTION(vlidort.run(false), Exception, expected("VLIDORT"));
  // The full status is still in the master
  BOOST_CHECK_GT(lidort.lidort_out().status().ts_ncheckmessages(), 0);
}

namespace {
// One volumetric kernel (Ross thin) at one geometry, with the total
// white-sky albedo asked for: the supplement refuses one above 1
template<class M> void brdf_inputs(M& m, double factor)
{
  Spurr_Brdf_Sup_Inputs_Base& in = m.brdf_sup_inputs_base();
  in.bs_do_brdf_surface(true);
  in.bs_do_solar_sources(true);
  in.bs_do_user_streams(true);
  in.bs_do_wsabsa_output(true);
  in.bs_nstreams(4);
  in.bs_nstreams_brdf(50);
  in.bs_nbeams(1);
  in.bs_n_user_streams(1);
  in.bs_n_user_relazms(1);
  blitz::Array<double, 1>(in.bs_beam_szas())(0) = 30;
  blitz::Array<double, 1>(in.bs_user_angles_input())(0) = 20;
  blitz::Array<double, 1>(in.bs_user_relazms())(0) = 10;
  in.bs_n_brdf_kernels(1);
  blitz::Array<int, 1>(in.bs_which_brdf())(0) =
      Lidort_Pars::instance().rossthin_idx();
  blitz::Array<double, 1>(in.bs_brdf_factors())(0) = factor;
}

template<class M> void check_brdf(M& m, const std::string& name)
{
  brdf_inputs(m, 1e-3);
  m.run(false, 7);
  brdf_inputs(m, 1e3);
  BOOST_CHECK_EXCEPTION(m.run(false, 7), Exception, [&](const Exception& e) {
    std::string w = e.what();
    return w.find(name + " BRDF supplement Error at") != std::string::npos &&
           w.find("Total White-sky albedo is > 1") != std::string::npos &&
           only_messages(w);
  });
}
}

// The BRDF supplements refuse an input: run() returned without a word
// before.
// Origin: F0 step 9a, bug 203
BOOST_AUTO_TEST_CASE(brdf_supplement)
{
  Brdf_Sup_Masters brdf;
  check_brdf(brdf, "LIDORT");
  Brdf_Lin_Sup_Masters brdf_lin;
  check_brdf(brdf_lin, "LIDORT");
  VBrdf_Sup_Masters vbrdf;
  vbrdf.vbrdf_sup_in().bs_nstokes(1);
  check_brdf(vbrdf, "VLIDORT");
  VBrdf_Linsup_Masters vbrdf_lin;
  vbrdf_lin.vbrdf_sup_in().bs_nstokes(1);
  check_brdf(vbrdf_lin, "VLIDORT");
}

// A status without error or without messages
BOOST_AUTO_TEST_CASE(no_reason)
{
  Lidort_Exception_Handling status;
  int success = Lidort_Pars::instance().lidort_success();
  BOOST_CHECK_EQUAL(spurr_failure_message(status, success),
                    "No reason given\n");
  status.ts_status_calculation(Lidort_Pars::instance().lidort_serious());
  BOOST_CHECK_EQUAL(spurr_failure_message(status, success),
                    "No reason given\n");
}

BOOST_AUTO_TEST_SUITE_END()
