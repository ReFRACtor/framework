// Writes the residual and Jacobian of the long case
// connor_cost_function/all_pixels with the CO2 of the state multiplied by
// 1 + BH_EPS, to BH_OUT. Two runs with a tiny BH_EPS show which Jacobian
// elements jump when a wavenumber moves to another optical depth bin of
// the low streams interpolation. Built by lsi_bin_jump.sh, which links it
// with the C++ tests' objects.
#include "unit_test_support.h"
#include "serialized_configuration_fixture.h"
#include "connor_cost_function.h"
#include "lsi_rt.h"
#include "standard_forward_model.h"
#include "twostream_rt.h"
#include "lidort_rt.h"
#include "l_rad_rt.h"
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <sstream>
using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(bug_hunt_lsi_bin_jump, LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(run)
{
  const double eps = std::atof(std::getenv("BH_EPS"));
  ConnorCostFunction f(config_state_vector, config_forward_model,
                       config_observation);
  Array<double, 1> x(config_state_vector->state().copy());
  Array<std::string, 1> name(config_state_vector->state_vector_name());
  for(int i = 0; i < x.rows(); ++i) {
    const bool co2 = name(i).find("CO2") != std::string::npos;
    if(co2)
      x(i) *= 1 + eps;
    std::cerr << i << (co2 ? " * " : "   ") << name(i) << " " << x(i) << "\n";
  }
  Array<double, 1> residual, se;
  Array<double, 2> jacobian;
  f.cost_function(x, residual, se, jacobian);
  std::ofstream out(std::getenv("BH_OUT"));
  out << std::setprecision(20) << std::scientific << "# residual\n"
      << residual << "\n# se\n"
      << se << "\n# jacobian\n"
      << jacobian << "\n";
}

// The low streams calculation alone, one wavenumber at a time, for
// BH_ROWS "first last" of the stacked pixels: the derivatives by the
// aerosol, at the wavenumbers of the monochromatic grid.
BOOST_AUTO_TEST_CASE(low_streams, *boost::unit_test::disabled())
{
  const double eps = std::atof(std::getenv("BH_EPS"));
  int first = 0, last = 0;
  std::istringstream(std::getenv("BH_ROWS")) >> first >> last;
  Array<double, 1> x(config_state_vector->state().copy());
  Array<std::string, 1> name(config_state_vector->state_vector_name());
  for(int i = 0; i < x.rows(); ++i)
    if(name(i).find("CO2") != std::string::npos)
      x(i) *= 1 + eps;
  config_state_vector->update_state(x);
  auto fm =
      boost::dynamic_pointer_cast<StandardForwardModel>(config_forward_model);
  auto lsi = boost::dynamic_pointer_cast<LsiRt>(fm->radiative_transfer());
  auto low = boost::dynamic_pointer_cast<RadiativeTransferSingleWn>(
      lsi->low_stream_radiative_transfer());
  // LRadRt adds the polarization to another solver's intensity.
  // BH_UNWRAP=1 writes that solver's alone
  auto inner = low;
  if(auto lr = boost::dynamic_pointer_cast<LRadRt>(low))
    inner = lr->radiative_transfer();
  if(std::getenv("BH_UNWRAP"))
    low = inner;
  // BH_TAYLOR "order small": the limits of the two stream code's series
  // for a beam secant close to an eigenvalue
  if(auto ts = boost::dynamic_pointer_cast<TwostreamRt>(inner)) {
    auto ti = ts->rt_driver()->twostream_interface();
    std::cerr << "two stream, taylor " << ti->taylor_order() << " "
              << ti->taylor_small() << "\n";
    if(const char* t = std::getenv("BH_TAYLOR"); t && *t) {
      int order = 0;
      double small = 0;
      std::istringstream(t) >> order >> small;
      ti->taylor_order(order);
      ti->taylor_small(small);
    }
  } else if(auto li = boost::dynamic_pointer_cast<LidortRt>(inner)) {
    // LIDORT has the order only, its limit is a parameter (1e-4)
    auto& cont = li->rt_driver()->lidort_interface()->lidort_fixin().cont();
    std::cerr << "LIDORT, " << li->number_stream() << " streams, taylor order "
              << cont.ts_taylor_order() << "\n";
    if(const char* t = std::getenv("BH_TAYLOR"); t && *t)
      cont.ts_taylor_order(std::atoi(t));
  } else
    throw Exception("The low streams solver is of another class");
  int band = 0;
  while(first >= fm->spectral_domain(band).data().rows()) {
    const int n = fm->spectral_domain(band++).data().rows();
    first -= n;
    last -= n;
  }
  const Array<double, 1> pixel(fm->spectral_domain(band).wavenumber());
  const double a = std::min(pixel(first), pixel(last)),
               b = std::max(pixel(first), pixel(last));
  const Array<double, 1> wn(
      fm->spectral_grid()->high_resolution_grid(band).wavenumber());
  std::ofstream out(std::getenv("BH_OUT"));
  out << std::setprecision(10) << std::scientific << "# band " << band
      << " pixels " << a << " to " << b << "\n";
  for(int i = 0; i < wn.rows(); ++i) {
    if(wn(i) < a || wn(i) > b)
      continue;
    const ArrayAd<double, 1> s(low->stokes_and_jacobian_single_wn(wn(i), band));
    out << wn(i) << " " << s.value()(0);
    for(int j = 20; j < 34; ++j)
      out << " " << s.jacobian()(0, j);
    out << "\n";
  }
}

BOOST_AUTO_TEST_SUITE_END()
