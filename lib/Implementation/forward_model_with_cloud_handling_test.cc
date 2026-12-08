#include "forward_model_with_cloud_handling.h"
#include "pressure_with_cloud_handling.h"
#include "ground_with_cloud_handling.h"
#include "standard_forward_model.h"
#include "atmosphere_standard.h"
#include "unit_test_support.h"
#include "fp_serialize_support.h"
#include "lidort_rt.h"
#include "model_measure_test_double.h"
#include "derivative_test_support.h"
#include "expected_failure_support.h"
#include "state_mapping_log.h"
#include "observer_count_test_support.h"

using namespace FullPhysics;
using namespace blitz;

class PrintSpectrum: public Observer<boost::shared_ptr<NamedSpectrum> >
{
public:
  virtual ~PrintSpectrum() {}
  virtual void notify_update(const boost::shared_ptr<NamedSpectrum>& S)
  {
    std::cerr << S->name() << ": " << S->spectral_range().data() << "\n";
  };
  
};

BOOST_FIXTURE_TEST_SUITE(forward_model_with_cloud_handling, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  auto underlying_fm = serialize_read<StandardForwardModel>(test_data_dir() + "in/forward_model/omi_underlying_forward_model.xml");
  // We don't save these values, should perhaps change the serialized
  // data
  auto rt = boost::dynamic_pointer_cast<LidortRt>(underlying_fm->radiative_transfer());
  auto lid_interface = rt->rt_driver()->lidort_interface();
  lid_interface->lidort_modin().mbool().ts_do_focorr(true);
  lid_interface->lidort_modin().mbool().ts_do_focorr_nadir(true);
  lid_interface->lidort_modin().mbool().ts_do_focorr_outgoing(false);
  lid_interface->lidort_modin().mbool().ts_do_rayleigh_only(true);
  lid_interface->lidort_modin().mbool().ts_do_double_convtest(false);
  lid_interface->lidort_modin().mbool().ts_do_deltam_scaling(false);
  lid_interface->lidort_modin().mchapman().ts_earth_radius(6371.0);
  lid_interface->lidort_fixin().cont().ts_nstreams(2);
  lid_interface->lidort_modin().mcont().ts_nmoments_input(2);
  
  std::vector<boost::shared_ptr<GenericObjectWithCloudHandling> >
    cloud_handling_vector;
  auto atm = boost::dynamic_pointer_cast<AtmosphereStandard>(rt->atmosphere());
  cloud_handling_vector.push_back(boost::dynamic_pointer_cast<PressureWithCloudHandling>(atm->pressure_ptr()));
  cloud_handling_vector.push_back(boost::dynamic_pointer_cast<GroundWithCloudHandling>(atm->ground()));
  ForwardModelWithCloudHandling fm(underlying_fm,
	   boost::make_shared<CloudFractionFromState>(0.35332658886909485),
	   cloud_handling_vector);
  PrintSpectrum pspec;
  fm.add_observer(pspec);
  Spectrum rcfrac = fm.radiance(0, true);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  if(!have_serialize_supported())
    return;
}

// Origin: plan FT4, triage A7. The clear and cloudy combination and its
// Jacobian on a small forward model whose radiance depends on a
// do_cloud switch, checked by hand and against finite differences, and
// CloudFractionFromState's state vector handling.
namespace {
// The object the forward model with cloud handling toggles.
class CloudSwitch : public GenericObjectWithCloudHandling {
public:
  virtual void notify_do_cloud_update() { ++nupdate; }
  int nupdate = 0;
};

// y = A_clear x (clear) or A_cloud x + b (cloudy), x the state (2).
class CloudTestFm : public ForwardModel {
public:
  CloudTestFm(const boost::shared_ptr<TestModelState>& S,
              const boost::shared_ptr<CloudSwitch>& Sw)
    : state(S), sw(Sw), aclear(3, 2), acloud(3, 2), wn(3)
  {
    aclear = 1, 2,
             0, 1,
             3, -1;
    acloud = 0.5, 0,
             0, 0.25,
             1, 1;
    wn = 1000, 1001, 1002;
  }
  virtual void setup_grid() { ++nsetup; }
  virtual int num_channels() const { return 1; }
  virtual SpectralDomain spectral_domain(int) const
  { return SpectralDomain(wn, units::inv_cm); }
  virtual SpectralDomain::TypePreference spectral_domain_type_preference()
    const { return SpectralDomain::PREFER_WAVENUMBER; }
  virtual Spectrum radiance(int, bool Skip_jacobian = false) const
  {
    const Array<double, 2>& a = sw->do_cloud() ? acloud : aclear;
    double b = sw->do_cloud() ? 0.1 : 0.0;
    int nvar = Skip_jacobian ? 0 : state->x.number_variable();
    ArrayAd<double, 1> y(3, nvar);
    for(int i = 0; i < 3; ++i) {
      AutoDerivative<double> v = b + a(i, 0) * state->x(0) +
        a(i, 1) * state->x(1);
      if(nvar == 0)
        y.value()(i) = v.value();
      else
        y(i) = v;
    }
    return Spectrum(spectral_domain(0),
                    SpectralRange(y, Unit("W / cm^2 / sr / cm^-1")));
  }
  boost::shared_ptr<TestModelState> state;
  boost::shared_ptr<CloudSwitch> sw;
  Array<double, 2> aclear, acloud;
  Array<double, 1> wn;
  int nsetup = 0;
};

class SpectrumNames : public Observer<boost::shared_ptr<NamedSpectrum> > {
public:
  virtual void notify_update(const boost::shared_ptr<NamedSpectrum>& S)
  { name.push_back(S->name()); }
  std::vector<std::string> name;
};

struct CloudFmCase {
  CloudFmCase()
    : sv(boost::make_shared<StateVector>()),
      state(boost::make_shared<TestModelState>(2)),
      sw(boost::make_shared<CloudSwitch>()),
      ufm(boost::make_shared<CloudTestFm>(state, sw)),
      cf(boost::make_shared<CloudFractionFromState>(0.3)),
      fm(ufm, cf, {sw}), x(3)
  {
    sv->add_observer(*state);
    sv->add_observer(*cf);
    x = 1, 2, 0.3;
    sv->update_state(x);
  }
  boost::shared_ptr<StateVector> sv;
  boost::shared_ptr<TestModelState> state;
  boost::shared_ptr<CloudSwitch> sw;
  boost::shared_ptr<CloudTestFm> ufm;
  boost::shared_ptr<CloudFractionFromState> cf;
  ForwardModelWithCloudHandling fm;
  Array<double, 1> x;
};
}

BOOST_AUTO_TEST_CASE(clear_and_cloudy)
{
  CloudFmCase c;
  ForwardModelWithCloudHandling& fm = c.fm;
  SpectrumNames names;
  fm.add_observer(names);
  Spectrum r = fm.radiance(0);
  fm.remove_observer(names);
  // clear A_clear x = [5 2 1], cloudy A_cloud x + 0.1 = [0.6 0.6 3.1],
  // cloud fraction 0.3.
  Array<double, 1> expect(3);
  expect = 0.3 * 0.6 + 0.7 * 5, 0.3 * 0.6 + 0.7 * 2, 0.3 * 3.1 + 0.7 * 1;
  BOOST_CHECK_MATRIX_CLOSE(r.spectral_range().data(), expect);
  // d/dx = f A_cloud + (1 - f) A_clear; d/df = cloudy - clear.
  Array<double, 2> jexpect(3, 3);
  jexpect(Range::all(), Range(0, 1)) = 0.3 * c.ufm->acloud + 0.7 * c.ufm->aclear;
  // (Element by element: a list assignment to a slice of a 2D array
  // fills memory in order, not the slice.)
  jexpect(0, 2) = 0.6 - 5;
  jexpect(1, 2) = 0.6 - 2;
  jexpect(2, 2) = 3.1 - 1;
  BOOST_CHECK_MATRIX_CLOSE(r.spectral_range().data_ad().jacobian(), jexpect);
  BOOST_REQUIRE_EQUAL((int) names.name.size(), 3);
  BOOST_CHECK_EQUAL(names.name[0], "clear");
  BOOST_CHECK_EQUAL(names.name[1], "cloud");
  BOOST_CHECK_EQUAL(names.name[2], "cloud fraction");
  // The switch is left clear, and was told of each change.
  BOOST_CHECK(!c.sw->do_cloud());
  BOOST_CHECK_EQUAL(c.sw->nupdate, 3);
  // Without the Jacobian the same value.
  BOOST_CHECK_MATRIX_CLOSE(fm.radiance(0, true).spectral_range().data(), expect);
  BOOST_CHECK_MATRIX_CLOSE(fm.radiance_all().spectral_range().data(), expect);
  // Against finite differences of the state (both x and the fraction).
  Array<double, 1> step(3);
  step = 1e-6;
  check_state_vector_jacobian(*c.sv, c.x, step,
    [&] { return fm.radiance(0).spectral_range().data_ad(); }, 1e-8, 1e-10,
    "ForwardModelWithCloudHandling");
}

BOOST_AUTO_TEST_CASE(delegation)
{
  CloudFmCase c;
  ForwardModelWithCloudHandling& fm = c.fm;
  fm.setup_grid();
  BOOST_CHECK_EQUAL(c.ufm->nsetup, 1);
  BOOST_CHECK_EQUAL(fm.num_channels(), 1);
  BOOST_CHECK_MATRIX_CLOSE(fm.spectral_domain(0).data(), c.ufm->wn);
  BOOST_CHECK_EQUAL(fm.spectral_domain_type_preference(),
                    SpectralDomain::PREFER_WAVENUMBER);
  BOOST_CHECK(fm.underlying_forward_model() == c.ufm);
  BOOST_CHECK(fm.cloud_fraction() == c.cf);
  BOOST_CHECK_EQUAL((int) fm.cloud_handling_vector().size(), 1);
  auto sw2 = boost::make_shared<CloudSwitch>();
  fm.add_cloud_handling_object(sw2);
  BOOST_CHECK_EQUAL((int) fm.cloud_handling_vector().size(), 2);
  fm.set_do_cloud(true);
  BOOST_CHECK(c.sw->do_cloud() && sw2->do_cloud());
  fm.set_do_cloud(false);
  BOOST_CHECK_EQUAL((int) fm.subobject_list().size(), 2);
  BOOST_CHECK(fm.print_to_string().find("cloud fraction") != std::string::npos);
}

BOOST_AUTO_TEST_CASE(cloud_fraction_from_state)
{
  CloudFractionFromState cf(0.4);
  BOOST_CHECK_CLOSE(cf.cloud_fraction().value(), 0.4, 1e-12);
  BOOST_CHECK_EQUAL(cf.sub_state_identifier(), "cloud_fraction");
  BOOST_CHECK_EQUAL(cf.state_vector_name_i(0), "Cloud Fraction");
  BOOST_CHECK(cf.print_to_string().find("Cloud Fraction State Vector") == 0);
  BOOST_CHECK_EQUAL((int) cf.subobject_list().size(), 0);
  StateVector sv;
  sv.add_observer(cf);
  Array<double, 1> x(1);
  x = 0.6;
  sv.update_state(x);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(0), "Cloud Fraction");
  BOOST_CHECK_CLOSE(cf.cloud_fraction().value(), 0.6, 1e-12);
  BOOST_CHECK_EQUAL(cf.cloud_fraction().gradient()(0), 1.0);
  cf.cloud_fraction(AutoDerivative<double>(0.2));
  BOOST_CHECK_CLOSE(cf.cloud_fraction().value(), 0.2, 1e-12);
}

// bug 117: CloudFractionFromState::cloud_fraction() returns
// coeff(0), the retrieval view of the coefficient
// (forward_model_with_cloud_handling.h), where the other state elements
// return the mapped state (PcloudDirect, ScaleCloudDirect use
// mapped_state()). With a StateMappingLog the cloud fraction returned is
// log(cloud fraction), and the Jacobian is with respect to the log.
BOOST_AUTO_TEST_CASE(cloud_fraction_log_mapping,
                     * boost::unit_test::expected_failures(2))
{
  CloudFractionFromState cf(0.4, boost::make_shared<StateMappingLog>());
  BOOST_CHECK_CLOSE(cf.cloud_fraction().value(), 0.4, 1e-10);
  StateVector sv;
  sv.add_observer(cf);
  Array<double, 1> x(1);
  x = log(0.5);
  sv.update_state(x);
  // d cf / d log(cf) = cf.
  BOOST_CHECK_CLOSE(cf.cloud_fraction().gradient()(0), 0.5, 1e-10);
  check_expected_failures(2);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(cloud_fraction_base)
{
  CloudFractionFromState cf(0.25);
  check_add_remove_observer<CloudFraction>(cf);
  BOOST_CHECK_EQUAL(cf.cloud_fraction().value(), 0.25);
  std::string p = base_print<CloudFraction>(cf);
  BOOST_CHECK(p.find("Cloud Fraction: ") == 0);
}

BOOST_AUTO_TEST_SUITE_END()

