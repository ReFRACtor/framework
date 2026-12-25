#include "forward_model_with_cloud_handling.h"
#include "pressure_with_cloud_handling.h"
#include "ground_with_cloud_handling.h"
#include "standard_forward_model.h"
#include "atmosphere_standard.h"
#include "unit_test_support.h"
#include "fp_serialize_support.h"
#include "lidort_rt.h"
#include "state_mapping_log.h"
#include "derivative_test_support.h"
#include "model_measure_test_double.h"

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

// Origin: FT4 (triage A); F0 step 9, bug 117. cloud_fraction() returned
// coeff(0), the retrieval view: with StateMappingLog log(cloud fraction),
// and a Jacobian with respect to the log. The setter wrote a cloud
// fraction into the retrieval view.
BOOST_AUTO_TEST_CASE(cloud_fraction_log_mapping)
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
  cf.cloud_fraction(AutoDerivative<double>(0.3));
  BOOST_CHECK_CLOSE(cf.cloud_fraction().value(), 0.3, 1e-10);
  BOOST_CHECK_CLOSE(cf.coefficient().value()(0), log(0.3), 1e-10);
}

BOOST_AUTO_TEST_SUITE_END()

