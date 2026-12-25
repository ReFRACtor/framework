#include "merra_aerosol.h"
#include "aerosol_optical.h"
#include "pressure_sigma.h"
#include "unit_test_support.h"
#include <sstream>
#include "fp_exception.h"
#include "initial_guess_value.h"
#include "aerosol_property_hdf.h"
#include "aerosol_shape_gaussian.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
class MerraSetup {
public:
  MerraSetup(const std::string& Dir)
    : aprop(Dir + "in/aerosol/l2_merra_aerosol.h5"),
      mclimate(Dir + "in/merra/MERRA_Composite_Selection_M02_O2A.hdf5"),
      cov(3, 3)
  {
    blitz::Array<double, 1> a(3), b(3);
    a = 0; b = 0.3, 0.6, 1.0;
    p.reset(new PressureSigma(a, b, 10));
    cov = 3.24, 0, 0,
          0, 0.16, 0,
          0, 0, 1e-4;
  }
  boost::shared_ptr<MerraAerosol> create(double Max_aod = 0.2,
     double Exp_aod = 0.8, int Min_types = 2, int Max_types = 4,
     bool Linear_aod = false, double Lat = 36.278789520264,
     double Lon = 140.2403717041)
  {
    return boost::make_shared<MerraAerosol>
      (mclimate, aprop, DoubleWithUnit(Lat, "deg"),
       DoubleWithUnit(Lon, "deg"), p, rh_dummy, cov, Max_aod, Exp_aod,
       Min_types, Max_types, Linear_aod);
  }
  HdfFile aprop, mclimate;
  boost::shared_ptr<Pressure> p;
  boost::shared_ptr<RelativeHumidity> rh_dummy;
  Array<double, 2> cov;
};

Array<double, 1> ig_of(const MerraAerosol& M)
{
  return boost::dynamic_pointer_cast<CompositeInitialGuess>
    (M.initial_guess())->initial_guess();
}
}

BOOST_FIXTURE_TEST_SUITE(merra_aerosol, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  // Dummy pressure. We need to pass this in to create the Aerosol,
  // but we don't actually use this in this test so any pressure is ok.
  blitz::Array<double, 1> a(3), b(3);
  a = 0; b = 0.3, 0.6, 1.0;
  double psurf = 10;
  boost::shared_ptr<Pressure> p (new PressureSigma(a,b, psurf));
  // Dummy RelativeHumidity, we need to create Aerosol but not
  // actually used.
  boost::shared_ptr<RelativeHumidity> rh_dummy;
  HdfFile aprop(test_data_dir() + "in/aerosol/l2_merra_aerosol.h5");
  boost::shared_ptr<HdfFile> mclimate;
  mclimate.reset(new HdfFile(test_data_dir() + "in/merra/MERRA_Composite_Selection_M02_O2A.hdf5"));
  Array<double, 2> cov(3, 3);
  cov =
    3.24, 0, 0,
    0, 0.16, 0,
    0, 0, 1e-4;
  MerraAerosol ma(*mclimate, aprop, DoubleWithUnit(36.278789520264, "deg"),
		  DoubleWithUnit(140.2403717041, "deg"), p, rh_dummy, cov);
  boost::shared_ptr<AerosolOptical> aop = boost::dynamic_pointer_cast<AerosolOptical>(ma.aerosol());
  BOOST_CHECK(aop->number_particle() == 2);
  BOOST_CHECK(aop->aerosol_name()[0] == "DU");
  BOOST_CHECK(aop->aerosol_name()[1] == "SO");
  boost::shared_ptr<CompositeInitialGuess> ig =
    boost::dynamic_pointer_cast<CompositeInitialGuess>(ma.initial_guess());
  Array<double, 1> ig_expect(6);
  ig_expect =  -2.95423, 0.548065, 0.185876, -3.06037, 0.92695, 0.378612;
  Array<double, 2> cov_expect(6,6);
  cov_expect =     
    3.24, 0, 0, 0, 0, 0,
    0, 0.16, 0, 0, 0, 0,
    0, 0, 1e-4, 0, 0, 0,
    0, 0, 0, 3.24, 0, 0,
    0, 0, 0, 0, 0.16, 0,
    0, 0, 0, 0, 0, 1e-4;
  BOOST_CHECK_MATRIX_CLOSE_TOL(ig->initial_guess(), ig_expect, 1e-4);
  BOOST_CHECK_MATRIX_CLOSE(ig->apriori_covariance(), cov_expect);
}

BOOST_AUTO_TEST_CASE(dateline)
{
  // Check correct handling near the dateline

  blitz::Array<double, 1> a(3), b(3);
  a = 0; b = 0.3, 0.6, 1.0;
  double psurf = 10;
  boost::shared_ptr<Pressure> p (new PressureSigma(a,b, psurf));
  boost::shared_ptr<RelativeHumidity> rh_dummy;
  HdfFile aprop(test_data_dir() + "in/aerosol/l2_merra_aerosol.h5");
  boost::shared_ptr<HdfFile> mclimate;
  mclimate.reset(new HdfFile(test_data_dir() + "in/merra/MERRA_Composite_Selection_M02_O2A.hdf5"));
  Array<double, 2> cov(3, 3);
  cov =
    3.24, 0, 0,
    0, 0.16, 0,
    0, 0, 1e-4;
  MerraAerosol ma(*mclimate, aprop, DoubleWithUnit(36.278789520264, "deg"),
		  DoubleWithUnit(179.4, "deg"), p, rh_dummy, cov);
  boost::shared_ptr<AerosolOptical> aop = boost::dynamic_pointer_cast<AerosolOptical>(ma.aerosol());
  BOOST_CHECK(aop->number_particle() == 2);
  BOOST_CHECK(aop->aerosol_name()[0] == "SS");
  BOOST_CHECK(aop->aerosol_name()[1] == "DU");
}

BOOST_AUTO_TEST_CASE(dateline2)
{
  // Check correct handling near the dateline

  blitz::Array<double, 1> a(3), b(3);
  a = 0; b = 0.3, 0.6, 1.0;
  double psurf = 10;
  boost::shared_ptr<Pressure> p (new PressureSigma(a,b, psurf));
  boost::shared_ptr<RelativeHumidity> rh_dummy;
  HdfFile aprop(test_data_dir() + "in/aerosol/l2_merra_aerosol.h5");
  boost::shared_ptr<HdfFile> mclimate;
  mclimate.reset(new HdfFile(test_data_dir() + "in/merra/MERRA_Composite_Selection_M02_O2A.hdf5"));
  Array<double, 2> cov(3, 3);
  cov =
    3.24, 0, 0,
    0, 0.16, 0,
    0, 0, 1e-4;
  MerraAerosol ma(*mclimate, aprop, DoubleWithUnit(36.278789520264, "deg"),
		  DoubleWithUnit(-180.001, "deg"), p, rh_dummy, cov);
  boost::shared_ptr<AerosolOptical> aop = boost::dynamic_pointer_cast<AerosolOptical>(ma.aerosol());
  BOOST_CHECK(aop->number_particle() == 2);
  BOOST_CHECK(aop->aerosol_name()[0] == "SS");
  BOOST_CHECK(aop->aerosol_name()[1] == "DU");
}

BOOST_AUTO_TEST_CASE(dejian_example)
{
  // These are some examples coming directly from Dejian, this makes
  // sure we are doing the calculation the same way.

  // Dummy pressure. We need to pass this in to create the Aerosol,
  // but we don't actually use this in this test so any pressure is ok.
  blitz::Array<double, 1> a(3), b(3);
  a = 0; b = 0.3, 0.6, 1.0;
  double psurf = 10;
  boost::shared_ptr<Pressure> p (new PressureSigma(a,b, psurf));
  boost::shared_ptr<RelativeHumidity> rh_dummy;
  HdfFile aprop(test_data_dir() + "in/aerosol/l2_merra_aerosol.h5");
  boost::shared_ptr<HdfFile> mclimate;
  mclimate.reset(new HdfFile(test_data_dir() + "in/merra/MERRA_Composite_Selection_M01_O2A.hdf5"));
  Array<double, 2> cov(3, 3);
  cov =
    3.24, 0, 0,
    0, 0.16, 0,
    0, 0, 1e-4;
  MerraAerosol ma1(*mclimate, aprop, DoubleWithUnit(17.000, "deg"),
		   DoubleWithUnit(8, "deg"), p, rh_dummy, cov);
  MerraAerosol ma2(*mclimate, aprop, DoubleWithUnit(36.6040, "deg"),
		   DoubleWithUnit(-97.4860, "deg"), p, rh_dummy, cov);
  MerraAerosol ma3(*mclimate, aprop, DoubleWithUnit(39.9060, "deg"),
		   DoubleWithUnit(116.4060, "deg"), p, rh_dummy, cov);
  MerraAerosol ma4(*mclimate, aprop, DoubleWithUnit(-7.9165, "deg"),
		   DoubleWithUnit(-14.3325, "deg"), p, rh_dummy, cov);
  boost::shared_ptr<AerosolOptical> aop1 = boost::dynamic_pointer_cast<AerosolOptical>(ma1.aerosol());
  boost::shared_ptr<AerosolOptical> aop2 = boost::dynamic_pointer_cast<AerosolOptical>(ma2.aerosol());
  boost::shared_ptr<AerosolOptical> aop3 = boost::dynamic_pointer_cast<AerosolOptical>(ma3.aerosol());
  boost::shared_ptr<AerosolOptical> aop4 = boost::dynamic_pointer_cast<AerosolOptical>(ma4.aerosol());
  BOOST_CHECK(aop1->number_particle() == 2);
  BOOST_CHECK(aop1->aerosol_name()[0] == "DU");
  BOOST_CHECK(aop1->aerosol_name()[1] == "SO");
  BOOST_CHECK(aop2->number_particle() == 2);
  BOOST_CHECK(aop2->aerosol_name()[0] == "SO");
  BOOST_CHECK(aop2->aerosol_name()[1] == "OC");
  BOOST_CHECK(aop3->number_particle() == 2);
  BOOST_CHECK(aop3->aerosol_name()[0] == "DU");
  BOOST_CHECK(aop3->aerosol_name()[1] == "SO");
  BOOST_CHECK(aop4->number_particle() == 2);
  BOOST_CHECK(aop4->aerosol_name()[0] == "SS");
  BOOST_CHECK(aop4->aerosol_name()[1] == "OC");
}

// Origin: FT4 part 2; F0 step 9, bug 120. aerosol() builds the
// AerosolOptical once; an aerosol added after that went into the initial
// guess (so the state vector) and not into the aerosol. add_aerosol now
// refuses, and changes nothing.
BOOST_AUTO_TEST_CASE(add_aerosol_after_aerosol)
{
  MerraSetup s(test_data_dir());
  boost::shared_ptr<MerraAerosol> m = s.create();
  BOOST_CHECK_EQUAL(boost::dynamic_pointer_cast<AerosolOptical>
                    (m->aerosol())->number_particle(), 2);
  int nig = ig_of(*m).rows();
  Array<double, 1> coeff(3);
  coeff = -3.0, 0.5, 0.1;
  boost::shared_ptr<InitialGuessValue> ig(new InitialGuessValue);
  ig->apriori(coeff);
  ig->apriori_covariance(s.cov);
  BOOST_CHECK_THROW
    (m->add_aerosol(boost::make_shared<AerosolShapeGaussian>(s.p, coeff, "Extra", false),
                    boost::make_shared<AerosolPropertyHdf>(s.aprop, "SO/Properties", s.p),
                    ig), Exception);
  BOOST_CHECK_EQUAL(ig_of(*m).rows(), nig);
  BOOST_CHECK_EQUAL(boost::dynamic_pointer_cast<AerosolOptical>
                    (m->aerosol())->number_particle(), 2);
}

BOOST_AUTO_TEST_SUITE_END()


