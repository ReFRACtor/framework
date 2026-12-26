#ifndef LIDORT_FIXTURE_H
#define LIDORT_FIXTURE_H

#include "serialized_configuration_fixture.h"
#include "lidort_rt.h"

namespace FullPhysics {

/****************************************************************/ /**
 Base fixture for testing LidortRtDriver
*******************************************************************/

class LidortDriverCommonFixture {
public:
  LidortDriverCommonFixture();
  virtual ~LidortDriverCommonFixture() = default;

  /// Lidort driver to use in testing
  boost::shared_ptr<LidortRtDriver> lidort_driver;

  /// solar zenith, view zenith, and azimuth angles used in low_rt and
  /// high_rt.
  blitz::Array<double, 1> sza, zen, azm;
  bool pure_nadir;
  bool do_multiple_scattering_only;

  int nstreams;
  int nmoms;

  int nlayer;
  blitz::Array<double, 1> heights;

  blitz::Array<double, 1> surface_params;
  int surface_type;

  ArrayAd<double, 1> od;
  ArrayAd<double, 1> ssa;
  ArrayAd<double, 3> pf;

  double taug;
  double taur;
};

/****************************************************************/ /**
 Fixture for LidortRtDriver lambertian mode
*******************************************************************/

class LidortDriverLambertianFixture : public LidortDriverCommonFixture {
public:
  LidortDriverLambertianFixture();
  ~LidortDriverLambertianFixture() override = default;
};

/****************************************************************/ /**
 Fixture for LidortRtDriver lambertian mode thermal mode
*******************************************************************/

class LidortDriverLambertianThermalFixture : public LidortDriverCommonFixture {
public:
  LidortDriverLambertianThermalFixture();
  ~LidortDriverLambertianThermalFixture() override = default;
};

/****************************************************************/ /**
 Fixture for LidortRtDriver coxmunk mode
*******************************************************************/

class LidortDriverCoxmunkFixture : public LidortDriverCommonFixture {
public:
  LidortDriverCoxmunkFixture();
  ~LidortDriverCoxmunkFixture() override = default;
};

/****************************************************************/ /**
 Fixture for LidortRtDriver coxmunk mode
*******************************************************************/

class LidortDriverBrdfVegFixture : public LidortDriverCommonFixture {
public:
  LidortDriverBrdfVegFixture();
  ~LidortDriverBrdfVegFixture() override = default;
};

/****************************************************************/ /**
 Fixture for LidortRtDriver Ross-thick/Li-sparse (ROSSLI) mode
*******************************************************************/

class LidortDriverRossLiFixture : public LidortDriverCommonFixture {
public:
  LidortDriverRossLiFixture();
  ~LidortDriverRossLiFixture() override = default;
};

/****************************************************************/ /**
 Base fixture for testing LidortRt modes
*******************************************************************/

class LidortRtCommonFixture {
public:
  LidortRtCommonFixture();
  virtual ~LidortRtCommonFixture() = default;

  /// Lidort driver to use in testing
  boost::shared_ptr<LidortRt> lidort_rt;

  /// solar zenith, view zenith, and azimuth angles used in low_rt and
  /// high_rt.
  blitz::Array<double, 1> sza, zen, azm;
  bool pure_nadir;

  /// Wavenumber array used for testing
  blitz::Array<double, 1> wn_arr;

  boost::shared_ptr<StokesCoefficient> stokes_coefs;

  std::string pp_expected_filename, ps_expected_filename,
      pp_and_ss_expected_filename;
};

/****************************************************************/ /**
  This is a test fixture that creates a Atmosphere, Statevector, and
  LidortRt based on the LambertianConfigurationFixture.
*******************************************************************/
class LidortLambertianFixture : public LidortRtCommonFixture,
                                public LambertianConfigurationFixture {
public:
  LidortLambertianFixture();
  ~LidortLambertianFixture() override = default;
};

/****************************************************************/ /**
  This is a test fixture that creates a Atmosphere, Statevector, and
  LidortRt based on the CoxmunkConfigurationFixture. Same as 
  LidortLambertianFixture but using coxmunk surface type
*******************************************************************/
class LidortCoxmunkFixture : public LidortRtCommonFixture,
                             public CoxmunkConfigurationFixture {
public:
  LidortCoxmunkFixture();
  ~LidortCoxmunkFixture() override = default;
};

/****************************************************************/ /**
  This is a test fixture that creates a Atmosphere, Statevector, and
  LidortRt based on the CoxmunkPlusLambertianConfigurationFixture. Same as 
  LidortLambertianFixture but using coxmunk + lambertian surface type
*******************************************************************/
class LidortCoxmunkPlusLambertianFixture
  : public LidortRtCommonFixture,
    public CoxmunkPlusLambertianConfigurationFixture {
public:
  LidortCoxmunkPlusLambertianFixture();
  ~LidortCoxmunkPlusLambertianFixture() override = default;
};

/*******************************************************************/

class LidortLowHighCommon {
public:
  LidortLowHighCommon();
  virtual ~LidortLowHighCommon() = default;

  /// Low stream version of lidort
  boost::shared_ptr<LidortRt> low_rt;

  /// High stream version of lidort
  boost::shared_ptr<LidortRt> high_rt;

  /// solar zenith, view zenith, and azimuth angles used in low_rt and
  /// high_rt.
  blitz::Array<double, 1> sza, zen, azm;
  bool pure_nadir;

  // Used for converting to final radiance value
  boost::shared_ptr<StokesCoefficient> stokes_coefs;

  // Use these for all fixtures
  int nstreams_low, nstreams_high, nmoms_low, nmoms_high;
};

/****************************************************************/ /**
  This is a test fixture that creates a Atmosphere, Statevector, and
  LidortLowHighDriver based on the ConfigurationFixture.
*******************************************************************/
class LidortLowHighLambertianFixture : public LidortLowHighCommon,
                                       public LambertianConfigurationFixture {
public:
  LidortLowHighLambertianFixture();
  ~LidortLowHighLambertianFixture() override = default;
};

/****************************************************************/ /**
  This is a test fixture that creates a Atmosphere, Statevector, and
  LidortLowHighDriver based on the ConfigurationFixture. This is very
  similar to LidortLowHighFixture, but we have the polarization turned off
  for this.
*******************************************************************/
class LidortLowHighFixtureNoPolarization
  : public LidortLowHighCommon,
    public LambertianConfigurationFixture {
public:
  LidortLowHighFixtureNoPolarization();
  ~LidortLowHighFixtureNoPolarization() override = default;
};

/****************************************************************/ /**
  This is a test fixture that creates a Atmosphere, Statevector, and
  LidortLowHighDriver based on the CoxmunkConfigurationFixture. Same as 
  LidortLowHighLambertianFixture but using coxmunk surface type
*******************************************************************/
class LidortLowHighCoxmunkFixture : public LidortLowHighCommon,
                                    public CoxmunkConfigurationFixture {
public:
  LidortLowHighCoxmunkFixture();
  ~LidortLowHighCoxmunkFixture() override = default;
};

/****************************************************************/ /**
  This is a test fixture that creates a Atmosphere, Statevector, and
  LidortRt based on the CoxmunkPlusLambertianConfigurationFixture. Same as 
  LidortLambertianFixture but using coxmunk surface type with
  a lambertian component
*******************************************************************/
class LidortLowHighCoxmunkPlusLambertianFixture
  : public LidortLowHighCommon,
    public CoxmunkPlusLambertianConfigurationFixture {
public:
  LidortLowHighCoxmunkPlusLambertianFixture();
  ~LidortLowHighCoxmunkPlusLambertianFixture() override = default;
};

}
#endif
