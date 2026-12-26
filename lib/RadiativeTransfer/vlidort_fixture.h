#ifndef VLIDORT_FIXTURE_H
#define VLIDORT_FIXTURE_H

#include "serialized_configuration_fixture.h"
#include "vlidort_rt.h"

namespace FullPhysics {

/****************************************************************/ /**
 Base fixture for testing VLidortRtDriver. Mirrors
 LidortDriverCommonFixture but carries the 6 de-Rooij scattering
 matrix elements in the third dimension of the phase function and a
 configurable number of Stokes parameters.
*******************************************************************/

class VLidortDriverCommonFixture {
public:
  explicit VLidortDriverCommonFixture(int nstokes = 3);
  virtual ~VLidortDriverCommonFixture() = default;

  /// Number of Stokes parameters
  int nstokes;

  /// Vlidort driver to use in testing
  boost::shared_ptr<VLidortRtDriver> vlidort_driver;

  /// solar zenith, view zenith, and azimuth angles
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
 Fixture for VLidortRtDriver lambertian mode
*******************************************************************/

class VLidortDriverLambertianFixture : public VLidortDriverCommonFixture {
public:
  explicit VLidortDriverLambertianFixture(int nstokes = 3);
  ~VLidortDriverLambertianFixture() override = default;
};

/****************************************************************/ /**
 Fixture for VLidortRtDriver lambertian mode, thermal emission only
 (no solar source). Mirrors LidortDriverLambertianThermalFixture and
 is used to validate the scalar (nstokes = 1) thermal radiance and the
 blackbody weighting-function Jacobians against the offline VLIDORT
 thermal reference (reference/rt/vlidort_thermal_test).
*******************************************************************/

class VLidortDriverLambertianThermalFixture
  : public VLidortDriverCommonFixture {
public:
  explicit VLidortDriverLambertianThermalFixture(int nstokes = 1);
  ~VLidortDriverLambertianThermalFixture() override = default;
};

/****************************************************************/ /**
 Fixture for VLidortRtDriver thermal emission (no solar) in an off-nadir
 geometry with a Lambertian surface, used to validate the vector Stokes
 (I,Q,U) thermal output against the offline VLIDORT thermal reference
 (reference/rt/vlidort_thermal_test with the viewing zenith set to 35 deg
 and nstokes = 3). Thermal emission is azimuthally symmetric, so U = 0 and
 Q is non-zero only where Rayleigh multiple scattering is present.
*******************************************************************/

class VLidortDriverVectorThermalFixture : public VLidortDriverCommonFixture {
public:
  explicit VLidortDriverVectorThermalFixture(int nstokes = 3);
  ~VLidortDriverVectorThermalFixture() override = default;
};

/****************************************************************/ /**
 Fixture for VLidortRtDriver coxmunk mode
*******************************************************************/

class VLidortDriverCoxmunkFixture : public VLidortDriverCommonFixture {
public:
  explicit VLidortDriverCoxmunkFixture(int nstokes = 3);
  ~VLidortDriverCoxmunkFixture() override = default;
};

/****************************************************************/ /**
 Fixture for VLidortRtDriver Ross-thick/Li-sparse (ROSSLI) mode
*******************************************************************/

class VLidortDriverRossLiFixture : public VLidortDriverCommonFixture {
public:
  explicit VLidortDriverRossLiFixture(int nstokes = 1);
  ~VLidortDriverRossLiFixture() override = default;
};

/****************************************************************/ /**
 Fixture for VLidortRtDriver in a polarizing off-nadir geometry with a
 Lambertian surface, used to validate the vector (nstokes = 3, 4) Stokes
 output against the offline VLIDORT reference driver
 (reference/rt/vlidort_2p8p3_lin_tester test_vlidort_refractor.f90).
*******************************************************************/

class VLidortDriverVectorFixture : public VLidortDriverCommonFixture {
public:
  explicit VLidortDriverVectorFixture(int nstokes = 3);
  ~VLidortDriverVectorFixture() override = default;
};

}
#endif
