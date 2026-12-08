#ifndef GROUND_ROSS_LI_H
#define GROUND_ROSS_LI_H

#include "ground_imp_base.h"

#include "array_with_unit.h"
#include "state_mapping_linear.h"

namespace FullPhysics {
/****************************************************************//**
  A ground type with the MODIS-type BRDF: a sum of an isotropic term,
  the Ross-thick volumetric kernel and the Li-sparse geometric kernel,

    BRDF = Kiso + Kvol * f_vol(geometry) + Kgeo * f_geo(geometry)

  Kiso, Kvol and Kgeo are the three parameters of the MODIS
  BRDF/albedo product (MCD43), one set per spectral band. How they map onto the code that does the
  radiative transfer:

  - Kiso is the weight of the Lambertian kernel of the Spurr
    supplements (kernel 0). The Spurr code multiplies that kernel by
    its factor, the factor is Kiso, so the isotropic reflectance is
    Kiso itself.
  - Kvol is the weight (kernel factor) of the Ross-thick kernel
    (kernel 1). f_vol is the Ross-thick function of the supplement,
    which already has pi/4 subtracted, so it is the RossThick kernel of
    the MODIS product.
  - Kgeo is the weight (kernel factor) of the Li-sparse kernel
    (kernel 2) with the fixed shape parameters h/b = 2 and b/r = 1 of
    the MODIS product. They are not state vector elements.

  The Spurr supplements require the Ross and Li kernels to be used
  together and with a Lambertian kernel, which this is.

  The state vector holds the three weights per band, in the order
  Kiso, Kvol, Kgeo. The weights do not vary with wavenumber inside a
  band, as a band of the MODIS product has one set of weights. They are
  the weights at the band reference point.

  The kernels. By default these are the standard RTLS kernels of Lucht et al.
  (2000), Eqs. 38 to 44, which are the ones of the MODIS BRDF/albedo product.
  With Scaled = true they are the kernels of the scaled RTLS (sRTLS) model of
  Lyapustin et al. (2025), Front. Remote Sens. 6:1533803, Eqs. 2 to 4: the
  Ross-thick kernel has the hot-spot factor of Maignan et al. (2004), and the
  cosines of zenith angles above 60 degrees are scaled. The weights are the
  same three numbers; which kernel they were fitted with is not recorded here,
  so the caller has to know.

  Which RT codes can use it: LIDORT, VLIDORT, First Order and 2stream. They are tested
  against finite differences and against each other. We found a bug in the Li-sparse kernel of
  2stream as of framework v1.12.0, and the scaled kernels are new, so 2stream needs to be built
  from the source in thirdparty/2stream (-DBUILD_TWOSTREAM=ON) or to be a newer package.
  LRadRt has no implementation of these kernels and gives an error.

  The Li-sparse kernel has a sharp peak at the hot spot and is large at
  grazing angles. With few RT streams the kernel value there is only
  approximate, see ross_li_driver_test.cc.

  The surface is not polarized: with a vector RT (VLIDORT with more
  than one Stokes parameter) Q and U get no surface contribution from
  the polarization of the surface.
*******************************************************************/
class GroundRossLi: virtual public GroundImpBase {
public:
  enum ParamIndex {
    KISO_INDEX = 0,
    KVOL_INDEX = 1,
    KGEO_INDEX = 2
  };
  /// The number of parameters per band
  static const int NUMBER_PARAMS = 3;

  GroundRossLi(const blitz::Array<double, 2>& Coeffs,
               const ArrayWithUnit<double, 1>& Ref_points,
               const std::vector<std::string>& Desc_band_names,
               boost::shared_ptr<StateMapping> Mapping = boost::make_shared<StateMappingLinear>(),
               bool Scaled = false);

  virtual SpurrBrdfType spurr_brdf_type() const
  { return scaled_ ? SpurrBrdfType::ROSSLI_SCALED : SpurrBrdfType::ROSSLI; }

  /// True if the scaled RTLS (sRTLS) kernels are used, false for the standard RTLS
  bool scaled() const { return scaled_; }

  virtual ArrayAd<double, 1> surface_parameter(const double wn,
                                               const int spec_index) const;

  virtual int number_spectrometer() const { return desc_band_names.size(); }

  virtual const AutoDerivative<double> kiso(int spec_index) const;
  virtual const AutoDerivative<double> kvol(int spec_index) const;
  virtual const AutoDerivative<double> kgeo(int spec_index) const;

  /// Center wavelength that the weights are referenced to
  virtual const DoubleWithUnit reference_point(const int spec_index) const
  { range_check(spec_index, 0, reference_points.rows()); return reference_points(spec_index); }

  virtual boost::shared_ptr<Ground> clone() const;

  virtual std::string sub_state_identifier() const { return "ground/ross_li"; }

  virtual std::string state_vector_name_i(int i) const;

  virtual void print(std::ostream& Os) const;
protected:
  GroundRossLi(const blitz::Array<double, 1>& Spec_coeffs,
               const ArrayWithUnit<double, 1>& Ref_points,
               const std::vector<std::string>& Desc_band_names,
               boost::shared_ptr<StateMapping> Mapping, bool Scaled);
  GroundRossLi() : scaled_(false) {}
private:
  ArrayAd<double, 1> weights_flat() const;
  ArrayWithUnit<double, 1> reference_points;
  std::vector<std::string> desc_band_names;
  bool scaled_;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive & ar, const unsigned int version);
};
}

FP_EXPORT_KEY(GroundRossLi);
FP_CLASS_VERSION(GroundRossLi, 1);
#endif
