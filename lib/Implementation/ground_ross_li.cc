#include "ground_ross_li.h"
#include "fp_serialize_support.h"
#include "ostream_pad.h"
#include <boost/lexical_cast.hpp>

using namespace FullPhysics;
using namespace blitz;

// The definition the in-class initializer needs when the constant is
// odr-used (bound to a const reference, as by Exception's operator<<).
// Optimized builds inline it away; at -O0 (coverage) and under ASan the
// library had an undefined symbol without this (bug 6).
const int GroundRossLi::NUMBER_PARAMS;

#ifdef FP_HAVE_BOOST_SERIALIZATION
template<class Archive>
void GroundRossLi::serialize(Archive & ar,
                             const unsigned int version)
{
  ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(GroundImpBase)
     & FP_NVP(reference_points) & FP_NVP(desc_band_names);
  // Version 0 (before the scaled option) has no scaled_ and is the standard kernel
  if(version > 0)
    ar & FP_NVP_(scaled);
}

FP_IMPLEMENT(GroundRossLi);
#endif

//-----------------------------------------------------------------------
/// Constructor.
///
/// Coeffs is number of bands x 3. Each row holds the weights of one
/// band in the order Kiso, Kvol, Kgeo (see the class description).
//-----------------------------------------------------------------------

GroundRossLi::GroundRossLi
(const blitz::Array<double, 2>& Coeffs,
 const ArrayWithUnit<double, 1>& Ref_points,
 const std::vector<std::string>& Desc_band_names,
 boost::shared_ptr<StateMapping> Mapping,
 bool Scaled)
: reference_points(Ref_points), desc_band_names(Desc_band_names), scaled_(Scaled)
{
  if(Coeffs.cols() != NUMBER_PARAMS) {
    Exception err_msg;
    err_msg << "Number of parameters in Coeffs: " << Coeffs.cols()
            << " is not the " << NUMBER_PARAMS << " expected (Kiso, Kvol, Kgeo)";
    throw err_msg;
  }
  if(Coeffs.rows() != (int) Desc_band_names.size()) {
    Exception err_msg;
    err_msg << "Number of spectrometers in Coeffs: " << Coeffs.rows()
            << " does not match the number in Desc_band_names: "
            << Desc_band_names.size();
    throw err_msg;
  }
  if(Ref_points.rows() != (int) Desc_band_names.size()) {
    Exception err_msg;
    err_msg << "Number of spectrometers in Ref_points: " << Ref_points.rows()
            << " does not match the number in Desc_band_names: "
            << Desc_band_names.size();
    throw err_msg;
  }

  // Make local arrays to deal with const issues on call to init. The init routine copies the data
  Array<double, 2> coeffs(Coeffs);

  // Flatten arrays for state vector
  init(Array<double, 1>(coeffs.dataFirst(),
                        TinyVector<int, 1>(Coeffs.rows() * Coeffs.cols()),
                        blitz::neverDeleteData), Mapping);
}

// Protected constructor that matches the dimensionality of the coeff array
GroundRossLi::GroundRossLi
(const blitz::Array<double, 1>& Spec_coeffs,
 const ArrayWithUnit<double, 1>& Ref_points,
 const std::vector<std::string>& Desc_band_names,
 boost::shared_ptr<StateMapping> Mapping, bool Scaled)
: reference_points(Ref_points), desc_band_names(Desc_band_names), scaled_(Scaled)
{
  SubStateVectorArray<Ground>::init(Spec_coeffs, Mapping);
}

ArrayAd<double, 1> GroundRossLi::weights_flat() const
{
  return mapping->mapped_state(coeff);
}

//-----------------------------------------------------------------------
/// The surface parameters for the RT, in the order Kiso, Kvol, Kgeo.
/// The weights are the same at every wavenumber of a band.
//-----------------------------------------------------------------------

ArrayAd<double, 1> GroundRossLi::surface_parameter
(const double UNUSED(wn), const int spec_index) const
{
  range_check(spec_index, 0, number_spectrometer());
  ArrayAd<double, 1> w = weights_flat();
  ArrayAd<double, 1> spars(NUMBER_PARAMS, w.number_variable());
  spars(KISO_INDEX) = kiso(spec_index);
  spars(KVOL_INDEX) = kvol(spec_index);
  spars(KGEO_INDEX) = kgeo(spec_index);
  return spars;
}

const AutoDerivative<double> GroundRossLi::kiso(int spec_index) const
{
  range_check(spec_index, 0, number_spectrometer());
  return weights_flat()(NUMBER_PARAMS * spec_index + KISO_INDEX);
}

const AutoDerivative<double> GroundRossLi::kvol(int spec_index) const
{
  range_check(spec_index, 0, number_spectrometer());
  return weights_flat()(NUMBER_PARAMS * spec_index + KVOL_INDEX);
}

const AutoDerivative<double> GroundRossLi::kgeo(int spec_index) const
{
  range_check(spec_index, 0, number_spectrometer());
  return weights_flat()(NUMBER_PARAMS * spec_index + KGEO_INDEX);
}

boost::shared_ptr<Ground> GroundRossLi::clone() const
{
  return boost::shared_ptr<Ground>(new GroundRossLi(weights_flat().value(),
                                                    reference_points,
                                                    desc_band_names, mapping, scaled_));
}

std::string GroundRossLi::state_vector_name_i(int i) const
{
  static const char* names[NUMBER_PARAMS] = { "Kiso", "Kvol", "Kgeo" };
  int b_idx = int(i / NUMBER_PARAMS);
  int c_idx = i - NUMBER_PARAMS * b_idx;
  return "Ground Ross-Li " + desc_band_names[b_idx] + " " + names[c_idx];
}

void GroundRossLi::print(std::ostream& Os) const
{
  OstreamPad opad(Os, "    ");
  Os << "GroundRossLi (" << (scaled_ ? "scaled RTLS" : "standard RTLS") << "):" << std::endl;
  for(int b_idx = 0; b_idx < number_spectrometer(); b_idx++)
    opad << "Band: " << desc_band_names[b_idx] << std::endl
         << "Kiso: " << kiso(b_idx).value() << std::endl
         << "Kvol: " << kvol(b_idx).value() << std::endl
         << "Kgeo: " << kgeo(b_idx).value() << std::endl
         << "Reference Point: " << reference_points(b_idx) << std::endl
         << std::endl;
  opad.strict_sync();
}
