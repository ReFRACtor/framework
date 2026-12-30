#include "aerosol_phase_function_helper.h"
#include "fp_serialize_support.h"

using namespace blitz;
using namespace FullPhysics;

template<class Archive>
void AerosolPhaseFunctionHelper::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  FP_GENERIC_BASE(AerosolPhaseFunctionHelper);

  // Dummy placeholder, just so we can have derived classes call
  // serialization of this. We use to have derived classes "know"
  // that the base class doesn't have anything. But seems better to
  // *always* have base classes do something, so we can add stuff in
  // the future w/o breaking a bunch of code.
  std::string p = "empty";
  ar& FP_NVP2("placeholder", p);
}

template<class Archive>
void AerosolPhaseFunctionPassThruHelper::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(AerosolPhaseFunctionHelper) &
      FP_NVP(aerosol_pf_moments_in);
}

template<class Archive>
void AerosolPhaseFunctionComputeHelper::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(AerosolPhaseFunctionHelper) & FP_NVP(wn) &
      FP_NVP_(aerosol);
}

FP_IMPLEMENT(AerosolPhaseFunctionHelper);
FP_IMPLEMENT(AerosolPhaseFunctionPassThruHelper);
FP_IMPLEMENT(AerosolPhaseFunctionComputeHelper);

//=======================================================================

//-----------------------------------------------------------------------
/// Aerosol phase function helper class that just passes through the
/// input value, with some trunctation if necessary
//-----------------------------------------------------------------------

AerosolPhaseFunctionPassThruHelper::AerosolPhaseFunctionPassThruHelper(
    const std::vector<ArrayAd<double, 3>>& aerosol_pf_moments)
{
  aerosol_pf_moments_in = aerosol_pf_moments;
}

//-----------------------------------------------------------------------
/// If the number of moments and scattering are not set then return
/// the original source array, otherwise truncate to the desired
/// number of moments and/or scattering matrix elements.
//-----------------------------------------------------------------------

const std::vector<ArrayAd<double, 3>>
AerosolPhaseFunctionPassThruHelper::phase_function_moments_per_particle(
    int num_moments, int num_scattering) const
{
  // If number of moments and scattering are set then don't bother with rebuilding the array and return the original
  if(num_moments < 0 && num_scattering < 0) {
    return aerosol_pf_moments_in;
  } else {

    Range ra = Range::all();

    std::vector<ArrayAd<double, 3>> aerosol_pf_moments_out;
    for(int p_idx = 0; p_idx < static_cast<int>(aerosol_pf_moments_in.size());
        ++p_idx) {
      ArrayAd<double, 3> source_pf(
          aerosol_pf_moments_in[static_cast<std::size_t>(p_idx)]);

      int nmom_out;
      if(num_moments <= 0) {
        nmom_out = source_pf.rows();
      } else if(num_moments <= source_pf.rows()) {
        nmom_out = num_moments;
      } else {
        Exception err_msg;
        err_msg << "Number of moments requested " << num_moments
                << " exceeds the number available " << source_pf.rows()
                << " from particle at index " << p_idx;
        throw err_msg;
      }

      int nscatt_out;
      if(num_scattering <= 0) {
        nscatt_out = source_pf.depth();
      } else if(num_scattering <= source_pf.depth()) {
        nscatt_out = num_scattering;
      } else {
        Exception err_msg;
        err_msg << "Number of scattering matrix elements requested "
                << num_scattering << " exceeds the number available "
                << source_pf.depth() << " from particle at index " << p_idx;
        throw err_msg;
      }

      Range r_moments = Range(0, nmom_out - 1);
      Range r_scatt = Range(0, nscatt_out - 1);

      ArrayAd<double, 3> dest_pf(nmom_out, source_pf.cols(), nscatt_out,
                                 source_pf.number_variable());

      dest_pf.value() = source_pf.value()(r_moments, ra, r_scatt);

      if(!source_pf.is_constant()) {
        dest_pf.jacobian() = source_pf.jacobian()(r_moments, ra, r_scatt, ra);
      }

      aerosol_pf_moments_out.push_back(dest_pf);
    }

    return aerosol_pf_moments_out;
  }
}

//-----------------------------------------------------------------------
/// Aerosol phase function helper that uses the Aerosol class hiearchy
/// to compute the phase function.
//-----------------------------------------------------------------------

AerosolPhaseFunctionComputeHelper::AerosolPhaseFunctionComputeHelper(
    const DoubleWithUnit spectral_point,
    const boost::shared_ptr<Aerosol>& aerosol)
{
  wn = spectral_point.convert_wave(units::inv_cm).value;
  aerosol_ = aerosol;
}

//-----------------------------------------------------------------------
/// Build vector of phase function moments using Aerosol class
//-----------------------------------------------------------------------

const std::vector<ArrayAd<double, 3>>
AerosolPhaseFunctionComputeHelper::phase_function_moments_per_particle(
    int num_moments, int num_scattering) const
{
  // Copy out aerosol phase function moments
  std::vector<ArrayAd<double, 3>> aerosol_pf_moments;
  aerosol_pf_moments.reserve(
      static_cast<std::size_t>(aerosol_->number_particle()));
  for(int p_idx = 0; p_idx < aerosol_->number_particle(); ++p_idx) {
    aerosol_pf_moments.push_back(
        aerosol_->pf_mom(wn, p_idx, num_moments, num_scattering));
  }

  return aerosol_pf_moments;
}
