#include "apply_instrument_units.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void ApplyInstrumentUnits::serialize(Archive & ar,
                                     [[maybe_unused]] const unsigned int version)
{
  ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(InstrumentCorrection)
    & FP_NVP(spectral_units) & FP_NVP(scaling);
}

FP_IMPLEMENT(ApplyInstrumentUnits);

void ApplyInstrumentUnits::apply_correction
([[maybe_unused]] const SpectralDomain& Pixel_grid,
 [[maybe_unused]] const std::vector<int>& Pixel_list,
 SpectralRange& Radiance) const
{
    // Use the copy operator to modify the units
    Radiance = SpectralRange(Radiance.data_ad(), spectral_units, Radiance.uncertainty());

    // Apply scale factor whether or not there are jacobians
    if(Radiance.data_ad().number_variable() == 0) {
        Radiance.data() = Radiance.data() * scaling;
    } else {
        for(int i = 0; i < Radiance.data_ad().rows(); ++i) {
            Radiance.data_ad()(i) = Radiance.data_ad()(i) * scaling;
        }
    }
}

void ApplyInstrumentUnits::print(std::ostream& Os) const {
    Os << "ApplyInstrumentUnits"
       << "\tunits: " << spectral_units << std::endl
       << "\tscale_factor: " << scaling << std::endl;
}
