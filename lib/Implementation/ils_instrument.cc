#include "ils_instrument.h"
#include "fp_serialize_support.h"
#include "ostream_pad.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void IlsInstrument::serialize(Archive& ar,
                              [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(Instrument) & FP_BASE_OBJECT_NVP(ObserverIls) &
      FP_BASE_OBJECT_NVP(ObserverInstrumentCorrection) & FP_NVP_(ils) &
      FP_NVP(inst_corr);
}

FP_IMPLEMENT(IlsInstrument);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(IlsInstrument, Instrument)
.def(luabind::constructor<const std::vector<boost::shared_ptr<Ils> >&>())
.def(luabind::constructor<const std::vector<boost::shared_ptr<Ils> >&,
                          const std::vector<std::vector<boost::shared_ptr<InstrumentCorrection> > >& >())
REGISTER_LUA_END()
// clang-format on
#endif

//-----------------------------------------------------------------------
/// Constructor.
//-----------------------------------------------------------------------

IlsInstrument::IlsInstrument(
    const std::vector<boost::shared_ptr<Ils>>& Ils_list,
    const std::vector<std::vector<boost::shared_ptr<InstrumentCorrection>>>&
        Instrument_correction)
  : ils_(Ils_list), inst_corr(Instrument_correction)
{
  if(inst_corr.empty())
    inst_corr.resize(ils_.size());
  if(ils_.size() != inst_corr.size()) {
    Exception err;
    err << "Ils and Instrument_correction need to be the same size. Ils has "
        << ils_.size() << " entries and Instrument_correction "
        << inst_corr.size();
    throw err;
  }
  for(const boost::shared_ptr<Ils>& i : ils_)
    i->add_observer(*this);
  for(std::vector<boost::shared_ptr<InstrumentCorrection>>& i : inst_corr) {
    for(boost::shared_ptr<InstrumentCorrection>& j : i)
      j->add_observer(*this);
  }
}

Spectrum
IlsInstrument::apply_instrument_model(const Spectrum& High_resolution_spectrum,
                                      const std::vector<int>& Pixel_list,
                                      int Sensor_index,
                                      bool Skip_jacobian) const
{
  range_check(Sensor_index, 0, number_spectrometer());

  SpectralDomain full = pixel_spectral_domain(Sensor_index);
  blitz::Array<double, 1> res_sd(static_cast<int>(Pixel_list.size()));
  for(int i = 0; i < res_sd.rows(); ++i)
    res_sd(i) = full.data()(Pixel_list[static_cast<std::size_t>(i)]);
  SpectralDomain res_dom(res_sd, full.units());
  // Pixel_list is relative to pixel_spectral_domain, so we prefer those units
  // This avoids the potential re-ordering associated with wavelength / wavenumber conversion
  // Convert High_resolution_spectrum to pixel_spectral_domain units
  // Re-order High_resolution_spectrum if needed
  boost::shared_ptr<SpectralDomain> hres_sd;
  boost::shared_ptr<SpectralRange> hres_sr = boost::make_shared<SpectralRange>(
      High_resolution_spectrum.spectral_range().data_ad(),
      High_resolution_spectrum.spectral_range().units());
  if(High_resolution_spectrum.spectral_domain().units() != full.units())
    hres_sd = boost::make_shared<SpectralDomain>(
        High_resolution_spectrum.spectral_domain().convert_wave(full.units()),
        full.units());
  else
    hres_sd = boost::make_shared<SpectralDomain>(
        High_resolution_spectrum.spectral_domain().data(), full.units());
  // SpectralDomain expected to be ascending
  if(hres_sd->data().rows() >= 2 && hres_sd->data()(0) > hres_sd->data()(1)) {
    // We copy the data because ils_grating assumes the data is
    // contiguous and in the same order as the ils
    hres_sd = boost::make_shared<SpectralDomain>(
        hres_sd->data_ad().reverse_and_copy(firstDim), hres_sd->units());
    hres_sr = boost::make_shared<SpectralRange>(
        hres_sr->data_ad().reverse_and_copy(firstDim), hres_sr->units());
  }

  // Gain some speed advantages when running things without autoderivatives
  // if they are not needed. A constant radiance isn't enough to say so:
  // the pixel grid has a Jacobian when the dispersion is retrieved.
  SpectralRange res_sr;
  if(!Skip_jacobian && (hres_sr->data_ad().number_variable() > 0 ||
                        full.data_ad().number_variable() > 0)) {
    ArrayAd<double, 1> rad_ad =
        ils_[static_cast<std::size_t>(Sensor_index)]->apply_ils(
            hres_sd->data(), hres_sr->data_ad(), Pixel_list);
    res_sr = SpectralRange(rad_ad, hres_sr->units());
  } else {
    Array<double, 1> rad =
        ils_[static_cast<std::size_t>(Sensor_index)]->apply_ils(
            hres_sd->data(), hres_sr->data(), Pixel_list);
    res_sr = SpectralRange(rad, hres_sr->units());
  }
  for(const boost::shared_ptr<InstrumentCorrection>& i :
      inst_corr[static_cast<std::size_t>(Sensor_index)]) {
    if(i) {
      i->apply_correction(
          ils_[static_cast<std::size_t>(Sensor_index)]->pixel_grid(),
          Pixel_list, res_sr);
      // A correction adds the Jacobian of its own parameters
      if(Skip_jacobian)
        res_sr =
            SpectralRange(res_sr.data(), res_sr.units(), res_sr.uncertainty());
    }
  }

  return Spectrum(res_dom, res_sr);
}

void IlsInstrument::print(std::ostream& Os) const
{
  Os << "IlsInstrument:\n";
  OstreamPad opad(Os, "    ");
  for(int i = 0; i < number_spectrometer(); ++i) {
    Os << "  Channel " << (i + 1) << ":\n";
    opad << *ils_[static_cast<std::size_t>(i)] << "\n";
    for(const boost::shared_ptr<InstrumentCorrection>& ic :
        inst_corr[static_cast<std::size_t>(i)]) {
      if(ic)
        opad << *ic << "\n";
    }
    opad.strict_sync();
  }
}

std::vector<boost::shared_ptr<GenericObject>>
IlsInstrument::subobject_list() const
{
  std::vector<boost::shared_ptr<GenericObject>> res;
  res.reserve(ils_.size());
  for(const auto& i : ils_)
    res.emplace_back(i);
  for(const auto& i : inst_corr) {
    for(const auto& j : i)
      res.emplace_back(j);
  }
  return res;
}
