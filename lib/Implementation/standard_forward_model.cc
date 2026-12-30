#include "standard_forward_model.h"
#include "ostream_pad.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void StandardForwardModel::serialize(Archive& ar, const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(ForwardModel) &
      FP_BASE_OBJECT_NVP(ObservableNamedSpectrumPtr) & FP_NVP(spec_effect) &
      FP_NVP(inst) & FP_NVP(swin) & FP_NVP(rt) & FP_NVP_(spectrum_sampling) &
      FP_NVP(g);
  FP_SPLIT_SAVE_LOAD(ar, version);
}

template<class Archive>
void StandardForwardModel::save(
    [[maybe_unused]] Archive& ar,
    [[maybe_unused]] const unsigned int version) const
{
}

// Before 2.0 the grid was made by setup_grid, so an archive can be without
template<class Archive>
void StandardForwardModel::load([[maybe_unused]] Archive& ar,
                                [[maybe_unused]] const unsigned int version)
{
  if(!g)
    make_grid();
}

FP_IMPLEMENT(StandardForwardModel);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(StandardForwardModel, ForwardModel)
.def(luabind::constructor <
     const boost::shared_ptr<Instrument>&,
     const boost::shared_ptr<SpectralWindow>&,
     const boost::shared_ptr<RadiativeTransfer>&,
     const boost::shared_ptr<SpectrumSampling>&,
     const std::vector<std::vector<boost::shared_ptr<SpectrumEffect> > >& > ())
.def("spectral_grid", (const boost::shared_ptr<ForwardModelSpectralGrid>& (StandardForwardModel::*)() const)&StandardForwardModel::spectral_grid)
.def("spectral_grid", (void (StandardForwardModel::*)(const boost::shared_ptr<ForwardModelSpectralGrid>&))&StandardForwardModel::spectral_grid)
REGISTER_LUA_END()
// clang-format on
#endif

//-----------------------------------------------------------------------
/// Constructor.
//-----------------------------------------------------------------------

StandardForwardModel::StandardForwardModel(
    const boost::shared_ptr<Instrument>& Inst,
    const boost::shared_ptr<SpectralWindow>& Spectral_window,
    const boost::shared_ptr<RadiativeTransfer>& Rt,
    const boost::shared_ptr<SpectrumSampling>& Spectrum_sampling,
    const std::vector<std::vector<boost::shared_ptr<SpectrumEffect>>>&
        Spectrum_effect)
  : spec_effect(Spectrum_effect), inst(Inst), swin(Spectral_window), rt(Rt),
    spectrum_sampling_(Spectrum_sampling)
{
  if(spec_effect.empty()) {
    spec_effect.resize(static_cast<std::size_t>(num_channels()));
  }

  if(num_channels() != static_cast<int>(spec_effect.size())) {
    Exception err;
    err << "Spectrum effect size: " << spec_effect.size()
        << " needs to be the same size as the number of spectrometers: "
        << num_channels();
    throw err;
  }
  make_grid();
}

// See bass class for description.
Spectrum StandardForwardModel::radiance(int sensor_index,
                                        bool Skip_jacobian) const
{
  range_check(sensor_index, 0, num_channels());
  Spectrum highres_spec = rt->reflectance(g->high_resolution_grid(sensor_index),
                                          sensor_index, Skip_jacobian);
  notify_spectrum_update(highres_spec, "high_res_rt", sensor_index);

  Spectrum convolved_spec =
      apply_spectrum_corrections(highres_spec, sensor_index, Skip_jacobian);

  notify_spectrum_update(convolved_spec, "convolved", sensor_index);

  return convolved_spec;
}

namespace {
void drop_jacobian(Spectrum& S)
{
  const SpectralDomain& d = S.spectral_domain();
  const SpectralRange& r = S.spectral_range();
  if(d.data_ad().is_constant() && r.data_ad().is_constant())
    return;
  const SpectralDomain dom =
      (d.sample_index().rows() > 0
           ? SpectralDomain(d.data(), d.sample_index(), d.units())
           : SpectralDomain(d.data(), d.units()));
  S = Spectrum(dom, SpectralRange(r.data(), r.units(), r.uncertainty()));
}
}

//-----------------------------------------------------------------------
/// Applies corrections and modeling to modeled spectrum:
/// * Interpolation to uniform grid
/// * Application of spectrum effects
/// * Application of instrument model
///
/// With Skip_jacobian the result and the spectra the observers get have no
/// Jacobian. The spectrum effects aren't told: they are also written in
/// Python, with the two arguments they have. What they add is dropped.
//-----------------------------------------------------------------------

Spectrum StandardForwardModel::apply_spectrum_corrections(
    const Spectrum& highres_spec, int sensor_index, bool Skip_jacobian) const
{
  Spectrum highres_spec_intepolated =
      g->interpolate_spectrum(highres_spec, sensor_index);
  if(Skip_jacobian)
    drop_jacobian(highres_spec_intepolated);
  notify_spectrum_update(highres_spec_intepolated, "high_res_interpolated",
                         sensor_index);

  for(const boost::shared_ptr<SpectrumEffect>& i :
      spec_effect[static_cast<std::size_t>(sensor_index)]) {
    if(i) {
      i->apply_effect(highres_spec_intepolated, *g);
      if(Skip_jacobian)
        drop_jacobian(highres_spec_intepolated);
      notify_spectrum_update(highres_spec_intepolated,
                             "high_res_spec_effect_" + i->name(), sensor_index);
    }
  }

  return inst->apply_instrument_model(highres_spec_intepolated,
                                      g->pixel_list(sensor_index), sensor_index,
                                      Skip_jacobian);
}

void StandardForwardModel::notify_spectrum_update(const Spectrum& updated_spec,
                                                  const std::string& spec_name,
                                                  int sensor_index) const
{
  if(!olist.empty())
    notify_update_do(boost::make_shared<NamedSpectrum>(updated_spec, spec_name,
                                                       sensor_index));
}

void StandardForwardModel::print(std::ostream& Os) const
{
  OstreamPad opad(Os, "    ");
  Os << "StandardForwardModel:\n";
  Os << "  Spectral Window:\n";
  opad << *swin << "\n";
  opad.strict_sync();
  Os << "  Spectrum Sampling:\n";
  opad << *spectrum_sampling_ << "\n";
  opad.strict_sync();
  Os << "  Instrument:\n";
  opad << *inst << "\n";
  opad.strict_sync();
  Os << "  Radiative Transfer:\n";
  opad << *rt << "\n";
  opad.strict_sync();

  for(int i = 0; i < num_channels(); ++i) {
    Os << "  Spectrum Effect[" << i << "]:\n";
    for(const boost::shared_ptr<SpectrumEffect>& se :
        spec_effect[static_cast<std::size_t>(i)]) {
      if(se)
        opad << *se << "\n";
    }
    opad.strict_sync();
  }
}

std::vector<boost::shared_ptr<GenericObject>>
StandardForwardModel::subobject_list() const
{
  std::vector<boost::shared_ptr<GenericObject>> res;
  for(const auto& i : spec_effect) {
    for(const auto& j : i) {
      res.emplace_back(j);
    }
  }
  res.emplace_back(inst);
  res.emplace_back(swin);
  res.emplace_back(rt);
  res.emplace_back(spectrum_sampling_);
  res.emplace_back(g);
  return res;
}
