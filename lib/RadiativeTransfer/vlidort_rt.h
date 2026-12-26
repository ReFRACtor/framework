#ifndef VLIDORT_RT_H
#define VLIDORT_RT_H

#include "vlidort_rt_driver.h"
#include "spurr_rt.h"

namespace FullPhysics {

/****************************************************************//**
  Uses the Spurr interfaces to construct a radiative transfer
  class connecting L2 FP and VLIDORT 2.8. This is the vector
  (polarized) analogue of LidortRt, supporting nstokes = 1, 3 or 4.
 *******************************************************************/
class VlidortRt : public SpurrRt {
public:
  VlidortRt(const boost::shared_ptr<RtAtmosphere>& Atm,
            const boost::shared_ptr<StokesCoefficient>& Stokes_coef,
            const blitz::Array<double, 1>& Sza,
            const blitz::Array<double, 1>& Zen,
            const blitz::Array<double, 1>& Azm,
            bool Pure_nadir,
            int Number_streams,
            int Number_moments,
            bool Do_multi_scatt_only,
            int nstokes = 3,
            bool do_solar_sources = true,
            bool do_thermal_emission = false,
            bool do_thermal_scattering = true);

  /// As above, without a default geometry: every call gives its geometry,
  /// with stokes_single_wn_with_geometry.
  VlidortRt(const boost::shared_ptr<RtAtmosphere>& Atm,
            const boost::shared_ptr<StokesCoefficient>& Stokes_coef,
            bool Pure_nadir,
            int Number_streams,
            int Number_moments,
            bool Do_multi_scatt_only,
            int nstokes = 3,
            bool do_solar_sources = true,
            bool do_thermal_emission = false,
            bool do_thermal_scattering = true);

  /// Number of quadtature streams in the cosine half space
  int number_stream() const override { return rt_driver()->number_stream(); }

  /// Number of moments for scattering matrix.
  int number_moment() const override { return rt_driver()->number_moment(); };

  /// Convenience routine to get brdf driver object
  const boost::shared_ptr<VLidortBrdfDriver> brdf_driver() const { return rt_driver()->vlidort_brdf_driver(); }

  /// Convenience routine to get rt driver object
  const boost::shared_ptr<VLidortRtDriver> rt_driver() const
  { return boost::shared_ptr<VLidortRtDriver>(boost::dynamic_pointer_cast<VLidortRtDriver>(rt_driver_)); }

  void print(std::ostream& Os, bool Short_form = false) const override;
private:
  VlidortRt() {}
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive & ar, const unsigned int version);
  template<class Archive>
  void save(Archive & ar, const unsigned int version) const;
  template<class Archive>
  void load(Archive & ar, const unsigned int version);
};
}

FP_EXPORT_KEY(VlidortRt);
#endif
