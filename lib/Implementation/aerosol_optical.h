#ifndef AEROSOL_OPTICAL_H
#define AEROSOL_OPTICAL_H
#include "aerosol.h"
#include "aerosol_property.h"
#include "aerosol_extinction.h"
#include <limits>
#include <vector>
#include <algorithm>

namespace FullPhysics {
/****************************************************************/ /**
  Implementation of Aerosol. This particular implementation does 
  the aerosol calculation by using the aerosol optical properties.
*******************************************************************/
class AerosolOptical : virtual public Aerosol,
                       public Observer<Pressure>,
                       public Observer<AerosolExtinction>,
                       public Observer<AerosolProperty> {
public:
  AerosolOptical(
      const std::vector<boost::shared_ptr<AerosolExtinction>>& Aext,
      const std::vector<boost::shared_ptr<AerosolProperty>>& Aerosol_prop,
      const boost::shared_ptr<Pressure>& Press,
      const boost::shared_ptr<RelativeHumidity>& Rh,
      double Reference_wn = 1e4 / 0.755);
  ~AerosolOptical() override = default;
  void notify_update(const StateVector& Sv) override
  {
    nvar = Sv.state_with_derivative().number_variable();
    cache_is_stale = true;
    notify_update_do(*this);
  }

  ArrayAd<double, 2>
  extinction_optical_depth_each_layer(double wn) const override;
  ArrayAd<double, 2>
  scattering_optical_depth_each_layer(double wn) const override;

  //-----------------------------------------------------------------------
  /// For performance, we cache some data as we calculate it. This
  /// becomes stale when the pressure is changed, so we observe press
  /// and when it changes notify other observers that we have changed.
  //-----------------------------------------------------------------------

  void notify_update([[maybe_unused]] const Pressure& P) override
  {
    cache_is_stale = true;
    notify_update_do(*this);
  }
  void notify_update([[maybe_unused]] const AerosolExtinction& A) override
  {
    cache_is_stale = true;
    notify_update_do(*this);
  }
  void notify_update([[maybe_unused]] const AerosolProperty& A) override
  {
    cache_is_stale = true;
    notify_update_do(*this);
  }

  ArrayAd<double, 3> pf_mom(double wn, int pindex, int nummom = -1,
                            int numscat = -1) const override;
  virtual blitz::Array<double, 3>
  pf_mom(double wn, const blitz::Array<double, 2>& frac_aer) const;
  ArrayAd<double, 3> pf_mom(double wn, const ArrayAd<double, 2>& frac_aer,
                            int nummom = -1, int numscat = -1) const override;
  int number_particle() const override { return static_cast<int>(aext.size()); }

  void print(std::ostream& Os) const override;

  //-----------------------------------------------------------------------
  // Optical depth of each aerosol type or total
  //-----------------------------------------------------------------------
  double
  aerosol_optical_depth(int aer_idx,
                        double pmin = std::numeric_limits<double>::min(),
                        double pmax = std::numeric_limits<double>::max()) const;
  double aerosol_optical_depth_total(
      double pmin = std::numeric_limits<double>::min(),
      double pmax = std::numeric_limits<double>::max()) const;

  std::vector<std::string> aerosol_name() const;

  blitz::Array<std::string, 1> aerosol_name_arr() const;

  //-----------------------------------------------------------------------
  /// Return aerosol extinction.
  //-----------------------------------------------------------------------
  const boost::shared_ptr<AerosolExtinction>& aerosol_extinction(int i) const
  {
    range_check(i, 0, number_particle());
    return aext[static_cast<std::size_t>(i)];
  }

  //-----------------------------------------------------------------------
  /// Set AerosolExtinction.
  //-----------------------------------------------------------------------

  void aerosol_extinction(int i, const boost::shared_ptr<AerosolExtinction>& V)
  {
    range_check(i, 0, number_particle());
    // Observe the new part as the constructor does, so its changes
    // invalidate the cache.
    if(std::count(aext.begin(), aext.end(),
                  aext[static_cast<std::size_t>(i)]) == 1)
      aext[static_cast<std::size_t>(i)]->remove_observer(*this);
    aext[static_cast<std::size_t>(i)] = V;
    aext[static_cast<std::size_t>(i)]->add_observer(*this);
    cache_is_stale = true;
    notify_update_do(*this);
  }

  //-----------------------------------------------------------------------
  /// Return aerosol property
  //-----------------------------------------------------------------------

  const boost::shared_ptr<AerosolProperty>& aerosol_property(int i) const
  {
    range_check(i, 0, number_particle());
    return aprop[static_cast<std::size_t>(i)];
  }

  //-----------------------------------------------------------------------
  /// Set AerosolProperty.
  //-----------------------------------------------------------------------

  void aerosol_property(int i, const boost::shared_ptr<AerosolProperty>& V)
  {
    range_check(i, 0, number_particle());
    // Observe the new part as the constructor does
    if(std::count(aprop.begin(), aprop.end(),
                  aprop[static_cast<std::size_t>(i)]) == 1)
      aprop[static_cast<std::size_t>(i)]->remove_observer(*this);
    aprop[static_cast<std::size_t>(i)] = V;
    aprop[static_cast<std::size_t>(i)]->add_observer(*this);
    cache_is_stale = true;
    notify_update_do(*this);
  }

  //-----------------------------------------------------------------------
  /// Return pressure
  //-----------------------------------------------------------------------

  const boost::shared_ptr<Pressure>& pressure() const { return press; }
  std::vector<boost::shared_ptr<GenericObject>> subobject_list() const override
  {
    std::vector<boost::shared_ptr<GenericObject>> res;
    res.reserve(aext.size() + aprop.size() + 2);
    for(const auto& i : aext)
      res.emplace_back(i);
    for(const auto& i : aprop)
      res.emplace_back(i);
    res.emplace_back(press);
    res.emplace_back(rh);
    return res;
  }

private:
  std::vector<boost::shared_ptr<AerosolExtinction>> aext;
  std::vector<boost::shared_ptr<AerosolProperty>> aprop;
  boost::shared_ptr<Pressure> press;
  boost::shared_ptr<RelativeHumidity> rh;
  double reference_wn_ = 0.0;
  // We cache to part of extinction_optical_depth_each_layer calculation that
  // independent of wn.
  mutable bool cache_is_stale;
  mutable ArrayAd<double, 2> od_ind_wn;
  mutable int nlay;
  void fill_cache() const;
  mutable int nvar;
  AerosolOptical() : cache_is_stale(true), nlay(-1), nvar(-1) {}
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(AerosolOptical);
#endif
