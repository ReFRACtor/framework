#ifndef SPURR_RT_H
#define SPURR_RT_H

#include "spurr_rt_driver.h"
#include "radiative_transfer_single_wn.h"
#include "rt_atmosphere.h"
#include <boost/noncopyable.hpp>

namespace FullPhysics {

/****************************************************************//**
  Abstract Interface for Rt classes based on Spurr driver 
  implementations
 *******************************************************************/

class SpurrRt : public RadiativeTransferSingleWn,
                public Observer<RtAtmosphere>,
                public boost::noncopyable {
public:

  SpurrRt(const boost::shared_ptr<RtAtmosphere>& Atm,
          const boost::shared_ptr<StokesCoefficient>& Stokes_coef,
          const blitz::Array<double, 1>& Sza, 
          const blitz::Array<double, 1>& Zen, 
          const blitz::Array<double, 1>& Azm,
          bool do_solar = true,
          bool do_thermal = false);
  
  //-----------------------------------------------------------------------
  /// For performance, we cache some data as we calculate it. This
  /// becomes stale when the Atmosphere is changed, so we observe atm
  /// and mark the cache when it changes. 
  //-----------------------------------------------------------------------
  virtual void notify_update(const RtAtmosphere& atm)
  {
    alt_spec_index_cache = -1;
    geo_spec_index_cache = -1;
    rt_driver_->notify_update(atm);
  }

  /// Number of stokes in returned stokes values
  /// Note that LIDORT will only ever calculate the first stoke index for I,
  virtual int number_stokes() const { return stokes_coef->stokes_coefficient().cols(); }

  /// Number of quadtature streams in the cosine half space
  virtual int number_stream() const = 0;

  /// Number of moments for scattering matrix.
  virtual int number_moment() const = 0;

  /// Integer representing the surface type using the LIDORT indexing nomenclature
  virtual int surface_type() const
  {
    if(!ground_)
      throw Exception("Need to have a ground to determine surface_type");
    return ground_->spurr_brdf_type();
  }

  virtual void print(std::ostream& Os, bool Short_form = false) const;

  virtual blitz::Array<double, 1> stokes_single_wn(double Wn, int Spec_index, const boost::shared_ptr<OpticalProperties>& Opt_prop = NULL) const;
  virtual ArrayAd<double, 1> stokes_and_jacobian_single_wn(double Wn, int Spec_index, const boost::shared_ptr<OpticalProperties>& Opt_prop = NULL) const;

  //-----------------------------------------------------------------------
  /// Stokes values for several viewing geometries that share the
  /// atmosphere and surface of Spec_index, computed in one RT call where
  /// the driver supports it. The geometries are each solar zenith angle in
  /// Sza with each (viewing zenith, relative azimuth) pair in Zen and Azm,
  /// all in degrees, so there are Sza.rows() * Zen.rows() of them, the
  /// solar angle varying slowest. The result is number of geometries x
  /// number_stokes(). These geometries are used for this call only; the
  /// geometry given to the constructor is used again by the single
  /// geometry methods.
  //-----------------------------------------------------------------------

  virtual blitz::Array<double, 2> stokes_multi_view_single_wn
  (double Wn, int Spec_index,
   const blitz::Array<double, 1>& Sza,
   const blitz::Array<double, 1>& Zen,
   const blitz::Array<double, 1>& Azm,
   const boost::shared_ptr<OpticalProperties>& Opt_prop = NULL) const;

  //-----------------------------------------------------------------------
  /// As stokes_multi_view_single_wn, with the Jacobian with respect to the
  /// state vector. The result is number of geometries x number_stokes().
  //-----------------------------------------------------------------------

  virtual ArrayAd<double, 2> stokes_and_jacobian_multi_view_single_wn
  (double Wn, int Spec_index,
   const blitz::Array<double, 1>& Sza,
   const blitz::Array<double, 1>& Zen,
   const blitz::Array<double, 1>& Azm,
   const boost::shared_ptr<OpticalProperties>& Opt_prop = NULL) const;

  //-----------------------------------------------------------------------
  /// The various SpurrRtDriver have a very large state. Most of this
  /// is just internal to the RT code (e.g, LIDORT), and we don't normally
  /// save all this. Instead, we save the little bit at the SpurrRt
  /// and derived class level, and then recreate the SpurrRtDriver
  /// when we load the serialization.
  ///
  /// If you are doing something special where you have directly
  /// modified the SpurrRtDriver (e.g., directly changed
  /// LidortBrdfDriver), then you can elect to save the complete state.
  ///
  /// Note that this is pretty sizable, something like 80MB, but if
  /// you need it this can be pretty useful.
  ///
  /// By default, we don't save the full state. Change this variable
  /// to "true" to save the complete state.
  //-----------------------------------------------------------------------

  static bool serialize_full_state;

  virtual std::vector<boost::shared_ptr<GenericObject> >
  subobject_list() const
  { std::vector<boost::shared_ptr<GenericObject> > res =
      RadiativeTransferSingleWn::subobject_list();
    res.push_back(rt_driver_);
    return res;
  }
protected:

  bool do_solar_sources, do_thermal_emission;

  boost::shared_ptr<Ground> ground_;
  blitz::Array<double, 1> sza, zen, azm;

  //-----------------------------------------------------------------------
  /// Note for serialization on load if this is null the derived class
  /// should create this to fill it in.
  //-----------------------------------------------------------------------

  boost::shared_ptr<SpurrRtDriver> rt_driver_;
  
  // Last index we updates the altitude/geometry for.
  mutable int alt_spec_index_cache, geo_spec_index_cache;
  virtual void update_altitude(int spec_index) const;
  virtual void update_geometry(int spec_index) const;
  void update_multi_view_geometry(const blitz::Array<double, 1>& Sza,
                                  const blitz::Array<double, 1>& Zen,
                                  const blitz::Array<double, 1>& Azm) const;
  ArrayAd<double, 1> state_vector_jacobian
  (const blitz::Array<double, 1>& rad_driver,
   const blitz::Array<double, 3>& jac_atm,
   const blitz::Array<double, 2>& jac_surf_param,
   const blitz::Array<double, 1>& jac_surf_temp,
   const blitz::Array<double, 2>& jac_atm_temp,
   const blitz::Array<double, 3>& jac_iv,
   const ArrayAd<double, 1>& lidort_surface,
   bool do_surface_pd,
   const AutoDerivative<double>& surface_bb,
   const ArrayAd<double, 1>& atmos_bb) const;
  SpurrRt() : alt_spec_index_cache(-1), geo_spec_index_cache(-1) {}
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive & ar, const unsigned int version);
  template<class Archive>
  void save(Archive & ar, const unsigned int version) const;
  template<class Archive>
  void load(Archive & ar, const unsigned int version);
};
}

FP_EXPORT_KEY(SpurrRt);
#endif

