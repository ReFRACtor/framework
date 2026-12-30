#pragma once

#include "spurr_rt_driver.h"
#include "radiative_transfer_single_wn.h"
#include "rt_atmosphere.h"

namespace FullPhysics {

/****************************************************************/ /**
  Abstract Interface for Rt classes based on Spurr driver 
  implementations

  Thread safety: none. The LIDORT family's Fortran keeps work arrays of
  its own, and serialize_full_state is one flag for the process, so only
  one thread can use these classes, even with separate objects.
 *******************************************************************/

class SpurrRt : public RadiativeTransferSingleWn,
                public Observer<RtAtmosphere> {
public:
  SpurrRt(const boost::shared_ptr<RtAtmosphere>& Atm,
          const boost::shared_ptr<StokesCoefficient>& Stokes_coef,
          const blitz::Array<double, 1>& Sza,
          const blitz::Array<double, 1>& Zen,
          const blitz::Array<double, 1>& Azm, bool do_solar = true,
          bool do_thermal = false);

  /// Without default geometry: every call has to give its geometry, with
  /// stokes_single_wn_with_geometry.
  SpurrRt(const boost::shared_ptr<RtAtmosphere>& Atm,
          const boost::shared_ptr<StokesCoefficient>& Stokes_coef,
          bool do_solar = true, bool do_thermal = false);

  ~SpurrRt() override = default;
  SpurrRt(const SpurrRt&) = delete;
  SpurrRt& operator=(const SpurrRt&) = delete;

  //-----------------------------------------------------------------------
  /// For performance, we cache some data as we calculate it. This
  /// becomes stale when the Atmosphere is changed, so we observe atm
  /// and mark the cache when it changes. Nothing is read from the
  /// atmosphere here: some of its parts may not have been updated yet.
  /// The driver gets the change with the next calculation.
  //-----------------------------------------------------------------------
  void notify_update([[maybe_unused]] const RtAtmosphere& Atm) override
  {
    alt_sensor_index_cache = -1;
    geo_valid = false;
    atm_changed = true;
  }

  /// Number of stokes in returned stokes values
  /// Note that LIDORT will only ever calculate the first stoke index for I,
  int number_stokes() const override
  {
    return stokes_coef->stokes_coefficient().cols();
  }

  Unit reflectance_units() const override
  {
    // The units of planck(), the source the atmosphere and surface give
    if(do_thermal_emission && !do_solar_sources)
      return units::W / units::m / units::m / units::sr / units::inv_cm;
    return units::inv_sr;
  }

  /// Number of quadtature streams in the cosine half space
  int number_stream() const override = 0;

  /// Number of moments for scattering matrix.
  virtual int number_moment() const = 0;

  /// The surface type, numbered as in LIDORT
  virtual SpurrBrdfType surface_type() const
  {
    if(!ground_)
      throw Exception("Need to have a ground to determine surface_type");
    return ground_->spurr_brdf_type();
  }

  void print(std::ostream& Os, bool Short_form = false) const override;

  blitz::Array<double, 1>
  stokes_single_wn(double Wn, int Sensor_index,
                   const boost::shared_ptr<OpticalProperties>& Opt_prop =
                       nullptr) const override;
  ArrayAd<double, 1> stokes_and_jacobian_single_wn(
      double Wn, int Sensor_index,
      const boost::shared_ptr<OpticalProperties>& Opt_prop =
          nullptr) const override;

  //-----------------------------------------------------------------------
  /// As stokes_single_wn, with the geometry given in the call instead of
  /// the default geometry of the constructor (which is indexed by
  /// spectrometer; the angles here are not): solar zenith, viewing zenith
  /// and relative azimuth in degrees, with the constructor's ranges. The atmosphere and
  /// surface are those of Sensor_index. This is for a caller that processes
  /// many targets with one RT object, each with its own geometry and
  /// atmosphere. The geometry set up is redone only when the angles differ
  /// from those of the last call, so the wavenumbers of one target share
  /// it. The default geometry of the constructor is not changed, and an
  /// object built without one can only be used through these calls.
  //-----------------------------------------------------------------------

  virtual blitz::Array<double, 1> stokes_single_wn_with_geometry(
      double Wn, int Sensor_index, double Sza, double Zen, double Azm,
      const boost::shared_ptr<OpticalProperties>& Opt_prop = nullptr) const;

  //-----------------------------------------------------------------------
  /// As stokes_single_wn_with_geometry, with the Jacobian with
  /// respect to the state vector.
  //-----------------------------------------------------------------------

  virtual ArrayAd<double, 1> stokes_and_jacobian_single_wn_with_geometry(
      double Wn, int Sensor_index, double Sza, double Zen, double Azm,
      const boost::shared_ptr<OpticalProperties>& Opt_prop = nullptr) const;

  //-----------------------------------------------------------------------
  /// Stokes values for several viewing geometries that share the
  /// atmosphere and surface of Sensor_index, computed in one RT call where
  /// the driver supports it. The geometries are each solar zenith angle in
  /// Sza with each (viewing zenith, relative azimuth) pair in Zen and Azm,
  /// all in degrees, so there are Sza.rows() * Zen.rows() of them, the
  /// solar angle varying slowest. The result is number of geometries x
  /// number_stokes(). These geometries are used for this call only; the
  /// geometry given to the constructor is used again by the single
  /// geometry methods.
  //-----------------------------------------------------------------------

  virtual blitz::Array<double, 2> stokes_multi_view_single_wn(
      double Wn, int Sensor_index, const blitz::Array<double, 1>& Sza,
      const blitz::Array<double, 1>& Zen, const blitz::Array<double, 1>& Azm,
      const boost::shared_ptr<OpticalProperties>& Opt_prop = nullptr) const;

  //-----------------------------------------------------------------------
  /// As stokes_multi_view_single_wn, with the Jacobian with respect to the
  /// state vector. The result is number of geometries x number_stokes().
  //-----------------------------------------------------------------------

  virtual ArrayAd<double, 2> stokes_and_jacobian_multi_view_single_wn(
      double Wn, int Sensor_index, const blitz::Array<double, 1>& Sza,
      const blitz::Array<double, 1>& Zen, const blitz::Array<double, 1>& Azm,
      const boost::shared_ptr<OpticalProperties>& Opt_prop = nullptr) const;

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
  /// What the driver's own functions set (e.g. set_plane_parallel) is
  /// always saved. For the best known of the others there is a warning
  /// when they would be lost.
  ///
  /// Note that this is pretty sizable, something like 80MB, but if
  /// you need it this can be pretty useful.
  ///
  /// By default, we don't save the full state. Change this variable
  /// to "true" to save the complete state.
  //-----------------------------------------------------------------------

  static bool serialize_full_state;

  std::vector<boost::shared_ptr<GenericObject>> subobject_list() const override
  {
    std::vector<boost::shared_ptr<GenericObject>> res =
        RadiativeTransferSingleWn::subobject_list();
    res.emplace_back(rt_driver_);
    return res;
  }
protected:
  bool do_solar_sources = false;
  bool do_thermal_emission = false;

  boost::shared_ptr<Ground> ground_;
  blitz::Array<double, 1> sza, zen, azm;

  //-----------------------------------------------------------------------
  /// Note for serialization on load if this is null the derived class
  /// should create this to fill it in.
  //-----------------------------------------------------------------------

  boost::shared_ptr<SpurrRtDriver> rt_driver_;

  // Last index we updated the altitude for. The last geometry (degrees)
  // set in the drivers is kept too; geo_valid is false when it has to be
  // set again.
  mutable int alt_sensor_index_cache;
  mutable bool geo_valid;
  mutable double geo_sza, geo_zen, geo_azm;
  // The driver hasn't seen the last change of the atmosphere
  mutable bool atm_changed = true;
  void update_driver_atmosphere() const;
  virtual void update_altitude(int sensor_index) const;
  virtual void update_geometry(double Sza, double Zen, double Azm) const;
  static void check_geometry(double Sza, double Zen, double Azm);
  void check_default_geometry() const;

  // What a calculation for one wavenumber and sensor is given.
  struct OpticalInput {
    ArrayAd<double, 1> od, ssa;
    ArrayAd<double, 3> pf;
    blitz::Array<double, 3> intermediate_jacobian;
    // Set by run_driver: the driver's surface parameters, and if it
    // calculated a Jacobian for them
    ArrayAd<double, 1> surface;
    bool surface_jacobian = false;
  };
  // Get the optical properties, and give the driver the atmosphere and
  // altitudes if they changed.
  OpticalInput
  optical_input(double Wn, int Sensor_index,
                const boost::shared_ptr<OpticalProperties>& Opt_prop) const;
  // Give the driver the surface and the optical properties, and
  // calculate. The geometry and the thermal inputs are set before this.
  void run_driver(double Wn, int Sensor_index, OpticalInput& In,
                  bool With_jacobian) const;

  blitz::Array<double, 1>
  stokes_geometry(double Wn, int Sensor_index, double Sza, double Zen,
                  double Azm,
                  const boost::shared_ptr<OpticalProperties>& Opt_prop) const;
  ArrayAd<double, 1> stokes_and_jacobian_geometry(
      double Wn, int Sensor_index, double Sza, double Zen, double Azm,
      const boost::shared_ptr<OpticalProperties>& Opt_prop) const;
  void update_multi_view_geometry(const blitz::Array<double, 1>& Sza,
                                  const blitz::Array<double, 1>& Zen,
                                  const blitz::Array<double, 1>& Azm) const;
  ArrayAd<double, 1>
  state_vector_jacobian(const blitz::Array<double, 1>& rad_driver,
                        const blitz::Array<double, 3>& jac_atm,
                        const blitz::Array<double, 2>& jac_surf_param,
                        const blitz::Array<double, 1>& jac_surf_temp,
                        const blitz::Array<double, 2>& jac_atm_temp,
                        const blitz::Array<double, 3>& jac_iv,
                        const ArrayAd<double, 1>& lidort_surface,
                        bool do_surface_pd,
                        const AutoDerivative<double>& surface_bb,
                        const ArrayAd<double, 1>& atmos_bb) const;
  SpurrRt()
    : alt_sensor_index_cache(-1), geo_valid(false), geo_sza(0), geo_zen(0),
      geo_azm(0)
  {
  }
private:
  FP_SERIALIZABLE_WITH_SPLIT();
};
}

FP_EXPORT_KEY(SpurrRt);
