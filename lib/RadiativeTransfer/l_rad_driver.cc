#include "l_rad_driver.h"

#include <algorithm>
#include <utility>
#include "fp_serialize_support.h"
#include "wgs84_constant.h"
#include "linear_algebra.h"
#include "ostream_pad.h"

using namespace FullPhysics;
using namespace blitz;

// l_rad Fortran code functions
extern "C" {
void lr_init(const int* nstream, const int* nstokes, const int* surftype,
             void** l_rad_struct_c);
void lr_update_surftype(const int* surftype, void** l_rad_struct_c);
void lr_status(void* const* l_rad_struct_c, bool* fail, const int* text_len,
               char* text);
void lr_cleanup(void** l_rad_struct_c);
void init_l_rad(void** l_rad_struct_c, const double* sza, const double* zen,
                const double* azm, const double* alt, const double* radius_km,
                const int* nlayer, const bool* regular_ps,
                const bool* enhanced_ps, const bool* pure_nadir);
void l_rad_first_driver(void* const* l_rad_struct_c, const int* nlayer,
                        const int* natm_der, const int* nstokes,
                        const double* tau, const double* L_tau,
                        const double* omega, const double* L_omega,
                        const double* Zmat, const double* L_Zmat,
                        const double* fscale, const double* L_fscale,
                        const double* spars, const int* nspars,
                        const int* need_jacobians_i, double* R1, double* L_R1,
                        double* Ls_R1);

void l_rad_second_driver(void* const* l_rad_struct_c, const int* n_layers,
                         const int* n_params, const int* nstokes,
                         const int* n_streams, const int* n_scatt,
                         const double* tau, const double* L_tau,
                         const double* omega, const double* L_omega,
                         const double* spars, const int* nspars,
                         const double* coefs, const double* L_coefs,
                         const int* n_eff_coefs, const int* need_jacobians_i,
                         double* R2, double* L_R2, double* Ls_R2, double* ICorr,
                         double* L_ICorr, double* Ls_ICorr);
void l_rad_second_ionly_driver(void* const* l_rad_struct_c, const int* n_layers,
                               const int* n_params, const int* n_streams,
                               const int* n_scatt, const double* tau,
                               const double* L_tau, const double* omega,
                               const double* L_omega, const double* spars,
                               const int* nspars, const double* coefs,
                               const double* L_coefs, const int* n_eff_coefs,
                               const int* need_jacobians_i, double* ICorr,
                               double* L_ICorr, double* Ls_ICorr);

void calc_z(void* const* l_rad_struct_c, const int* nlay, const int* nstokes,
            const int* nmom, const int* npar, const double* dcoef,
            const double* l_dcoef, double* zmat, double* l_zmat);
}

template<class Archive>
void LRadDriver::serialize(Archive& ar, const unsigned int version)
{
  FP_GENERIC_BASE(LRadDriver);
  ar& FP_NVP(nstream) & FP_NVP(nstokes) & FP_NVP(surface_type_) &
      FP_NVP(use_tms_correction) & FP_NVP(pure_nadir) & FP_NVP(regular_ps) &
      FP_NVP(enhanced_ps);
  // Note all the arrays are initialized on first use, so we don't
  // need to store them.
  FP_SPLIT_SAVE_LOAD(ar, version);
}

template<class Archive>
void LRadDriver::save([[maybe_unused]] Archive& a,
                      [[maybe_unused]] const unsigned int version) const
{
  // Nothing more to do
}
template<class Archive>
void LRadDriver::load([[maybe_unused]] Archive& ar,
                      [[maybe_unused]] const unsigned int version)
{
  const int surftype = std::to_underlying(surface_type_);
  lr_init(&nstream, &nstokes, &surftype, &l_rad_struct);
}

FP_IMPLEMENT(LRadDriver);

LRadDriver::LRadDriver(int Number_stream, int Number_stokes,
                       BrdfType Surface_type, bool Tms_correction,
                       bool Pure_nadir, const PsMode ps_mode)
  : nstream(Number_stream), nstokes(Number_stokes), surface_type_(Surface_type),
    use_tms_correction(Tms_correction), pure_nadir(Pure_nadir)
{
  // There seems to a bug in l_rad if nstokes = 4,
  // it will not compute the third stokes value,
  // so for now the maximum value is 3
  range_check(nstokes, 1, 4);

  initialize(ps_mode);
}

void LRadDriver::surface_type(BrdfType stype)
{
  const int surftype = std::to_underlying(stype);
  lr_update_surftype(&surftype, &l_rad_struct);
  surface_type_ = stype;
}

//-----------------------------------------------------------------------
/// Finish up initialization.
//-----------------------------------------------------------------------

void LRadDriver::initialize(const PsMode ps_mode)
{
  range_min_check(nstream, 1);

  // Determine which pseudo-spherical mode to use based on the zenith angle
  // ie, how close are we to nadir, or use preset value
  set_ps_mode(ps_mode);

  // Initially we are not using jacobians until linear inputs are setup
  need_jacobians_i = 0;

  const int surftype = std::to_underlying(surface_type_);
  lr_init(&nstream, &nstokes, &surftype, &l_rad_struct);
}

//-----------------------------------------------------------------------
/// Destructor
//-----------------------------------------------------------------------

LRadDriver::~LRadDriver()
{
  lr_cleanup(&l_rad_struct);
}

//-----------------------------------------------------------------------
/// Update the altitude information. This can change the number of
/// layers if desired.
//-----------------------------------------------------------------------

void LRadDriver::setup_geometry(Array<double, 1> alt, double sza, double zen,
                                double azm) const
{
  int nlayer = alt.rows() - 1;

  double radius_km = OldConstant::wgs84_a.convert(units::km).value;

  init_l_rad(&l_rad_struct, &sza, &zen, &azm, alt.dataFirst(), &radius_km,
             &nlayer, &regular_ps, &enhanced_ps, &pure_nadir);
  check_status();
}

//-----------------------------------------------------------------------
/// Throw if l_rad's last geometry calculation failed.
//-----------------------------------------------------------------------

void LRadDriver::check_status() const
{
  bool fail = false;
  const int len = 204;
  std::string text(static_cast<std::size_t>(len), ' ');
  lr_status(&l_rad_struct, &fail, &len, text.data());
  if(fail) {
    text.erase(text.find_last_not_of(' ') + 1);
    Exception e;
    e << "l_rad could not calculate the geometry: " << text;
    throw e;
  }
}

//-----------------------------------------------------------------------
/// Calculate the z matrix. This does the full calculation, and is
/// somewhat expensive to call.
///
/// Must be called after setup_geometry since this calculation uses
/// geometry values setup from it.
//-----------------------------------------------------------------------

ArrayAd<double, 2> LRadDriver::z_matrix(const ArrayAd<double, 3>& pf) const
{
  int nlayer = pf.cols();
  int natm_jac = pf.number_variable();

  ArrayAd<double, 2> zmat(nlayer, nstokes, natm_jac);
  zmat.value().reference(
      Array<double, 2>(nlayer, nstokes, ColumnMajorArray<2>()));
  zmat.jacobian().reference(
      Array<double, 3>(nlayer, nstokes, natm_jac, ColumnMajorArray<3>()));
  Array<double, 3> pf_col_major(to_fortran(pf.value()));
  Array<double, 4> l_pf_col_major(to_fortran(pf.jacobian()));
  int nmom = pf.rows() - 1;
  calc_z(&l_rad_struct, &nlayer, &nstokes, &nmom, &natm_jac,
         pf_col_major.dataFirst(), l_pf_col_major.dataFirst(),
         zmat.value().dataFirst(), zmat.jacobian().dataFirst());
  return zmat;
}

void LRadDriver::setup_surface_params(const Array<double, 1>& surface_param)
{
  // What l_rad reads: the albedo; wind speed, refractive index, albedo and
  // shadow flag of Cox-Munk; the five of the vegetation and soil BPDFs
  const int needed =
      (surface_type_ == LAMBERTIAN ? 1 : (surface_type_ == COXMUNK ? 4 : 5));
  if(surface_param.rows() < needed) {
    Exception e;
    e << "l_rad needs " << needed << " surface parameters for surface type "
      << std::to_underlying(surface_type_) << ", there are "
      << surface_param.rows();
    throw e;
  }
  if(surface_param_f.rows() != surface_param.rows()) {
    surface_param_f.reference(
        Array<double, 1>(surface_param.rows(), ColumnMajorArray<1>()));
  }
  surface_param_f = surface_param;
}

void LRadDriver::setup_optical_inputs(const Array<double, 1>& od,
                                      const Array<double, 1>& ssa,
                                      const Array<double, 3>& pf,
                                      const Array<double, 2>& zmat)
{

  if(tau_f.rows() != od.rows()) {
    tau_f.reference(Array<double, 1>(od.shape(), ColumnMajorArray<1>()));
  }
  tau_f = od;

  if(omega_f.rows() != ssa.rows()) {
    omega_f.reference(Array<double, 1>(ssa.shape(), ColumnMajorArray<1>()));
  }
  omega_f = ssa;

  if(pf_f.rows() != pf.rows() or pf_f.cols() != pf.cols() or
     pf_f.depth() != pf.depth()) {
    pf_f.reference(Array<double, 3>(pf.shape(), ColumnMajorArray<3>()));
  }
  pf_f = pf;

  if(zmat_f.rows() != zmat.rows() or zmat_f.cols() != zmat.cols()) {
    zmat_f.reference(Array<double, 2>(zmat.shape(), ColumnMajorArray<2>()));
  }
  zmat_f = zmat;

  // Calculate factor needed for TMS correction. This is the
  // correction needed when we are combining with a multi-scattering
  // Corrects for errors due to delta-M scaling in intensity RT.
  // Compute single scattering using ALL themoments of the phase function
  // but using the truncated phase function to compute the multiple scattering
  // contribution.
  //
  // If we aren't using an underlying multiscattering RT, then this
  // should be zero.
  int tms_nmom = 2 * nstream;

  if(fscale_f.rows() != od.rows()) {
    fscale_f.reference(Array<double, 1>(od.shape(), ColumnMajorArray<1>()));
  }

  if(use_tms_correction && tms_nmom < pf.rows()) {
    fscale_f = pf(tms_nmom, Range::all(), 0) / (2 * tms_nmom + 1);
  } else {
    fscale_f = 0;
  }
}

void LRadDriver::clear_linear_inputs()
{
  // We no longer need jacobians
  need_jacobians_i = 0;

  // These need to be resized to what the fortran interface is expecting
  // Also zero them out
  if(jac_atm_f.rows() != number_stokes() or jac_atm_f.cols() != tau_f.rows()) {
    jac_atm_f.resize(number_stokes(), tau_f.rows(), 1);
  }
  jac_atm_f = 0;

  if(jac_surf_f.rows() != number_stokes() or
     jac_surf_f.cols() != surface_param_f.rows()) {
    jac_surf_f.resize(number_stokes(), surface_param_f.rows());
  }
  jac_surf_f = 0;

  if(l_tau_f.rows() != tau_f.rows()) {
    l_tau_f.resize(tau_f.rows(), 1);
  }
  l_tau_f = 0;

  if(l_omega_f.rows() != omega_f.rows()) {
    l_omega_f.resize(omega_f.rows(), 1);
  }
  l_omega_f = 0;

  if(l_pf_f.rows() != pf_f.rows() or l_pf_f.cols() != pf_f.cols() or
     l_pf_f.depth() != pf_f.depth()) {
    l_pf_f.reference(Array<double, 4>(pf_f.rows(), pf_f.cols(), pf_f.depth(), 1,
                                      ColumnMajorArray<4>()));
  }
  l_pf_f = 0;

  if(l_zmat_f.rows() != zmat_f.rows() or l_zmat_f.cols() != zmat_f.cols()) {
    l_zmat_f.resize(zmat_f.rows(), zmat_f.cols(), 1);
  }
  l_zmat_f = 0;

  if(l_fscale_f.rows() != fscale_f.rows()) {
    l_fscale_f.resize(fscale_f.rows(), 1);
  }
  l_fscale_f = 0;
}

void LRadDriver::setup_linear_inputs(const ArrayAd<double, 1>& od,
                                     const ArrayAd<double, 1>& ssa,
                                     const ArrayAd<double, 3>& pf,
                                     const ArrayAd<double, 2>& zmat)
{
  // Flag that we will be requesting jacobians
  need_jacobians_i = 1;

  int natm_jac = std::max(
      {pf.number_variable(), od.number_variable(), ssa.number_variable()});

  // Initialize output variables for jacobians
  if(jac_atm_f.rows() != number_stokes() or jac_atm_f.cols() != od.rows() or
     jac_atm_f.depth() != natm_jac) {
    jac_atm_f.reference(Array<double, 3>(number_stokes(), od.rows(), natm_jac,
                                         ColumnMajorArray<3>()));
  }

  if(jac_surf_f.rows() != number_stokes() or
     jac_surf_f.cols() != surface_param_f.rows()) {
    jac_surf_f.reference(Array<double, 2>(
        number_stokes(), surface_param_f.rows(), ColumnMajorArray<2>()));
  }

  // Copy over input jacobian arrays
  if(l_tau_f.rows() != od.jacobian().rows() or
     l_tau_f.cols() != od.jacobian().cols()) {
    l_tau_f.reference(
        Array<double, 2>(od.jacobian().shape(), ColumnMajorArray<2>()));
  }
  l_tau_f = od.jacobian();

  if(l_omega_f.rows() != ssa.jacobian().rows() or
     l_omega_f.cols() != ssa.jacobian().cols()) {
    l_omega_f.reference(
        Array<double, 2>(ssa.jacobian().shape(), ColumnMajorArray<2>()));
  }
  l_omega_f = ssa.jacobian();

  if(l_pf_f.rows() != pf.jacobian().rows() or
     l_pf_f.cols() != pf.jacobian().cols() or
     l_pf_f.depth() != pf.jacobian().depth() or
     l_pf_f.extent(fourthDim) != pf.jacobian().extent(fourthDim)) {
    l_pf_f.reference(
        Array<double, 4>(pf.jacobian().shape(), ColumnMajorArray<4>()));
  }
  l_pf_f = pf.jacobian();

  if(l_zmat_f.rows() != zmat.jacobian().rows() or
     l_zmat_f.cols() != zmat.jacobian().cols() or
     l_zmat_f.depth() != zmat.jacobian().depth()) {
    l_zmat_f.reference(
        Array<double, 3>(zmat.jacobian().shape(), ColumnMajorArray<3>()));
  }
  l_zmat_f = zmat.jacobian();

  // Calculate factor needed for TMS correction. This is the
  int tms_nmom = 2 * nstream;
  Range ra(Range::all());

  if(l_fscale_f.rows() != od.rows() or l_fscale_f.cols() != natm_jac) {
    l_fscale_f.reference(
        Array<double, 2>(od.rows(), natm_jac, ColumnMajorArray<2>()));
  }

  if(use_tms_correction && tms_nmom < pf.rows()) {
    l_fscale_f = pf.jacobian()(tms_nmom, ra, 0, ra) / (2 * tms_nmom + 1);
  } else {
    l_fscale_f = 0;
  }
}

/// Check that inputs to RT methods are allocated and sized correctly
void LRadDriver::check_rt_inputs()
{
  if(surface_param_f.rows() == 0) {
    throw Exception("surface_param_f not allocated");
  }

  if(tau_f.rows() == 0) {
    throw Exception("tau_f not allocated");
  }

  if(omega_f.rows() == 0) {
    throw Exception("omega_f not allocated");
  }

  if(zmat_f.rows() == 0) {
    throw Exception("zmat_f not allocated");
  }

  if(fscale_f.rows() == 0) {
    throw Exception("fscale_f not allocated");
  }

  if(need_jacobians_i == 1) {
    if(l_tau_f.rows() == 0) {
      throw Exception("l_tau_f not allocated");
    }

    if(l_omega_f.rows() == 0) {
      throw Exception("l_omega_f not allocated");
    }

    if(l_zmat_f.rows() == 0) {
      throw Exception("l_zmat_f not allocated");
    }

    if(l_fscale_f.rows() == 0) {
      throw Exception("l_fscale_f not allocated");
    }

    if(jac_atm_f.rows() == 0) {
      throw Exception("jac_atm_f not allocated");
    }

    if(jac_surf_f.rows() == 0) {
      throw Exception("jac_surf_f not allocated");
    }
  }
}

void LRadDriver::calculate_first_order()
{
  check_rt_inputs();

  if(stokes_val_f.rows() != number_stokes()) {
    stokes_val_f.reference(
        Array<double, 1>(number_stokes(), ColumnMajorArray<1>()));
  }

  // Dump r1 value directly into stokes_val array
  Array<double, 1> r1(stokes_val_f);

  int nlayer = tau_f.rows();
  int nspars = surface_param_f.rows();
  int natm_jac = jac_atm_f.depth();

  l_rad_first_driver(
      &l_rad_struct, &nlayer, &natm_jac, &nstokes, tau_f.dataFirst(),
      l_tau_f.dataFirst(), omega_f.dataFirst(), l_omega_f.dataFirst(),
      zmat_f.dataFirst(), l_zmat_f.dataFirst(), fscale_f.dataFirst(),
      l_fscale_f.dataFirst(), surface_param_f.dataFirst(), &nspars,
      &need_jacobians_i, r1.dataFirst(), jac_atm_f.dataFirst(),
      jac_surf_f.dataFirst());
  check_status();
}

void LRadDriver::calculate_second_order()
{
  check_rt_inputs();

  if(stokes_val_f.rows() != number_stokes()) {
    stokes_val_f.reference(
        Array<double, 1>(number_stokes(), ColumnMajorArray<1>()));
  }

  // Only require pf_f to not be size of 0 for second order calculations
  if(pf_f.rows() == 0) {
    throw Exception("pf_f not allocated");
  }

  if(need_jacobians_i == 1) {
    if(l_pf_f.rows() == 0) {
      throw Exception("l_pf_f not allocated");
    }
  }

  if(stokes_val_f.rows() != number_stokes()) {
    stokes_val_f.reference(
        Array<double, 1>(number_stokes(), ColumnMajorArray<1>()));
  }

  int nscatt = pf_f.depth();
  int nlayer = tau_f.rows();

  int nmom = 2 * nstream;
  int nspars = surface_param_f.rows();
  int natm_jac = jac_atm_f.depth();

  Range ra(Range::all());

  // We only supply nstream coefficients to l_rad_second, so that is
  // essentially the number of effective coefficients
  Array<int, 1> neff_coefs(nlayer, ColumnMajorArray<1>());
  neff_coefs = nmom - 1;

  Array<double, 1> r2(number_stokes(), ColumnMajorArray<1>());
  Array<double, 2> ls_r2(number_stokes(), nspars, ColumnMajorArray<2>());
  Array<double, 3> l_r2(number_stokes(), nlayer, natm_jac,
                        ColumnMajorArray<3>());
  double icorr;
  Array<double, 1> ls_icorr(nspars);
  Array<double, 2> l_icorr(nlayer, natm_jac, ColumnMajorArray<2>());

  // Use only the parts of the phase function expected by l_rad_second
  // for coeffs variables.
  // But pf_f might have less than 2 * nstream moments if this is a rayleigh only
  // case. So ensure we don't try and read from pf_f beyond the end of the array.
  // Initialize any remaining entries to zero.
  int num_pf_copy = min(nmom, pf_f.rows());

  Array<double, 3> coefs_f(nmom, pf_f.cols(), pf_f.depth(),
                           ColumnMajorArray<3>());
  coefs_f(Range(0, num_pf_copy - 1), ra, ra) =
      pf_f(Range(0, num_pf_copy - 1), ra, ra);

  Array<double, 4> l_coefs_f(nmom, l_pf_f.cols(), l_pf_f.depth(),
                             l_pf_f.extent(fourthDim), ColumnMajorArray<4>());
  l_coefs_f(Range(0, num_pf_copy - 1), ra, ra, ra) =
      l_pf_f(Range(0, num_pf_copy - 1), ra, ra, ra);

  if(num_pf_copy < nmom) {
    coefs_f(Range(num_pf_copy, nmom - 1), ra, ra) = 0.0;
    l_coefs_f(Range(num_pf_copy, nmom - 1), ra, ra, ra) = 0.0;
  }

  if(number_stokes() > 1)
    l_rad_second_driver(
        &l_rad_struct, &nlayer, &natm_jac, &nstokes, &nmom, &nscatt,
        tau_f.dataFirst(), l_tau_f.dataFirst(), omega_f.dataFirst(),
        l_omega_f.dataFirst(), surface_param_f.dataFirst(), &nspars,
        coefs_f.dataFirst(), l_coefs_f.dataFirst(), neff_coefs.dataFirst(),
        &need_jacobians_i, r2.dataFirst(), l_r2.dataFirst(), ls_r2.dataFirst(),
        &icorr, l_icorr.dataFirst(), ls_icorr.dataFirst());
  else
    l_rad_second_ionly_driver(
        &l_rad_struct, &nlayer, &natm_jac, &nmom, &nscatt, tau_f.dataFirst(),
        l_tau_f.dataFirst(), omega_f.dataFirst(), l_omega_f.dataFirst(),
        surface_param_f.dataFirst(), &nspars, coefs_f.dataFirst(),
        l_coefs_f.dataFirst(), neff_coefs.dataFirst(), &need_jacobians_i,
        &icorr, l_icorr.dataFirst(), ls_icorr.dataFirst());

  // Second order calculation is split into parts, combine into how
  // they influence the stokes array and jacobians
  stokes_val_f(0) += icorr;

  if(need_jacobians_i == 1) {
    jac_surf_f(0, ra) += ls_icorr;
    jac_atm_f(0, ra, ra) += l_icorr;
  }
  // Handle polarization part
  if(number_stokes() > 1) {
    Range rpol(1, number_stokes() - 1);
    stokes_val_f(rpol) += r2(rpol);
    if(need_jacobians_i == 1) {
      jac_surf_f(rpol, ra) += ls_r2(rpol, ra);
      jac_atm_f(rpol, ra, ra) += l_r2(rpol, ra, ra);
    }
  }
}

Array<double, 1> LRadDriver::stokes() const
{
  if(stokes_val_f.rows() != number_stokes()) {
    stokes_val_f.reference(
        Array<double, 1>(number_stokes(), ColumnMajorArray<1>()));
  }

  return stokes_val_f;
}

Array<double, 3> LRadDriver::atmospheric_jacobian() const
{
  if(jac_atm_f.rows() == 0) {
    throw Exception("Atmospheric jacobians array has not yet been allocated. "
                    "Set up linear inputs first.");
  }

  return jac_atm_f;
}

Array<double, 2> LRadDriver::surface_jacobian() const
{
  if(jac_surf_f.rows() == 0) {
    throw Exception("Surface jacobians array has not yet been allocated. Set "
                    "up linear inputs first.");
  }

  return jac_surf_f;
}

void LRadDriver::print(std::ostream& Os, [[maybe_unused]] bool Short_form) const
{
  Os << "LRadDriver:\n";
  Os << "  Number stream: " << nstream << "\n"
     << "  Number stokes: " << nstokes << "\n"
     << "  Surface type: " << std::to_underlying(surface_type_) << "\n"
     << "  Use TMS Correction: " << (use_tms_correction ? "True\n" : "False\n")
     << "  Pure nadir mode: " << (pure_nadir ? "True" : "False") << "\n";
}
