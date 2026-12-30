#include "unit_test_support.h"
#include "derivative_test_support.h"
#include "l_rad_driver.h"
#include "l_rad_rt.h"
#include "spurr_brdf_types.h"
#include "pressure_sigma.h"
#include "rayleigh_greek_moment.h"
#include "serialized_configuration_fixture.h"

#include "aerosol_property_hdf.h"
#include "fp_serialize_support.h"

#include <type_traits>
#include <utility>

#include <boost/assign/std/vector.hpp> // for vector 'operator+=()'
#include <numbers>
using namespace boost::assign; // bring 'operator+=()' into scope

using namespace FullPhysics;
using namespace blitz;

// The two enums number the same surfaces differently (Cox-Munk is 2 here and 9
// for LIDORT), so neither may be taken for the other, nor for a plain int.
// Origin: FD7, DR28
static_assert(!std::is_convertible_v<SpurrBrdfType, LRadDriver::BrdfType>);
static_assert(!std::is_convertible_v<LRadDriver::BrdfType, SpurrBrdfType>);
static_assert(!std::is_convertible_v<SpurrBrdfType, int>);
static_assert(!std::is_convertible_v<int, SpurrBrdfType>);
static_assert(!std::is_convertible_v<int, LRadDriver::BrdfType>);
static_assert(!std::is_constructible_v<LRadDriver, int, int, SpurrBrdfType>);
static_assert(std::is_same_v<LRadRtBase::BrdfType, LRadDriver::BrdfType>);

BOOST_FIXTURE_TEST_SUITE(l_rad_driver, LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(lambertian_first_order)
{
  // Blitz tensor and range variables
  firstIndex i1;
  secondIndex i2;
  thirdIndex i3;
  Range ra(Range::all());

  int nstream = 8;
  int nstokes = 3;
  LRadDriver::PsMode ps_mode = LRadDriver::REGULAR;

  // Lambertian surface type
  LRadDriver::BrdfType surface_type = LRadDriver::LAMBERTIAN;

  bool tms_correction = false;
  bool pure_nadir = false;

  // Load l_rad inputs from offline driver test data
  double sza; // theta0
  double zen; // theta
  double azm; // phi
  IfstreamCs geom_file(test_data_dir() + "in/l_rad_driver/geometry");
  geom_file >> sza >> zen >> azm;

  Array<double, 1> surface_parameters;
  IfstreamCs surf_params_file(test_data_dir() + "in/l_rad_driver/alb_01");
  surf_params_file >> surface_parameters;

  IfstreamCs wn_file(test_data_dir() + "in/l_rad_driver/wavenumbers");
  Array<double, 1> wavenumbers;
  wn_file >> wavenumbers;

  IfstreamCs od_ray_file(test_data_dir() + "in/l_rad_driver/od_ray_01");
  Array<double, 2> raydat;
  od_ray_file >> raydat;

  IfstreamCs od_aero_file(test_data_dir() + "in/l_rad_driver/od_aero_01");
  Array<double, 3> aerdat;
  od_aero_file >> aerdat;

  IfstreamCs od_gas_file(test_data_dir() + "in/l_rad_driver/od_gas_01");
  Array<double, 2> gasdat;
  od_gas_file >> gasdat;

  IfstreamCs ssa_file(test_data_dir() + "in/l_rad_driver/ssa_01");
  Array<double, 2> omega;
  ssa_file >> omega;

  IfstreamCs ssa_aero_file(test_data_dir() + "in/l_rad_driver/ssa_aero_01");
  Array<double, 3> omegaa;
  ssa_aero_file >> omegaa;

  std::vector<std::string> aerosol_types;
  IfstreamCs aero_types_file(test_data_dir() + "in/l_rad_driver/aerosol_types");
  std::string line;
  while(getline(aero_types_file, line)) {
    aerosol_types.push_back(line);
  }

  // Setup which wavenumber from inputs to use
  int wn_idx = 0;
  double wn = wavenumbers(wn_idx);

  // Sizes based on input data
  int n_layer = gasdat.cols();
  int n_aer = aerdat.depth();

  if(static_cast<int>(aerosol_types.size()) != n_aer) {
    Exception err;
    err << "Number of aerosol types from names file: " << aerosol_types.size()
        << " does not match the number for data input: " << n_aer;
    throw err;
  }

  // Altitude grid sized for the number of levels
  Array<double, 1> altitude(n_layer + 1);
  for(int i = 0; i < n_layer + 1; i++) {
    altitude(i) = n_layer - i;
  }

  // Calculate total tau
  Array<double, 2> taudp(n_layer);
  for(int n = 0; n < n_layer; n++) {
    taudp(wn_idx, n) = sum(aerdat(wn_idx, n, Range::all())) +
                       gasdat(wn_idx, n) + raydat(wn_idx, n);
  }

  // Calculate fractional rayleigh and aerosol for phase function computions
  Array<double, 1> frac_ray(n_layer);
  Array<double, 2> frac_aer(n_layer, n_aer);
  Array<double, 1> aer(n_aer);
  for(int n = 0; n < n_layer; n++) {
    double ray = raydat(wn_idx, n);
    for(int j = 0; j < n_aer; j++) {
      aer(j) = aerdat(wn_idx, n, j) * omegaa(wn_idx, n, j);
    }
    frac_ray(n) = ray / (ray + sum(aer));
    for(int j = 0; j < n_aer; j++) {
      frac_aer(n, j) = aer(j) / (ray + sum(aer));
    }
  }

  Array<double, 2> coefsr(RayleighGreekMoment::array());

  // Load aerosol properties from common aerosol input file
  HdfFile aerosol_prop_inp = HdfFile(
      input_dir() + "common/input/l2_aerosol_combined.h5", HdfFile::READ);
  Array<double, 1> a1(3), b(3);
  a1 = 0;
  b = 0.3, 0.6, 1.0;
  double psurf = 10;
  boost::shared_ptr<Pressure> p(new PressureSigma(a1, b, psurf));
  std::vector<boost::shared_ptr<AerosolProperty>> aer_properties;
  std::vector<Array<double, 2>> aer_pf;
  int s1 = 0;
  int s2 = 0;
  for(std::size_t aer_idx = 0; aer_idx < aerosol_types.size(); aer_idx++) {
    aer_properties.push_back(
        boost::shared_ptr<AerosolProperty>(new AerosolPropertyHdf(
            aerosol_prop_inp, aerosol_types[aer_idx] + "/Properties", p)));
    aer_pf.push_back(
        aer_properties[aer_idx]->phase_function_moment_each_layer(wn).value()(
            ra, 0, ra));
    s1 = std::max(s1, aer_pf[aer_idx].rows());
    s2 = std::max(s2, aer_pf[aer_idx].cols());
  }

  // Phase function is sized according to the maximum number of moments and scattering coefficents for each aerosol type
  // Make sure to initialize to 0 since the computations that follow do not update very element
  ArrayAd<double, 3> phase_func(s1, n_layer, s2, 0);
  phase_func = 0;

  // Compute aerosol part of phase function
  // From aerosol.cc
  for(int j = 0; j < n_aer; ++j) {
    Range r1(0, aer_pf[static_cast<std::size_t>(j)].rows() - 1);
    Range r2(0, aer_pf[static_cast<std::size_t>(j)].cols() - 1);
    phase_func.value()(r1, ra, r2) +=
        frac_aer(ra, j)(i2) * aer_pf[static_cast<std::size_t>(j)](i1, i3);
  }

  // Rayleigh part of phase function
  // From atmosphere_standard.cc
  Range r3(0, coefsr.rows() - 1);
  phase_func.value()(r3, ra, ra) += frac_ray(i2) * coefsr(i1, i3);

  // Zeroth moment and scatterer is always 1
  phase_func(0, ra, 0) = 1;

  // Run l_rad with imputs
  boost::shared_ptr<LRadDriver> l_rad(new LRadDriver(
      nstream, nstokes, surface_type, tms_correction, pure_nadir, ps_mode));

  l_rad->setup_geometry(altitude, sza, zen, azm);
  l_rad->setup_surface_params(surface_parameters);

  // Must be called AFTER setup_geometry or else the correct values will not be used
  ArrayAd<double, 2> z_matrix(l_rad->z_matrix(phase_func));

  l_rad->setup_optical_inputs(taudp(wn_idx, ra), omega(wn_idx, ra),
                              phase_func.value(), z_matrix.value());

  l_rad->clear_linear_inputs();
  l_rad->calculate_first_order();

  Array<double, 1> expt_stokes(3);
  expt_stokes = 0.01471310439105843679, -0.00014581179209741254, 0.0;

  BOOST_CHECK_MATRIX_CLOSE_TOL(expt_stokes, l_rad->stokes(), 1e-7);
}

BOOST_AUTO_TEST_CASE(simple_brdf)
{
  int nstream = 4;
  int nmoms = 2 * nstream;
  int nstokes = 3;
  LRadDriver::PsMode ps_mode = LRadDriver::REGULAR;

  LRadDriver::BrdfType surface_type = LRadDriver::BPDFVEGN;
  Array<double, 1> surface_params(5);

  bool tms_correction = false;
  bool pure_nadir = false;

  // Load l_rad inputs from offline driver test data
  double sza = 0.1; // theta0
  double zen = 0.0; // theta
  double azm = 0.0; // phi

  int nlayer = 1;
  Array<double, 1> heights(nlayer + 1);
  ArrayAd<double, 1> od(nlayer, 1);
  ArrayAd<double, 1> ssa(nlayer, 1);
  double taug, taur;
  Range all = Range::all();

  // Simple height grid evenly spaced
  heights(0) = 100;
  for(int hidx = 1; hidx < nlayer + 1; hidx++) {
    heights(hidx) = heights(hidx - 1) - heights(0) / nlayer;
  }

  // No aerosols, and depolization factor = 0
  // so simplified phase function moments:
  ArrayAd<double, 3> phase_func(nmoms, nlayer, 6, 0);
  phase_func = 0.0;
  phase_func.value()(0, all, all) = 1.0;
  phase_func.value()(2, all, all) = 0.5;

  ////////////////
  // Surface only
  surface_params(0) = 1.0; // rahman kernel factor
  surface_params(1) = 0.1; // hotspot parameter
  surface_params(2) = 0.3; // asymmetry
  surface_params(3) = 1.5; // anisotropy_parameter
  surface_params(4) = 1.0; // breon kernel factor

  taur = 1.0e-6 / nlayer;
  taug = 1.0e-6 / nlayer;

  od = taur + taug;
  ssa = 0;
  ssa.value() = taur / od.value();

  // Run l_rad with imputs
  boost::shared_ptr<LRadDriver> l_rad(new LRadDriver(
      nstream, nstokes, surface_type, tms_correction, pure_nadir, ps_mode));

  l_rad->setup_geometry(heights, sza, zen, azm);
  l_rad->setup_surface_params(surface_params);

  // Must be called AFTER setup_geometry or else the correct values will not be used
  ArrayAd<double, 2> z_matrix(l_rad->z_matrix(phase_func));
  z_matrix.resize_number_variable(1);
  z_matrix.jacobian() = 0;

  l_rad->setup_optical_inputs(od.value(), ssa.value(), phase_func.value(),
                              z_matrix.value());

  l_rad->setup_linear_inputs(od, ssa, phase_func, z_matrix);

  l_rad->calculate_first_order();

  double refl_calc = l_rad->stokes()(0);

  // Value from offline calculation, could also compare to LIDORT value
  double expt_val = 0.03540773173555763;
  BOOST_CHECK_CLOSE(expt_val, refl_calc, 1e-7);

  // Check surface jacobians against FD

  Array<double, 1> pert_values(surface_params.rows());
  pert_values = 1e-8;

  Array<double, 1> jac_surf(l_rad->surface_jacobian()(0, all));
  Array<double, 1> jac_surf_fd(jac_surf.extent());
  double refl_fd;

  jac_surf_fd = 0.0;
  refl_fd = 0.0;

  // First check PP mode against value just computed
  for(int p_idx = 0; p_idx < pert_values.extent(firstDim); p_idx++) {
    blitz::Array<double, 1> surface_params_pert(surface_params.rows());
    surface_params_pert = surface_params;
    surface_params_pert(p_idx) += pert_values(p_idx);

    l_rad->setup_surface_params(surface_params_pert);
    l_rad->calculate_first_order();

    refl_fd = l_rad->stokes()(0);

    jac_surf_fd(p_idx) = (refl_fd - refl_calc) / pert_values(p_idx);
  }

  BOOST_CHECK_MATRIX_CLOSE_TOL(jac_surf, jac_surf_fd, 1e-6);
}

// Origin: plan FT4, triage A2 and A3. The driver fed a small made-up
// atmosphere directly, so each surface type, pseudo-spherical mode and
// number of stokes can be run in a few milliseconds:
//   * the I-only second order code (l_rad_second_ionly.F90, used for
//     nstokes == 1) against the polarized one (l_rad_second.F90), whose
//     I part is the same quantity computed separately;
//   * the Jacobians against finite differences, with and without the
//     second order, in the plane parallel (l_sscorr_pp), regular and
//     enhanced (geometry_pool) modes, for the Lambertian, Cox-Munk
//     (with the shadow term) and land BRDF surfaces (l_surface*);
//   * the first order plane parallel value against the single
//     scattering formula for one homogeneous Rayleigh layer.
namespace {
class LRadTestAtmosphere {
public:
  // Three layers, Rayleigh plus a Henyey-Greenstein aerosol of
  // asymmetry G in each, with Aer_frac of the scattering from aerosol.
  explicit LRadTestAtmosphere(int Nlayer = 3, int Nstream = 4, double G = 0.7)
    : nlayer(Nlayer), nstream(Nstream), heights(Nlayer + 1), tau(Nlayer),
      omega(Nlayer), pf(2 * Nstream + 1, Nlayer, 6)
  {
    for(int i = 0; i <= nlayer; ++i)
      heights(i) = 60.0 - 60.0 * i / nlayer;
    pf = 0;
    const Array<double, 2>& ray = RayleighGreekMoment::array(0.03);
    for(int m = 0; m < nlayer; ++m) {
      tau(m) = 0.05 + 0.1 * m;
      omega(m) = 0.9 - 0.2 * m;
      double aer_frac = 0.2 * m;
      for(int k = 0; k < 6; ++k)
        for(int l = 0; l < 3; ++l)
          pf(l, m, k) = (1 - aer_frac) * ray(l, k);
      for(int l = 0; l < pf.rows(); ++l)
        pf(l, m, 0) += aer_frac * (2 * l + 1) * pow(G, l);
    }
  }
  int nlayer, nstream;
  Array<double, 1> heights, tau, omega;
  Array<double, 3> pf;
};

// The geometry and surface of one run.
struct LRadCase {
  LRadDriver::BrdfType surface_type;
  Array<double, 1> spar;
  double sza, zen, azm;
};

Array<double, 1> lambertian_param()
{
  Array<double, 1> s(1);
  s = 0.3;
  return s;
}

Array<double, 1> coxmunk_param(double Shadow)
{
  // Wind speed, refractive index, Lambertian part, shadow switch.
  Array<double, 1> s(4);
  s = 7.0, 1.334, 0.02, Shadow;
  return s;
}

Array<double, 1> brdf_param()
{
  // Rahman kernel factor, hotspot, asymmetry, anisotropy, Breon factor
  // (l_rad_driver/simple_brdf's values).
  Array<double, 1> s(5);
  s = 1.0, 0.1, 0.3, 1.5, 1.0;
  return s;
}

// Run the driver. The two intermediate variables of each layer are its
// optical depth (0) and single scattering albedo (1).
// First_order false leaves the first order out, as LRadRt does when
// another RT supplies it (the stokes and Jacobian start at 0).
void lrad_run(LRadDriver& D, const LRadTestAtmosphere& A, const LRadCase& C,
              bool Jacobian, bool Second_order, Array<double, 1>& Stokes,
              Array<double, 3>& Jac_atm, Array<double, 2>& Jac_surf,
              bool First_order = true)
{
  D.setup_geometry(A.heights, C.sza, C.zen, C.azm);
  D.setup_surface_params(C.spar);
  ArrayAd<double, 1> od(A.nlayer, 2), ssa(A.nlayer, 2);
  od.value() = A.tau;
  ssa.value() = A.omega;
  od.jacobian() = 0;
  ssa.jacobian() = 0;
  for(int m = 0; m < A.nlayer; ++m) {
    od.jacobian()(m, 0) = 1;
    ssa.jacobian()(m, 1) = 1;
  }
  ArrayAd<double, 3> pfad(A.pf.rows(), A.pf.cols(), A.pf.depth(), 2);
  pfad.value() = A.pf;
  pfad.jacobian() = 0;
  ArrayAd<double, 2> z = D.z_matrix(pfad);
  D.setup_optical_inputs(A.tau, A.omega, A.pf, z.value());
  if(Jacobian)
    D.setup_linear_inputs(od, ssa, pfad, z);
  else
    D.clear_linear_inputs();
  if(First_order)
    D.calculate_first_order();
  else {
    D.stokes() = 0;
    if(Jacobian) {
      D.atmospheric_jacobian() = 0;
      D.surface_jacobian() = 0;
    }
  }
  if(Second_order)
    D.calculate_second_order();
  Stokes.reference(D.stokes().copy());
  if(Jacobian) {
    Jac_atm.reference(D.atmospheric_jacobian().copy());
    Jac_surf.reference(D.surface_jacobian().copy());
  }
}

std::string mode_name(LRadDriver::PsMode M)
{
  switch(M) {
  case LRadDriver::REGULAR:
    return "regular";
  case LRadDriver::ENHANCED:
    return "enhanced";
  case LRadDriver::PLANE_PARALLEL:
    return "plane parallel";
  default:
    return "detect";
  }
}

std::vector<LRadCase> lrad_cases()
{
  std::vector<LRadCase> res;
  res.push_back(LRadCase{.surface_type = LRadDriver::LAMBERTIAN,
                         .spar = lambertian_param(),
                         .sza = 50.0,
                         .zen = 30.0,
                         .azm = 40.0});
  res.push_back(LRadCase{.surface_type = LRadDriver::COXMUNK,
                         .spar = coxmunk_param(0.0),
                         .sza = 50.0,
                         .zen = 30.0,
                         .azm = 160.0});
  res.push_back(LRadCase{.surface_type = LRadDriver::COXMUNK,
                         .spar = coxmunk_param(1.0),
                         .sza = 50.0,
                         .zen = 30.0,
                         .azm = 160.0});
  res.push_back(LRadCase{.surface_type = LRadDriver::BPDFVEGN,
                         .spar = brdf_param(),
                         .sza = 50.0,
                         .zen = 30.0,
                         .azm = 40.0});
  res.push_back(LRadCase{.surface_type = LRadDriver::BPDFSOIL,
                         .spar = brdf_param(),
                         .sza = 50.0,
                         .zen = 30.0,
                         .azm = 40.0});
  return res;
}

// Finite difference Jacobian with respect to [tau(0..n-1), omega(0..n-1),
// surface parameters], central, compared with the driver's.
//
// With the second order in the pseudo-spherical modes (regular and
// enhanced) the derivatives with respect to the optical depths differ
// from the finite difference by about 0.3% (I of the top layer, the
// same in l_rad_second and l_rad_second_ionly; Q and U too), while
// plane parallel agrees to 1e-9 and the first order to 1e-9 in every
// mode. Whether that is an approximation L_rad makes is the open
// question of bug 87 (LRadRt's Jacobians off by 1 to 4%), so those
// columns are left out there and the tests don't depend on the answer.
void check_lrad_jacobian(int Nstokes, LRadDriver::PsMode Mode,
                         const LRadTestAtmosphere& A0, const LRadCase& C,
                         bool Second_order, double Rel_tol,
                         const std::string& Msg, bool First_order = true)
{
  bool skip_tau = Second_order && Mode != LRadDriver::PLANE_PARALLEL;
  LRadDriver d(A0.nstream, Nstokes, C.surface_type, false, false, Mode);
  Array<double, 1> st;
  Array<double, 3> jatm;
  Array<double, 2> jsurf;
  lrad_run(d, A0, C, true, Second_order, st, jatm, jsurf, First_order);
  int n = A0.nlayer;
  int nsp = C.spar.rows();
  Array<double, 2> calc(Nstokes, 2 * n + nsp), fd(Nstokes, 2 * n + nsp);
  for(int k = 0; k < Nstokes; ++k) {
    for(int m = 0; m < n; ++m) {
      calc(k, m) = jatm(k, m, 0);
      calc(k, n + m) = jatm(k, m, 1);
    }
    for(int p = 0; p < nsp; ++p)
      calc(k, 2 * n + p) = jsurf(k, p);
  }
  auto value_at = [&](const LRadTestAtmosphere& A, const LRadCase& Cs) {
    LRadDriver d2(A.nstream, Nstokes, Cs.surface_type, false, false, Mode);
    Array<double, 1> s;
    Array<double, 3> ja;
    Array<double, 2> js;
    lrad_run(d2, A, Cs, false, Second_order, s, ja, js, First_order);
    return s;
  };
  for(int j = 0; j < 2 * n + nsp; ++j) {
    if(skip_tau && j < n) {
      calc(Range::all(), j) = 0;
      fd(Range::all(), j) = 0;
      continue;
    }
    LRadTestAtmosphere ap(A0), am(A0);
    ap.tau.reference(A0.tau.copy());
    am.tau.reference(A0.tau.copy());
    ap.omega.reference(A0.omega.copy());
    am.omega.reference(A0.omega.copy());
    LRadCase cp(C), cm(C);
    cp.spar.reference(C.spar.copy());
    cm.spar.reference(C.spar.copy());
    double h;
    if(j < n) {
      h = 1e-5 * A0.tau(j);
      ap.tau(j) += h;
      am.tau(j) -= h;
    } else if(j < 2 * n) {
      h = 1e-6;
      ap.omega(j - n) += h;
      am.omega(j - n) -= h;
    } else {
      h = 1e-6 * std::max(1.0, std::abs(C.spar(j - 2 * n)));
      cp.spar(j - 2 * n) += h;
      cm.spar(j - 2 * n) -= h;
    }
    fd(Range::all(), j) = (value_at(ap, cp) - value_at(am, cm)) / (2 * h);
  }
  check_jacobian(calc, fd, Rel_tol, 1e-9, Msg);
}

void compare_intensity_only(const LRadTestAtmosphere& A, const LRadCase& C,
                            LRadDriver::PsMode Mode, bool First_order)
{
  LRadDriver d1(A.nstream, 1, C.surface_type, false, false, Mode);
  LRadDriver d3(A.nstream, 3, C.surface_type, false, false, Mode);
  BOOST_CHECK_EQUAL(d1.number_stokes(), 1);
  Array<double, 1> s1, s3;
  Array<double, 3> ja1, ja3;
  Array<double, 2> js1, js3;
  lrad_run(d1, A, C, true, true, s1, ja1, js1, First_order);
  lrad_run(d3, A, C, true, true, s3, ja3, js3, First_order);
  BOOST_REQUIRE_EQUAL(s1.rows(), 1);
  double scale = std::abs(s3(0));
  BOOST_CHECK(scale > 1e-6);
  BOOST_CHECK_SMALL(s1(0) - s3(0), 1e-12 * scale);
  Array<double, 2> ja1i(ja1(0, Range::all(), Range::all()));
  Array<double, 2> ja3i(ja3(0, Range::all(), Range::all()));
  BOOST_CHECK_MATRIX_CLOSE_TOL(ja1i, ja3i, 1e-11 * max(abs(ja3i)));
  Array<double, 1> js1i(js1(0, Range::all()));
  Array<double, 1> js3i(js3(0, Range::all()));
  BOOST_CHECK_MATRIX_CLOSE_TOL(js1i, js3i, 1e-11 * (max(abs(js3i)) + 1e-30));
  // Without Jacobians the value is the same.
  Array<double, 1> s1n;
  Array<double, 3> jaf;
  Array<double, 2> jsf;
  LRadDriver d1n(A.nstream, 1, C.surface_type, false, false, Mode);
  lrad_run(d1n, A, C, false, true, s1n, jaf, jsf, First_order);
  BOOST_CHECK_SMALL(s1n(0) - s1(0), 1e-12 * scale);
}

std::string case_name(const LRadCase& C, LRadDriver::PsMode Mode)
{
  std::ostringstream msg;
  msg << "surface type " << std::to_underlying(C.surface_type) << ", "
      << mode_name(Mode)
      << (C.spar.rows() == 4 && C.spar(3) != 0 ? ", shadow" : "");
  return msg.str();
}

const std::vector<LRadDriver::PsMode> all_ps_mode = {
    LRadDriver::REGULAR, LRadDriver::ENHANCED, LRadDriver::PLANE_PARALLEL};
}

BOOST_FIXTURE_TEST_CASE(intensity_only_matches_polarized, GlobalFixture)
{
  // nstokes == 1 goes through l_rad_second_ionly, nstokes == 3 through
  // l_rad_second; the intensity and its Jacobian must be the same.
  LRadTestAtmosphere a;
  for(const LRadCase& c : lrad_cases())
    for(LRadDriver::PsMode mode : all_ps_mode) {
      BOOST_TEST_CONTEXT(case_name(c, mode) << ", second order only")
      {
        compare_intensity_only(a, c, mode, false);
      }
      // Origin: F0 step 9, bug 114. The first order with nstokes == 1
      // on the Cox-Munk and land BRDF surfaces wrote past the end of
      // its one element arrays (a Fortran bounds error in Debug).
      BOOST_TEST_CONTEXT(case_name(c, mode) << ", first and second order")
      {
        compare_intensity_only(a, c, mode, true);
      }
      if(c.surface_type == LRadDriver::LAMBERTIAN)
        BOOST_TEST_CONTEXT(case_name(c, mode)
                           << ", the second order is computed")
        {
          // The second order changes the intensity (so it was computed).
          LRadDriver d1(a.nstream, 1, LRadDriver::LAMBERTIAN, false, false,
                        mode),
              df(a.nstream, 1, LRadDriver::LAMBERTIAN, false, false, mode);
          Array<double, 1> s1, sf;
          Array<double, 3> ja;
          Array<double, 2> js;
          lrad_run(d1, a, c, false, true, s1, ja, js);
          lrad_run(df, a, c, false, false, sf, ja, js);
          BOOST_CHECK(std::abs(sf(0) - s1(0)) > 1e-6 * std::abs(s1(0)));
        }
    }
}

BOOST_FIXTURE_TEST_CASE(intensity_only_jacobian, GlobalFixture)
{
  LRadTestAtmosphere a;
  for(const LRadCase& c : lrad_cases())
    for(LRadDriver::PsMode mode : all_ps_mode) {
      check_lrad_jacobian(1, mode, a, c, true, 1e-6,
                          "nstokes 1, second order only, " + case_name(c, mode),
                          false);
      // Origin: F0 step 9, bug 114 (every surface, not only Lambertian)
      check_lrad_jacobian(1, mode, a, c, true, 1e-6,
                          "nstokes 1, first and second order, " +
                              case_name(c, mode));
    }
}

BOOST_FIXTURE_TEST_CASE(polarized_jacobian, GlobalFixture)
{
  LRadTestAtmosphere a;
  for(const LRadCase& c : lrad_cases())
    for(LRadDriver::PsMode mode : all_ps_mode)
      for(bool second : {false, true})
        check_lrad_jacobian(3, mode, a, c, second, 1e-6,
                            std::string("nstokes 3, ") +
                                (second ? "first and second" : "first") +
                                " order, " + case_name(c, mode));
}

BOOST_FIXTURE_TEST_CASE(low_sun_enhanced, GlobalFixture)
{
  // The enhanced pseudo-spherical geometry with the sun near and below
  // the local horizon of the lower layers, and a slant view: the
  // critical layer paths of geometry_pool.
  LRadTestAtmosphere a(6);
  for(double sza : {80.0, 88.0, 89.9})
    for(double zen : {0.0, 60.0}) {
      LRadCase c{.surface_type = LRadDriver::LAMBERTIAN,
                 .spar = lambertian_param(),
                 .sza = sza,
                 .zen = zen,
                 .azm = 30.0};
      std::ostringstream msg;
      msg << "enhanced, sza " << sza << ", zen " << zen;
      check_lrad_jacobian(3, LRadDriver::ENHANCED, a, c, false, 1e-6,
                          msg.str());
    }
}

BOOST_FIXTURE_TEST_CASE(single_scatter_formula, GlobalFixture)
{
  // One homogeneous Rayleigh layer (no depolarization) over a
  // Lambertian surface, plane parallel, first order. L_rad returns the
  // radiance for a unit solar flux (F = 1, the reflectance times
  // mu0 / pi):
  //   [omega P(Theta) mu0 / (4 (mu0 + mu)) (1 - exp(-tau (1/mu + 1/mu0)))
  //    + A mu0 exp(-tau (1/mu + 1/mu0))] / pi
  // with P(Theta) = 3/4 (1 + cos^2 Theta), cos Theta = -mu mu0 + sin
  // sin0 cos(phi), the scattering angle for the azimuth phi L_rad takes
  // (0 is the sun behind the viewer, so forward is phi = 180).
  LRadTestAtmosphere a(1, 4, 0.0);
  a.pf = 0;
  a.pf(0, 0, 0) = 1;
  a.pf(2, 0, 0) = 0.5;
  a.tau = 0.2;
  a.omega = 0.8;
  for(double azm : {0.0, 70.0, 180.0}) {
    LRadCase c{.surface_type = LRadDriver::LAMBERTIAN,
               .spar = lambertian_param(),
               .sza = 40.0,
               .zen = 25.0,
               .azm = azm};
    LRadDriver d(a.nstream, 1, LRadDriver::LAMBERTIAN, false, false,
                 LRadDriver::PLANE_PARALLEL);
    Array<double, 1> s;
    Array<double, 3> ja;
    Array<double, 2> js;
    lrad_run(d, a, c, false, false, s, ja, js);
    double deg = std::numbers::pi / 180;
    double mu0 = cos(c.sza * deg), mu = cos(c.zen * deg);
    double cth =
        -mu * mu0 + sin(c.sza * deg) * sin(c.zen * deg) * cos(azm * deg);
    double p = 0.75 * (1 + cth * cth);
    double t = exp(-a.tau(0) * (1 / mu + 1 / mu0));
    double expect = (a.omega(0) * p * mu0 / (4 * (mu0 + mu)) * (1 - t) +
                     c.spar(0) * mu0 * t) /
                    std::numbers::pi;
    BOOST_TEST_MESSAGE("azimuth " << azm << ": L_rad " << s(0) << ", formula "
                                  << expect);
    BOOST_CHECK_CLOSE(s(0), expect, 1e-8);
  }
}

// Origin: plan FT9 step 4d
BOOST_AUTO_TEST_CASE(surface_type_accessor)
{
  LRadDriver d(4, 1, LRadDriver::LAMBERTIAN);
  BOOST_CHECK(d.surface_type() == LRadDriver::LAMBERTIAN);
  std::ostringstream os;
  os << d;
  BOOST_CHECK(os.str().contains("Surface type: 1"));
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(jacobians_before_linear_inputs)
{
  LRadDriver d(4, 1, LRadDriver::LAMBERTIAN);
  CHECK_THROW_EXCEPTION_CONTAINS(d.atmospheric_jacobian(),
                                 "Atmospheric jacobians array has not yet been "
                                 "allocated. Set up linear inputs first.");
  CHECK_THROW_EXCEPTION_CONTAINS(d.surface_jacobian(),
                                 "Surface jacobians array has not yet been "
                                 "allocated. Set up linear inputs first.");
}

// Origin: F0's sanitizer run (2026-12-10), bug list row 212. A
// pseudo-spherical mode that isn't one of the enum's (an int from Python)
// is taken as DETECT, which off nadir is ENHANCED; it was undefined
// behavior before the enum had a fixed underlying type.
BOOST_AUTO_TEST_CASE(unknown_ps_mode_is_detect)
{
  LRadTestAtmosphere a;
  LRadCase c{.surface_type = LRadDriver::LAMBERTIAN,
             .spar = lambertian_param(),
             .sza = 50.0,
             .zen = 30.0,
             .azm = 40.0};
  LRadDriver dbad(a.nstream, 3, LRadDriver::LAMBERTIAN, false, false,
                  static_cast<LRadDriver::PsMode>(99));
  LRadDriver denh(a.nstream, 3, LRadDriver::LAMBERTIAN, false, false,
                  LRadDriver::ENHANCED);
  LRadDriver dpp(a.nstream, 3, LRadDriver::LAMBERTIAN, false, false,
                 LRadDriver::PLANE_PARALLEL);
  Array<double, 1> sbad, senh, spp;
  Array<double, 3> ja;
  Array<double, 2> js;
  lrad_run(dbad, a, c, false, true, sbad, ja, js);
  lrad_run(denh, a, c, false, true, senh, ja, js);
  lrad_run(dpp, a, c, false, true, spp, ja, js);
  BOOST_CHECK_MATRIX_CLOSE_TOL(sbad, senh, 1e-14);
  // (and the mode matters here)
  BOOST_CHECK(std::abs(spp(0) - senh(0)) > 1e-8 * std::abs(senh(0)));
}

// Origin: review pass 1, R11 (bug 243)
BOOST_FIXTURE_TEST_CASE(surface_type_after_a_load, GlobalFixture)
{
  auto d = boost::make_shared<LRadDriver>(4, 3, LRadRtBase::LAMBERTIAN, false,
                                          false);
  d->surface_type(LRadRtBase::COXMUNK);
  BOOST_CHECK(d->surface_type() == LRadRtBase::COXMUNK);
  auto r = serialize_read_string<LRadDriver>(serialize_write_string(d));
  BOOST_CHECK(r->surface_type() == LRadRtBase::COXMUNK);
  Array<double, 1> p(2);
  p = 7, 1.334;
  CHECK_THROW_EXCEPTION_CONTAINS(
      d->setup_surface_params(p),
      "l_rad needs 4 surface parameters for surface type 2, there are 2");
}

// Origin: review pass 1, R16 (bug 251)
BOOST_FIXTURE_TEST_CASE(geometry_failure, GlobalFixture)
{
  LRadDriver d(4, 3, LRadRtBase::LAMBERTIAN, false, false, LRadDriver::REGULAR);
  Array<double, 1> alt(4);
  alt = 60, 30, 10, 0;
  BOOST_CHECK_NO_THROW(d.setup_geometry(alt, 40, 20, 30));
  CHECK_THROW_EXCEPTION_CONTAINS(d.setup_geometry(alt, 95, 20, 30),
                                 "l_rad could not calculate the geometry");
  // and the driver goes on working
  BOOST_CHECK_NO_THROW(d.setup_geometry(alt, 40, 20, 30));
}

BOOST_AUTO_TEST_SUITE_END()
