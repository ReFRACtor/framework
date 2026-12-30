// Probe: L_rad's first order with one stokes element on a Cox-Munk or
// land BRDF surface. gisscoxmunk_vfunction(_plus) and
// landbrdf_vfunction(_plus) write R1(2) (and Ls_R1(2,:)) whatever
// nstokes is (l_surface.F90:328, 611, 629, 915, 1313), and R1 is
// R1(nstokes), so with nstokes == 1 they write one element past it.
// LRadRt takes nstokes from the RT it wraps (e.g. a scalar LIDORT or
// Twostream), so LRadRt with such an RT over these surfaces reaches it.
//
// Origin: plan FT4, triage A2, bug 114. The tests
// (l_rad_driver/intensity_only_*) run nstokes == 1 with the first order
// on the Lambertian surface only because of this.
//
// Build and run from the top of the source tree, in the framework pixi
// environment of the build, against the build directory's library:
//   B=../framework-build/build-debug; R=lib
//   $CXX -std=c++23 -g -pthread -I$B -I$R -I$R/Support -I$R/Interface \
//     -I$R/Implementation -I$R/RadiativeTransfer -I$CONDA_PREFIX/include \
//     script/bug_hunt/l_rad_nstokes1_surface_probe.cc \
//     -L$B/lib -lrefractor -lblitz -Wl,-rpath,$B/lib \
//     -Wl,-rpath,$CONDA_PREFIX/lib -Wl,-rpath-link,$CONDA_PREFIX/lib \
//     -o probe && ./probe 1; ./probe 2; ./probe 3; ./probe 4
// (the argument is the surface type: 1 Lambertian, 2 Cox-Munk, 3 and 4
// land BRDF). Add "nojac" as a second argument for the routines without
// the Jacobian.
// Result of 2026-12-07 (Debug build, Fortran bounds checking on): "1"
// prints a value; "2" stops with "At line 611 of file .../l_surface.F90
// Fortran runtime error: Index '2' of dimension 1 of array 'r1' above
// upper bound of 1"; "3" and "4" the same at line 1313
// (landbrdf_vfunction_plus); with "nojac", "2" stops at line 328
// (gisscoxmunk_vfunction), "3" and "4" at line 915 (landbrdf_vfunction).
#include "l_rad_driver.h"
#include <iostream>
#include <string>

using namespace FullPhysics;
using namespace blitz;

int main(int argc, char** argv)
{
  int stype = (argc > 1 ? std::stoi(argv[1]) : 2);
  bool jac = !(argc > 2 && std::string(argv[2]) == "nojac");
  Array<double, 1> spar;
  if(stype == 1) {
    spar.resize(1);
    spar = 0.3;
  } else if(stype == 2) {
    spar.resize(4);
    spar = 7.0, 1.334, 0.02, 0.0;
  } else {
    spar.resize(5);
    spar = 1.0, 0.1, 0.3, 1.5, 1.0;
  }
  int nlayer = 2, nstream = 4, nstokes = 1;
  Array<double, 1> heights(nlayer + 1), tau(nlayer), omega(nlayer);
  heights = 60, 30, 0;
  tau = 0.1;
  omega = 0.9;
  ArrayAd<double, 3> pf(2 * nstream + 1, nlayer, 6, 1);
  pf.value() = 0;
  pf.value()(0, Range::all(), Range::all()) = 1;
  pf.value()(2, Range::all(), 0) = 0.5;
  pf.jacobian() = 0;
  ArrayAd<double, 1> od(nlayer, 1), ssa(nlayer, 1);
  od.value() = tau;
  ssa.value() = omega;
  od.jacobian() = 0;
  ssa.jacobian() = 0;
  LRadDriver d(nstream, nstokes, static_cast<LRadDriver::BrdfType>(stype),
               false, false, LRadDriver::REGULAR);
  d.setup_geometry(heights, 50.0, 30.0, 40.0);
  d.setup_surface_params(spar);
  ArrayAd<double, 2> z = d.z_matrix(pf);
  d.setup_optical_inputs(tau, omega, pf.value(), z.value());
  if(jac)
    d.setup_linear_inputs(od, ssa, pf, z);
  else
    d.clear_linear_inputs();
  std::cout << "surface type " << stype << (jac ? "" : ", no Jacobian")
            << ": first order ... " << std::flush;
  d.calculate_first_order();
  std::cout << "I = " << d.stokes()(0) << "\n";
  return 0;
}
