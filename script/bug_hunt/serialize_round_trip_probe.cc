// Probe of two classes that misbehave after a serialization round trip or
// on a boundary argument, found by the FT3 table
// (lib/Implementation/serialize_all_instances_implementation.cc). Both
// abort a Debug (BZ_DEBUG) build, so the table can't hold them as
// expected failures.
//
// Origin: plan FT3(a), bugs 82, 83 and 84.
//   stokes: StokesCoefficientFraction read back computes its coefficients
//           into the 0 x 0 cache StokesCoefficientImpBase doesn't
//           serialize (82). Debug: Blitz shape check abort; an
//           optimized build prints an empty array.
//   moment: ScatteringMomentInterpolate2Point(wn, nummom) with nummom equal
//           to the number of moments stored asks for row nummom of pf0,
//           one past the end (the test is nummom - 1 > rows, it should be
//           nummom + 1 > rows; 83). Debug: Blitz precondition
//           abort; an optimized build reads past the array.
//   accessories: Lidort_Brdf_Sup_Accessories written and read back. Its
//           default constructor, which Boost uses to load, leaves the
//           input pointers null, and load() -> read_fortran_file
//           dereferences them (84; VLidort_Vbrdf_Sup_Accessories is
//           the same code). Any build: abort on "px != 0".
//
// Build and run (in the framework pixi environment of the build, after
// ninja install; add -DBZ_DEBUG to see the aborts):
//   $CXX -std=gnu++17 -g -pthread -DBZ_DEBUG -I$CONDA_PREFIX/include/refractor \
//     -I$CONDA_PREFIX/include serialize_round_trip_probe.cc \
//     -L$CONDA_PREFIX/lib -lrefractor -lblitz -Wl,-rpath,$CONDA_PREFIX/lib \
//     -Wl,-rpath-link,$CONDA_PREFIX/lib \
//     -o probe && ./probe stokes; ./probe moment; ./probe accessories
// Result of 2026-12-07 (Debug build, -DBZ_DEBUG): "stokes" prints the
// original's 3 x 4 coefficients, then aborts in blitz/globeval.cc on the
// copy; "moment" prints the result for nummom = 1, then aborts in
// blitz/array/slicing.cc for nummom = 3; "accessories" prints "written",
// then aborts in boost/smart_ptr/shared_ptr.hpp (Brdf_Sup_Inputs, px != 0).
#include "stokes_coefficient_fraction.h"
#include "scattering_moment_interpolator.h"
#include "lidort_interface_masters.h"
#define SWIG_MAPPER_NAMESPACE FullPhysics
#include "serialize_function.h"
#include <boost/make_shared.hpp>
#include <iostream>
#include <string>

using namespace FullPhysics;
using namespace blitz;

int main(int argc, char** argv)
{
  std::string what = argc > 1 ? argv[1] : "";
  if(what == "stokes") {
    Array<double, 2> par(3, 4);
    par = 0.5, 0.5, 0, 0,
          0.5, 0.4, 0, 0,
          0.5, 0.3, 0, 0;
    Array<double, 1> c(3);
    c = 0.1, 0.2, 0.3;
    boost::shared_ptr<GenericObject> s =
      boost::make_shared<StokesCoefficientFraction>(par, c);
    std::cout << boost::dynamic_pointer_cast<StokesCoefficient>(s)
      ->stokes_coefficient().value() << std::endl;
    auto s2 = boost::dynamic_pointer_cast<StokesCoefficient>
      (serialize_read_binary(serialize_write_binary(s)));
    std::cout << "read back" << std::endl;
    std::cout << s2->stokes_coefficient().value() << std::endl;
  } else if(what == "moment") {
    Array<double, 2> p1(3, 6), p2(3, 6);
    p1 = 1;
    p2 = 2;
    ScatteringMomentInterpolate2Point m(12900, p1, 13100, p2);
    std::cout << m(13000, 1) << std::endl;
    std::cout << "nummom = 3" << std::endl;
    std::cout << m(13000, 3) << std::endl;
  } else if(what == "accessories") {
    auto b = boost::make_shared<Brdf_Sup_Inputs>();
    auto f = boost::make_shared<Lidort_Fixed_Inputs>();
    auto m = boost::make_shared<Lidort_Modified_Inputs>();
    boost::shared_ptr<GenericObject> a =
      boost::make_shared<Lidort_Brdf_Sup_Accessories>(b, f, m);
    std::string d = serialize_write_binary(a);
    std::cout << "written" << std::endl;
    serialize_read_binary(d);
    std::cout << "read back" << std::endl;
  } else {
    std::cerr << "usage: probe stokes|moment|accessories" << std::endl;
    return 1;
  }
  return 0;
}
