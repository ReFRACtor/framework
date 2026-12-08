// Probe: AbscoAer with INTERPOLATE_WN reading a wavenumber between the
// last line of a cache block and the next one. read_double (and
// read_float, read_double_2b, read_float_2b) test
// "wi+1 < lbound || wi+1 >= ubound" and in that case take line wi
// without a copy and skip the reload, then read line wi+1 - lbound: one
// past the cache. (When wi+1 is in the cache they copy and reload for
// nothing: the two branches are swapped.)
//
// Origin: plan FT4, triage A8, bug 118. The test
// absco_aer/small_cache interpolates only inside a cache block because
// of this.
//
// A cache of 2 lines and the 11 line test table: the wavenumber between
// lines 1 and 2 (block [0, 2) holds line 1, line 2 is in the next one).
// With the default cache of 5000 lines it happens between lines 4999 and
// 5000 of a table.
//
// Build and run from the top of the source tree, in the framework pixi
// environment of the build, against the build directory's library:
//   B=../framework-build/build-debug; R=lib
//   $CXX -std=gnu++17 -g -pthread -DBZ_DEBUG -I$B -I$R -I$R/Support \
//     -I$R/Interface -I$R/Implementation -I$CONDA_PREFIX/include \
//     script/bug_hunt/absco_aer_interpolate_cache_probe.cc \
//     -L$B/lib -lrefractor -lblitz -Wl,-rpath,$B/lib \
//     -Wl,-rpath,$CONDA_PREFIX/lib -Wl,-rpath-link,$CONDA_PREFIX/lib \
//     -o probe && ./probe test/unit/data/in/absco/aer/H2O_06200-06201_v0.0_init.nc
// Result: see the end of this file.
#include "absco_aer.h"
#include <iostream>

using namespace FullPhysics;
using namespace blitz;

int main(int argc, char** argv)
{
  std::string fname = (argc > 1 ? argv[1] :
     "test/unit/data/in/absco/aer/H2O_06200-06201_v0.0_init.nc");
  AbscoAer big(fname, 1.0, 5000, AbscoAer::INTERPOLATE_WN);
  AbscoAer small(fname, 1.0, 2, AbscoAer::INTERPOLATE_WN);
  Array<double, 1> g = big.wavenumber_grid();
  double wn = 0.5 * (g(1) + g(2));
  std::cout << "default cache: " << big.read_double(wn)(10, 3) << "\n"
            << "2 line cache:  " << std::flush;
  std::cout << small.read_double(wn)(10, 3) << "\n";
  return 0;
}
// Result of 2026-12-08 (Debug build, -DBZ_DEBUG): "default cache:
// 1.83746e-26", then for the 2 line cache "[Blitz++] Precondition failure
// ... Slice is out of range for array: index=2 rank=0, Possible range for
// index: [0, 1]" and an abort in blitz/array/slicing.cc.
