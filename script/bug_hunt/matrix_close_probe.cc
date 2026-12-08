// Probe: what does max(abs(A - B)) < tol do for NaN, empty and mismatched arrays?
// That expression is BOOST_CHECK_MATRIX_CLOSE_TOL (lib/Support/unit_test_support.h).
//
// Origin: plan review of 2026-12-07 (geocal's TS1, its lessons note section 8), bug list row 15.
// Result of 2026-12-07, conda-forge libblitz, gcc 16.2:
//   -O2, no BZ_DEBUG: NaN, all NaN, both empty, shape 3 against 5 and 5 against 3 all "pass";
//                     3 against empty is a segmentation fault.
//   -Og -DBZ_DEBUG:   the first three still pass; a shape mismatch aborts in blitz/bounds.h.
//
// Build and run (in a framework pixi environment):
//   $CXX -std=gnu++14 -O2 -pthread -I$CONDA_PREFIX/include matrix_close_probe.cc \
//     -L$CONDA_PREFIX/lib -lblitz -Wl,-rpath,$CONDA_PREFIX/lib -o probe && ./probe
#include <blitz/array.h>
#include <cmath>
#include <iostream>
#include <limits>
int main()
{
  using namespace blitz;
  double tol = 1e-8;
  Array<double, 1> a(3), b(3);
  a = 1, 2, 3;
  b = 1, std::numeric_limits<double>::quiet_NaN(), 3;
  double m1 = max(abs(a - b));
  std::cout << "NaN in B:        max=" << m1 << " passes=" << (m1 < tol) << std::endl;
  Array<double, 1> allnan(3);
  allnan = std::numeric_limits<double>::quiet_NaN();
  double m1b = max(abs(a - allnan));
  std::cout << "all NaN in B:    max=" << m1b << " passes=" << (m1b < tol) << std::endl;
  Array<double, 1> e1, e2;
  double m2 = max(abs(e1 - e2));
  std::cout << "both empty:      max=" << m2 << " passes=" << (m2 < tol) << std::endl;
  Array<double, 1> c(5);
  c = 1, 2, 3, 400, 500;
  double m3 = max(abs(a - c));
  std::cout << "shape 3 vs 5:    max=" << m3 << " passes=" << (m3 < tol) << std::endl;
  double m4 = max(abs(c - a));
  std::cout << "shape 5 vs 3:    max=" << m4 << " passes=" << (m4 < tol) << std::endl;
  Array<double, 1> d(3);
  d = 1, 2, 3;
  double m5 = max(abs(d - e1));
  std::cout << "3 vs empty:      max=" << m5 << " passes=" << (m5 < tol) << std::endl;
  double m6 = max(abs(e1 - d));
  std::cout << "empty vs 3:      max=" << m6 << " passes=" << (m6 < tol) << std::endl;
  return 0;
}
