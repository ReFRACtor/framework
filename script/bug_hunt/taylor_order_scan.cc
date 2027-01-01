// What the Taylor series order 0 that framework leaves costs: steps the
// beam's secant finely, so that it passes close to the eigenvalues of a
// layer, and compares the radiance and the Jacobian by the layer's optical
// depth and albedo of order 0 (two stream: limit 0) with order 3.
// Arguments: lidort | vlidort | twostream, first secant, last, number of steps
#include "lidort_rt_driver.h"
#include "vlidort_rt_driver.h"
#include "twostream_driver.h"
#include <boost/make_shared.hpp>
#include <cmath>
#include <cstdio>
#include <string>
using namespace FullPhysics;
using namespace blitz;

int main(int, char** v)
{
  const std::string which = v[1];
  const double s0 = std::stod(v[2]), s1 = std::stod(v[3]);
  const int n = std::stoi(v[4]), nl = 2;
  const int nmom = which == "twostream" ? 3 : 8;
  Array<double, 1> zen(1);
  zen = 20;
  auto make = [&](bool good) -> boost::shared_ptr<SpurrRtDriver> {
    if(which == "lidort") {
      auto d = boost::make_shared<LidortRtDriver>(
          4, nmom, false, SpurrBrdfType::LAMBERTIAN, zen, false);
      d->lidort_interface()->lidort_fixin().cont().ts_taylor_order(good ? 3
                                                                        : 0);
      d->set_plane_parallel();
      return d;
    }
    if(which == "vlidort") {
      auto d = boost::make_shared<VLidortRtDriver>(
          4, nmom, false, SpurrBrdfType::LAMBERTIAN, zen, false, 1);
      d->vlidort_interface()->vlidort_fixin().cont().ts_taylor_order(good ? 3
                                                                          : 0);
      d->set_plane_parallel();
      return d;
    }
    auto d = boost::make_shared<TwostreamRtDriver>(
        nl, SpurrBrdfType::LAMBERTIAN, false);
    if(good) {
      d->twostream_interface()->taylor_order(3);
      d->twostream_interface()->taylor_small(1e-4);
    }
    return d;
  };
  const auto d0 = make(false), d3 = make(true);
  Array<double, 1> h(nl + 1);
  h = 100, 50, 0;
  ArrayAd<double, 1> od(nl, 2), ssa(nl, 2), sp(1, 2);
  ArrayAd<double, 3> pf(nmom, nl, which == "vlidort" ? 6 : 1, 2);
  od.value() = 0.3, 0.5;
  // an eigenvalue of two stream is sqrt((1-w)(1-wg))/0.577, over 1 for these
  ssa.value() = 0.5, 0.45;
  od.jacobian() = 0;
  ssa.jacobian() = 0;
  od.jacobian()(Range::all(), 0) = 1;
  ssa.jacobian()(Range::all(), 1) = 1;
  sp.value() = 0.2;
  sp.jacobian() = 0;
  pf.value() = 0;
  pf.jacobian() = 0;
  pf.value()(0, Range::all(), 0) = 1;
  pf.value()(1, Range::all(), 0) = 0.9;
  pf.value()(2, Range::all(), 0) = 0.5;
  double rmax = 0, rat = 0, jmax = 0, jat = 0;
  int over = 0;
  for(int i = 0; i < n; ++i) {
    const double sec = s0 + (s1 - s0) * i / n;
    const double sza = std::acos(1 / sec) * 180 / M_PI;
    Array<double, 1> r[2], jt;
    Array<double, 3> ja[2];
    Array<double, 2> js, jat2;
    int k = 0;
    for(const auto& d : {d0, d3}) {
      ArrayAd<double, 1> surf(sp.copy());
      d->reflectance_and_jacobian_calculate(h, sza, 10, 20,
                                            SpurrBrdfType::LAMBERTIAN, surf, od,
                                            ssa, pf, r[k], ja[k], js, jt, jat2);
      ja[k].reference(ja[k].copy());
      r[k].reference(r[k].copy());
      ++k;
    }
    const double rd = std::fabs(r[0](0) / r[1](0) - 1);
    const double jd = max(abs(ja[0] - ja[1])) / max(abs(ja[1]));
    if(rd > rmax) {
      rmax = rd;
      rat = sec;
    }
    if(jd > jmax) {
      jmax = jd;
      jat = sec;
    }
    over += jd > 1e-4;
  }
  std::printf("%-9s %d secants from %g to %g: radiance differs by up to %.2e "
              "(at %.6f), Jacobian by up to %.2e (at %.6f), %d over 1e-4\n",
              which.c_str(), n, s0, s1, rmax, rat, jmax, jat, over);
}
