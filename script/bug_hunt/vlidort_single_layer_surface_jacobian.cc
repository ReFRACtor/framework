// VLIDORT's surface Jacobian with one layer and more than one surface
// parameter: vlidort_ls_wfsurface.f90 uses the surface layer's index N as
// the counter of a copy loop inside its loop over the surface parameters,
// so the second and later parameters read the wrong layer. Prints the
// Jacobian and the centered finite difference for one and two layers of
// the same atmosphere. Origin: bug hunt round 1, valgrind on ross_li_vlidort
#include "vlidort_rt_driver.h"
#include <cstdio>
#include <cmath>
using namespace FullPhysics;
using namespace blitz;

static void run(int nlayer, int nstokes, double tau)
{
  const int nstreams = 4, nmoms = 8;
  const double zen = 20, sza = 30, azm = 40;
  Array<double, 1> zen_a(1);
  zen_a = zen;
  VLidortRtDriver d(nstreams, nmoms, false, SpurrBrdfType::ROSSLI, zen_a, false,
                    nstokes);
  d.vlidort_interface()->vlidort_modin().mbool().ts_do_deltam_scaling(false);
  d.set_plane_parallel();
  Array<double, 1> heights(nlayer + 1);
  for(int i = 0; i <= nlayer; ++i)
    heights(i) = 100.0 * (nlayer - i) / nlayer;
  ArrayAd<double, 1> od(nlayer, 1), ssa(nlayer, 1);
  ArrayAd<double, 3> pf(nmoms, nlayer, 6, 1);
  od.value() = tau / nlayer;
  od.jacobian() = 0;
  ssa.value() = 0.9;
  ssa.jacobian() = 0;
  pf.value() = 0;
  pf.jacobian() = 0;
  Range all = Range::all();
  pf.value()(0, all, 0) = 1.0;
  pf.value()(2, all, 0) = 0.5;
  pf.value()(2, all, 1) = 3.0;
  pf.value()(1, all, 3) = 1.5;
  pf.value()(2, all, 4) = std::sqrt(6.0) * 0.5;
  Array<double, 1> sp(3);
  sp = 0.17, 0.08, 0.03;
  auto refl = [&](const Array<double, 1>& s) {
    Array<double, 1> r =
        d.reflectance_calculate(heights, sza, azm, zen, SpurrBrdfType::ROSSLI,
                                s, od.value(), ssa.value(), pf.value());
    return r(0);
  };
  ArrayAd<double, 1> surf(3, 3);
  surf.value() = sp;
  surf.jacobian() = 0;
  for(int i = 0; i < 3; ++i)
    surf.jacobian()(i, i) = 1;
  Array<double, 1> r, jt;
  Array<double, 3> ja;
  Array<double, 2> js, jat;
  d.reflectance_and_jacobian_calculate(heights, sza, azm, zen,
                                       SpurrBrdfType::ROSSLI, surf, od, ssa, pf,
                                       r, ja, js, jt, jat);
  for(int p = 0; p < 3; ++p) {
    const double eps = 1e-4;
    Array<double, 1> a(sp.copy()), b(sp.copy());
    a(p) += eps;
    b(p) -= eps;
    const double fd = (refl(a) - refl(b)) / (2 * eps);
    std::printf("layers %d stokes %d tau %-5g parameter %d: jacobian %13.6e "
                "difference %13.6e error %8.4f%%\n",
                nlayer, nstokes, tau, p, js(p, 0), fd,
                100 * (js(p, 0) / fd - 1));
  }
}

int main()
{
  for(double tau : {0.01, 0.1, 1.0})
    for(int nstokes : {1, 3})
      for(int nlayer : {1, 2})
        run(nlayer, nstokes, tau);
}
