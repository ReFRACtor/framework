// Probe: pca_eigensolver_aer_alb and pca_eigensolver_aer_alb_qbb are
// bind(C) but declare their "fail" output as a default LOGICAL (4 bytes,
// pca_eigensolvers.f90:592 and 852), where the other bind(C) eigensolvers
// declare logical(c_bool) and pca_eigensolver.cc passes a bool. A caller
// that follows that pattern gets 4 bytes written over a 1 byte bool.
//
// Origin: plan FT4, triage A4, bug 115. No C++ code calls these two
// today (the test pca_eigensolver/eigensolver_variants declares the
// argument as int; with bool it aborted on a corrupted Blitz array).
//
// The probe puts the bool in a struct between two guard bytes and shows
// the bytes after it overwritten.
//
// Build and run from the top of the source tree, in the framework pixi
// environment of the build, against the build directory's library:
//   B=../framework-build/build-debug
//   $CXX -std=gnu++17 -g script/bug_hunt/pca_eigensolver_fail_flag_probe.cc \
//     -L$B/lib -lrefractor -Wl,-rpath,$B/lib -Wl,-rpath,$CONDA_PREFIX/lib \
//     -Wl,-rpath-link,$CONDA_PREFIX/lib -o probe && ./probe
// Result: see the end of this file.
#include <cmath>
#include <cstdio>
#include <vector>

extern "C" void pca_eigensolver_aer_alb(int *Max_Eofs, int *maxpoints, int *maxlayers, int *maxlayers2pa, int *maxaggregates, int *n_Eofs, int *npoints, int *nlayers, int *nlayers2pa, int *naggregates, double *taudp, double *omega, double *aod, double *albedo, double *Atmosmean, double *aodmean, double *Albmean, double *Eofs, double *PrinComps, bool *fail, int *message_len, char *message, int *trace_len, char *trace);

struct Flag {
  unsigned char before;
  bool fail;
  unsigned char after[3];
};

int main()
{
  int neof = 2, npts = 20, nlay = 3, nagg = 5, nl2pa = 2 * nlay + nagg + 1;
  std::vector<double> od(nlay * npts), ssa(nlay * npts), aod(nagg * npts),
    alb(npts), amean(nlay * 2), aodmean(nagg), eofs(neof * nl2pa),
    pc(neof * npts);
  for(int p = 0; p < npts; ++p) {
    for(int l = 0; l < nlay; ++l) {
      od[l + nlay * p] = 0.1 * (l + 1) * (1 + 0.2 * std::sin(0.3 * p + l));
      ssa[l + nlay * p] = 0.9 * (1 - 0.05 * std::cos(0.7 * p + l));
    }
    for(int a = 0; a < nagg; ++a)
      aod[a + nagg * p] = 0.05 * (a + 1) * (1 + 0.3 * std::sin(0.7 * p + a));
    alb[p] = 0.2 * (1 + 0.2 * std::cos(1.3 * p));
  }
  double albmean;
  int mlen = 100, tlen = 100;
  char msg[100], trace[100];
  Flag f = {0xAA, true, {0xBB, 0xBB, 0xBB}};
  pca_eigensolver_aer_alb(&neof, &npts, &nlay, &nl2pa, &nagg, &neof, &npts,
                          &nlay, &nl2pa, &nagg, od.data(), ssa.data(),
                          aod.data(), alb.data(), amean.data(),
                          aodmean.data(), &albmean, eofs.data(), pc.data(),
                          &f.fail, &mlen, msg, &tlen, trace);
  std::printf("guard before 0x%02X (was 0xAA), fail %d, guards after "
              "0x%02X 0x%02X 0x%02X (were 0xBB)\n", f.before, (int) f.fail,
              f.after[0], f.after[1], f.after[2]);
  return 0;
}
// Result of 2026-12-07 (Debug build): "guard before 0xAA (was 0xAA), fail 0,
// guards after 0x00 0x00 0x00 (were 0xBB)": the three bytes after the bool
// were overwritten.
