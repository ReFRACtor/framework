#include "unit_test_support.h"
#include "pca_fixture.h"

#include "pca_eigensolver.h"
#include "derivative_test_support.h"
#include "fe_disable_exception.h"
#include <functional>
#include <limits>

using namespace FullPhysics;
using namespace blitz;

extern "C" {
// The other eigensolvers of pca_eigensolvers.f90 (bind(C), not used by
// the C++ code).
void pca_eigensolver_alb(int* Max_Eofs, int* maxpoints, int* maxlayers,
                         int* maxlayers21, int* n_Eofs, int* npoints,
                         int* nlayers, int* nlayers2, int* nlayers21,
                         double* taudp, double* omega, double* albedo,
                         double* Atmosmean, double* Albmean, double* Eofs,
                         double* PrinComps, bool* fail, int* message_len,
                         char* message, int* trace_len, char* trace);
void pca_eigensolver_aer(int* Max_Eofs, int* maxpoints, int* maxlayers,
                         int* maxlayers2pa, int* maxaggregates, int* n_Eofs,
                         int* npoints, int* nlayers, int* nlayers2pa,
                         int* naggregates, double* taudp, double* omega,
                         double* aod, double* Atmosmean, double* aodmean,
                         double* Eofs, double* PrinComps, bool* fail,
                         int* message_len, char* message, int* trace_len,
                         char* trace);
void pca_eigensolver_aer_alb(int* Max_Eofs, int* maxpoints, int* maxlayers,
                             int* maxlayers2pa, int* maxaggregates, int* n_Eofs,
                             int* npoints, int* nlayers, int* nlayers2pa,
                             int* naggregates, double* taudp, double* omega,
                             double* aod, double* albedo, double* Atmosmean,
                             double* aodmean, double* Albmean, double* Eofs,
                             double* PrinComps, bool* fail, int* message_len,
                             char* message, int* trace_len, char* trace);
void pca_eigensolver_aer_alb_qbb(
    int* Max_Eofs, int* maxpoints, int* maxlayers, int* maxlayers2pa,
    int* maxaggregates, int* n_Eofs, int* npoints, int* nlayers,
    int* nlayers2pa, int* naggregates, double* taudp, double* omega,
    double* aod, double* albedo, double* surfbb, double* Atmosmean,
    double* aodmean, double* Albmean, double* Qbbmean, double* Eofs,
    double* PrinComps, bool* fail, int* message_len, char* message,
    int* trace_len, char* trace);
void pca_eigensolver_continuum_alb(
    int* Max_Eofs, int* maxpoints, int* maxlayers, int* maxlayers1, int* n_Eofs,
    int* npoints, int* nlayers, int* nlayers1, double* taudp, double* albedo,
    double* Atmosmean, double* Albmean, double* Eofs, double* PrinComps,
    bool* fail, int* message_len, char* message, int* trace_len, char* trace);

// pca_correction_plus.f90 (test only, module procedures without
// bind(C), so the gfortran names; LOGICAL is a 4 byte int). The
// Jacobian forms of the corrections: column (cplus), profile (pplus),
// column and surface (csplus). Their "2M" forms take LD and FO, the
// C++ correction_2m LD and 2S: the same formula with the second
// intensity in the FO slot.
void __pca_correction_plus_m_MOD_pca_3m_correction_cplus(
    int* max_eofs_2p1, int* Max_geoms, int* max_atmoswfs, int* do_Jacobian,
    int* n_eofs, int* npoints, int* ngeoms, int* n_atmoswfs, double* PrinComps,
    double* LC_PrinComps, double* I_LD, double* I_2S, double* I_FO,
    double* LC_LD, double* LC_2S, double* LC_FO, double* corrfacs,
    double* LC_corrfacs);
void __pca_correction_plus_m_MOD_pca_2m_correction_cplus(
    int* max_eofs_2p1, int* Max_geoms, int* max_atmoswfs, int* do_Jacobian,
    int* n_eofs, int* npoints, int* ngeoms, int* n_atmoswfs, double* PrinComps,
    double* LC_PrinComps, double* I_LD, double* I_FO, double* LC_LD,
    double* LC_FO, double* corrfacs, double* LC_corrfacs);
void __pca_correction_plus_m_MOD_pca_3m_correction_pplus(
    int* max_eofs_2p1, int* Max_geoms, int* maxlayers, int* max_atmoswfs,
    int* do_Jacobian, int* n_eofs, int* npoints, int* ngeoms, int* nlayers,
    int* n_atmoswfs, int* Kvary, int* Kpars, double* PrinComps,
    double* LP_PrinComps, double* I_LD, double* I_2S, double* I_FO,
    double* LP_LD, double* LP_2S, double* LP_FO, double* corrfacs,
    double* LP_corrfacs);
void __pca_correction_plus_m_MOD_pca_2m_correction_pplus(
    int* max_eofs_2p1, int* Max_geoms, int* maxlayers, int* max_atmoswfs,
    int* do_Jacobian, int* n_eofs, int* npoints, int* ngeoms, int* nlayers,
    int* n_atmoswfs, int* Kvary, int* Kpars, double* PrinComps,
    double* LP_PrinComps, double* I_LD, double* I_FO, double* LP_LD,
    double* LP_FO, double* corrfacs, double* LP_corrfacs);
void __pca_correction_plus_m_MOD_pca_3m_correction_csplus(
    int* max_eofs_2p1, int* Max_geoms, int* max_atmoswfs, int* max_surfacewfs,
    int* do_Jacobian, int* do_SJacobian, int* n_eofs, int* npoints, int* ngeoms,
    int* n_atmoswfs, int* n_surfacewfs, double* PrinComps, double* LC_PrinComps,
    double* LS_PrinComps, double* I_LD, double* I_2S, double* I_FO,
    double* LC_LD, double* LC_2S, double* LC_FO, double* LS_LD, double* LS_2S,
    double* LS_FO, double* corrfacs, double* LC_corrfacs, double* LS_corrfacs);
void __pca_correction_plus_m_MOD_pca_2m_correction_csplus(
    int* max_eofs_2p1, int* Max_geoms, int* max_atmoswfs, int* max_surfacewfs,
    int* do_Jacobian, int* do_SJacobian, int* n_eofs, int* npoints, int* ngeoms,
    int* n_atmoswfs, int* n_surfacewfs, double* PrinComps, double* LC_PrinComps,
    double* LS_PrinComps, double* I_LD, double* I_FO, double* LC_LD,
    double* LC_FO, double* LS_LD, double* LS_FO, double* corrfacs,
    double* LC_corrfacs, double* LS_corrfacs);

void pca_2m_correction(int* max_eofs_2p1, int* Max_geoms, int* n_eofs,
                       int* npoints, int* ngeoms, double* PrinComps,
                       double* intensity_LD_bin, double* intensity_2S_bin,
                       double* Intensity_Corrfacs);
void pca_3m_correction(int* max_eofs_2p1, int* Max_geoms, int* n_eofs,
                       int* npoints, int* ngeoms, double* PrinComps,
                       double* intensity_LD_bin, double* intensity_2S_bin,
                       double* intensity_FO_bin, double* Intensity_Corrfacs);
}

BOOST_FIXTURE_TEST_SUITE(pca_eigensolver, PcaFixture)

BOOST_AUTO_TEST_CASE(compare_with_fortran)
{
  int num_eofs = 4;

  std::vector<Array<double, 2>> gridded_data_g = gridded_data_generic();

  auto eigen_g = PCAEigenSolverGeneric(gridded_data_g, num_eofs);

  Array<double, 3> gridded_data_f = gridded_data_fortran();

  auto eigen_f = PCAEigenSolverFortran(gridded_data_f, num_eofs);

  int num_var = static_cast<int>(gridded_data_g.size());
  BOOST_CHECK_MATRIX_CLOSE_TOL(eigen_f.principal_components(),
                               eigen_g.principal_components(), 1e-10);

  for(int ivar = 0; ivar < num_var; ivar++) {
    BOOST_CHECK_MATRIX_CLOSE_TOL(
        eigen_f.eof_properties()[static_cast<std::size_t>(ivar)],
        eigen_g.eof_properties()[static_cast<std::size_t>(ivar)], 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(
        eigen_f.data_mean()[static_cast<std::size_t>(ivar)],
        eigen_g.data_mean()[static_cast<std::size_t>(ivar)], 1e-10);

    // These should always match since the routine is defined in the base class
    BOOST_CHECK_MATRIX_CLOSE_TOL(
        eigen_f.data_perturbations()[static_cast<std::size_t>(ivar)],
        eigen_g.data_perturbations()[static_cast<std::size_t>(ivar)], 1e-10);
  }
}

BOOST_AUTO_TEST_CASE(one_point)
{
  Range ra = Range::all();

  int num_eofs = 4;
  int num_points_used = 1; // Check for errors when using only 1 data point

  std::vector<Array<double, 2>> gridded_data_g =
      gridded_data_generic(num_points_used);

  auto eigen_g = PCAEigenSolverGeneric(gridded_data_g, num_eofs);

  Array<double, 3> gridded_data_f = gridded_data_fortran(num_points_used);

  auto eigen_f = PCAEigenSolverFortran(gridded_data_f, num_eofs);

  // Check that Fortran and C++ methods agree for 1 data point
  int num_var = static_cast<int>(gridded_data_g.size());
  BOOST_CHECK_MATRIX_CLOSE_TOL(eigen_f.principal_components(),
                               eigen_g.principal_components(), 1e-10);

  for(int ivar = 0; ivar < num_var; ivar++) {
    BOOST_CHECK_MATRIX_CLOSE_TOL(
        eigen_f.eof_properties()[static_cast<std::size_t>(ivar)],
        eigen_g.eof_properties()[static_cast<std::size_t>(ivar)], 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(
        eigen_f.data_mean()[static_cast<std::size_t>(ivar)],
        eigen_g.data_mean()[static_cast<std::size_t>(ivar)], 1e-10);

    // These should always match since the routine is defined in the base class
    BOOST_CHECK_MATRIX_CLOSE_TOL(
        eigen_f.data_perturbations()[static_cast<std::size_t>(ivar)],
        eigen_g.data_perturbations()[static_cast<std::size_t>(ivar)], 1e-10);

    // With only 1 data point the mean is the same as the input data
    BOOST_CHECK_MATRIX_CLOSE_TOL(
        gridded_data_g[static_cast<std::size_t>(ivar)](ra, 0),
        exp(eigen_g.data_mean()[static_cast<std::size_t>(ivar)]), 1e-10);
  }
}

BOOST_AUTO_TEST_CASE(correction)
{

  int num_eofs = 4;

  std::vector<Array<double, 2>> gridded_data_g = gridded_data_generic();

  auto eigen_g = PCAEigenSolverGeneric(gridded_data_g, num_eofs);

  // Use some real values extracted from the offline code, the numbers are
  // not that important given we will be comparing against the fortran code, but
  // its a good source for something with real variations instead of just
  // using some random numbers
  Array<double, 2> intensity_lidort(num_eofs * 2 + 1, 1);
  intensity_lidort = 2.4064995192916996E-005, 2.3588829644955006E-005,
  2.4566762449535553E-005, 2.6114228387539818E-005, 2.2182206896868496E-005,
  2.5399849528192935E-005, 2.2847515948604265E-005, 2.4658610808848054E-005,
  2.3495405676822065E-005;

  Array<double, 2> intensity_twostream(num_eofs * 2 + 1, 1);
  intensity_twostream = 1.1095953790896775E-005, 1.0865986217343071E-005,
  1.1340814520655838E-005, 1.2034765021963400E-005, 1.0233404237759563E-005,
  1.1735165461935445E-005, 1.0514491219450307E-005, 1.1362391060291389E-005,
  1.0841184599708410E-005;

  Array<double, 2> intensity_first_order(num_eofs * 2 + 1, 1);
  intensity_first_order = 6.9918313186754838E-004, 7.0016319085633699E-004,
  6.9817588710241810E-004, 7.0011172556585317E-004, 6.9811788370752247E-004,
  7.0822910409202525E-004, 6.9018242119303706E-004, 6.9168810758034576E-004,
  7.0673637868372610E-004;

  // Extract values from the packed eof arrays used by the fortran code into the seperated values we use in C++
  int nstokes = 1;

  Array<double, 1> lidort_mean(nstokes);
  Array<double, 1> twostream_mean(nstokes);
  Array<double, 1> first_order_mean(nstokes);

  Array<double, 2> lidort_plus(num_eofs, nstokes);
  Array<double, 2> twostream_plus(num_eofs, nstokes);
  Array<double, 2> first_order_plus(num_eofs, nstokes);

  Array<double, 2> lidort_minus(num_eofs, nstokes);
  Array<double, 2> twostream_minus(num_eofs, nstokes);
  Array<double, 2> first_order_minus(num_eofs, nstokes);

  lidort_mean(0) = intensity_lidort(0);
  twostream_mean(0) = intensity_twostream(0);
  first_order_mean(0) = intensity_first_order(0);

  for(int eof_idx = 0; eof_idx < num_eofs; eof_idx++) {
    int plus_idx = 2 * eof_idx + 1;
    int minus_idx = plus_idx + 1;

    lidort_plus(eof_idx, 0) = intensity_lidort(plus_idx);
    lidort_minus(eof_idx, 0) = intensity_lidort(minus_idx);

    twostream_plus(eof_idx, 0) = intensity_twostream(plus_idx);
    twostream_minus(eof_idx, 0) = intensity_twostream(minus_idx);

    first_order_plus(eof_idx, 0) = intensity_first_order(plus_idx);
    first_order_minus(eof_idx, 0) = intensity_first_order(minus_idx);
  }

  // Run our correction implementation and compare against fortran code
  int ngeoms = 1;

  Array<double, 2> prin_comps(num_eofs, num_data_points, ColumnMajorArray<2>());
  prin_comps = eigen_g.principal_components();

  blitz::Array<double, 2> calc_correction_3m(num_data_points, nstokes);
  calc_correction_3m =
      eigen_g.correction_3m(lidort_mean, twostream_mean, first_order_mean,
                            lidort_plus, twostream_plus, first_order_plus,
                            lidort_minus, twostream_minus, first_order_minus);

  blitz::Array<double, 2> calc_correction_2m(num_data_points, nstokes);
  calc_correction_2m =
      eigen_g.correction_2m(lidort_mean, twostream_mean, lidort_plus,
                            twostream_plus, lidort_minus, twostream_minus);

  blitz::Array<double, 2> expt_correction_3m(num_data_points, ngeoms,
                                             ColumnMajorArray<2>());
  blitz::Array<double, 2> expt_correction_2m(num_data_points, ngeoms,
                                             ColumnMajorArray<2>());

  int num_eofs_2p1 = num_eofs * 2 + 1;

  pca_3m_correction(
      &num_eofs_2p1, &ngeoms, &num_eofs, &num_data_points, &ngeoms,
      prin_comps.dataFirst(), intensity_lidort.dataFirst(),
      intensity_twostream.dataFirst(), intensity_first_order.dataFirst(),
      expt_correction_3m.dataFirst());
  pca_2m_correction(
      &num_eofs_2p1, &ngeoms, &num_eofs, &num_data_points, &ngeoms,
      prin_comps.dataFirst(), intensity_lidort.dataFirst(),
      intensity_twostream.dataFirst(), expt_correction_2m.dataFirst());

  BOOST_CHECK_MATRIX_CLOSE_TOL(expt_correction_3m(Range::all(), 0),
                               calc_correction_3m(Range::all(), 0), 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(expt_correction_2m(Range::all(), 0),
                               calc_correction_2m(Range::all(), 0), 1e-10);
}

// Origin: plan FT4, triage A4 (the PCA Fortran) and B3
// (pca_correction_plus.f90, the Jacobian partner of pca_correction.f90).

namespace {
std::vector<Array<double, 2>> one_var(const Array<double, 1>& V)
{
  Array<double, 2> r(1, V.rows());
  r(0, Range::all()) = V;
  return std::vector<Array<double, 2>>{r};
}

void check_eigen(const PCAEigenSolverGeneric& G, const Array<double, 2>& Eofs_f,
                 const Array<double, 2>& Pc_f, const std::string& Msg)
{
  BOOST_TEST_CONTEXT(Msg)
  {
    BOOST_CHECK_MATRIX_CLOSE_TOL(Pc_f, G.principal_components(), 1e-8);
    // Eofs_f is (n_eofs, packed variables), in the order the variables
    // were given to the generic solver.
    int ip = 0;
    for(const auto& e : G.eof_properties()) {
      Array<double, 2> ef(Eofs_f(Range::all(), Range(ip, ip + e.rows() - 1))
                              .transpose(secondDim, firstDim));
      BOOST_CHECK_MATRIX_CLOSE_TOL(ef, e, 1e-8);
      ip += e.rows();
    }
    BOOST_CHECK_EQUAL(ip, Eofs_f.cols());
  }
}
}

BOOST_AUTO_TEST_CASE(eigensolver_variants)
{
  // The Fortran eigensolvers with an albedo, aerosol optical depths or a
  // surface black body term against the generic C++ solver given the
  // same variables, which it treats alike (log, remove the mean).
  int num_eofs = 4;
  // Enough points for distinct eigenvalues, few enough to stay fast.
  int nlay = num_layers, npts = std::min(num_data_points, 40);
  int nagg = 5;
  Array<double, 2> od(nlay, npts, ColumnMajorArray<2>()),
      ssa(nlay, npts, ColumnMajorArray<2>()),
      aod(nagg, npts, ColumnMajorArray<2>());
  Array<double, 1> alb(npts), bb(npts);
  od = grid_total_od(Range::all(), Range(0, npts - 1));
  ssa = grid_total_ssa(Range::all(), Range(0, npts - 1));
  for(int p = 0; p < npts; ++p) {
    alb(p) = 0.2 * (1 + 0.2 * cos(1.3 * p));
    bb(p) = 1.5 * (1 + 0.1 * sin(0.4 * p + 1));
    for(int a = 0; a < nagg; ++a)
      aod(a, p) = 0.05 * (a + 1) * (1 + 0.3 * sin(0.7 * p + a));
  }
  bool fail = false;
  int mlen = 100, tlen = 100;
  Array<char, 1> msg(mlen), trace(tlen);
  Array<double, 2> pc(num_eofs, npts, ColumnMajorArray<2>());
  {
    int nl2 = 2 * nlay, nl21 = nl2 + 1;
    Array<double, 2> amean(nlay, 2, ColumnMajorArray<2>());
    Array<double, 2> eofs(num_eofs, nl21, ColumnMajorArray<2>());
    double albmean;
    pca_eigensolver_alb(&num_eofs, &npts, &nlay, &nl21, &num_eofs, &npts, &nlay,
                        &nl2, &nl21, od.dataFirst(), ssa.dataFirst(),
                        alb.dataFirst(), amean.dataFirst(), &albmean,
                        eofs.dataFirst(), pc.dataFirst(), &fail, &mlen,
                        msg.dataFirst(), &tlen, trace.dataFirst());
    BOOST_CHECK(!fail);
    std::vector<Array<double, 2>> d = {od, ssa, one_var(alb)[0]};
    PCAEigenSolverGeneric g(d, num_eofs);
    check_eigen(g, eofs, pc, "pca_eigensolver_alb");
    BOOST_CHECK_CLOSE(albmean, g.data_mean()[2](0), 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(amean(Range::all(), 0), g.data_mean()[0],
                                 1e-10);
  }
  {
    int nl1 = nlay + 1;
    Array<double, 1> amean(nlay);
    Array<double, 2> eofs(num_eofs, nl1, ColumnMajorArray<2>());
    double albmean;
    pca_eigensolver_continuum_alb(
        &num_eofs, &npts, &nlay, &nl1, &num_eofs, &npts, &nlay, &nl1,
        od.dataFirst(), alb.dataFirst(), amean.dataFirst(), &albmean,
        eofs.dataFirst(), pc.dataFirst(), &fail, &mlen, msg.dataFirst(), &tlen,
        trace.dataFirst());
    BOOST_CHECK(!fail);
    std::vector<Array<double, 2>> d = {od, one_var(alb)[0]};
    PCAEigenSolverGeneric g(d, num_eofs);
    check_eigen(g, eofs, pc, "pca_eigensolver_continuum_alb");
    BOOST_CHECK_CLOSE(albmean, g.data_mean()[1](0), 1e-10);
  }
  {
    int nl2pa = 2 * nlay + nagg;
    Array<double, 2> amean(nlay, 2, ColumnMajorArray<2>());
    Array<double, 1> aodmean(nagg);
    Array<double, 2> eofs(num_eofs, nl2pa, ColumnMajorArray<2>());
    pca_eigensolver_aer(&num_eofs, &npts, &nlay, &nl2pa, &nagg, &num_eofs,
                        &npts, &nlay, &nl2pa, &nagg, od.dataFirst(),
                        ssa.dataFirst(), aod.dataFirst(), amean.dataFirst(),
                        aodmean.dataFirst(), eofs.dataFirst(), pc.dataFirst(),
                        &fail, &mlen, msg.dataFirst(), &tlen,
                        trace.dataFirst());
    BOOST_CHECK(!fail);
    std::vector<Array<double, 2>> d = {od, ssa, aod};
    PCAEigenSolverGeneric g(d, num_eofs);
    check_eigen(g, eofs, pc, "pca_eigensolver_aer");
    BOOST_CHECK_MATRIX_CLOSE_TOL(aodmean, g.data_mean()[2], 1e-8);
  }
  // Origin: F0 step 9, bug 115. pca_eigensolver_aer_alb and
  // pca_eigensolver_aer_alb_qbb wrote 4 bytes over the 1 byte bool of
  // their fail flag (the guard bytes after it), and read the albedo and
  // black body means from the columns of 5 aerosol aggregates whatever
  // their number (3 here).
  struct GuardedFlag {
    unsigned char before;
    bool fail;
    unsigned char after[3];
  };
  for(int nagg2 : {5, 3}) {
    BOOST_TEST_CONTEXT("aggregates " << nagg2)
    {
      Array<double, 2> aod2(aod(Range(0, nagg2 - 1), Range::all()).copy());
      Array<double, 2> aod2c(nagg2, npts, ColumnMajorArray<2>());
      aod2c = aod2;
      {
        int nl2pa = 2 * nlay + nagg2 + 1;
        Array<double, 2> amean(nlay, 2, ColumnMajorArray<2>());
        Array<double, 1> aodmean(nagg2);
        Array<double, 2> eofs(num_eofs, nl2pa, ColumnMajorArray<2>());
        double albmean;
        GuardedFlag f = {
            .before = 0xAA, .fail = true, .after = {0xBB, 0xBB, 0xBB}};
        pca_eigensolver_aer_alb(
            &num_eofs, &npts, &nlay, &nl2pa, &nagg2, &num_eofs, &npts, &nlay,
            &nl2pa, &nagg2, od.dataFirst(), ssa.dataFirst(), aod2c.dataFirst(),
            alb.dataFirst(), amean.dataFirst(), aodmean.dataFirst(), &albmean,
            eofs.dataFirst(), pc.dataFirst(), &f.fail, &mlen, msg.dataFirst(),
            &tlen, trace.dataFirst());
        BOOST_CHECK(!f.fail);
        BOOST_CHECK_EQUAL(static_cast<int>(f.before), 0xAA);
        for(unsigned char i : f.after)
          BOOST_CHECK_EQUAL(static_cast<int>(i), 0xBB);
        std::vector<Array<double, 2>> d = {od, ssa, aod2c, one_var(alb)[0]};
        PCAEigenSolverGeneric g(d, num_eofs);
        check_eigen(g, eofs, pc, "pca_eigensolver_aer_alb");
        BOOST_CHECK_CLOSE(albmean, g.data_mean()[3](0), 1e-10);
        BOOST_CHECK_MATRIX_CLOSE_TOL(aodmean, g.data_mean()[2], 1e-8);
      }
      {
        int nl2pa = 2 * nlay + nagg2 + 2;
        Array<double, 2> amean(nlay, 2, ColumnMajorArray<2>());
        Array<double, 1> aodmean(nagg2);
        Array<double, 2> eofs(num_eofs, nl2pa, ColumnMajorArray<2>());
        double albmean, qbbmean;
        GuardedFlag f = {
            .before = 0xAA, .fail = true, .after = {0xBB, 0xBB, 0xBB}};
        pca_eigensolver_aer_alb_qbb(
            &num_eofs, &npts, &nlay, &nl2pa, &nagg2, &num_eofs, &npts, &nlay,
            &nl2pa, &nagg2, od.dataFirst(), ssa.dataFirst(), aod2c.dataFirst(),
            alb.dataFirst(), bb.dataFirst(), amean.dataFirst(),
            aodmean.dataFirst(), &albmean, &qbbmean, eofs.dataFirst(),
            pc.dataFirst(), &f.fail, &mlen, msg.dataFirst(), &tlen,
            trace.dataFirst());
        BOOST_CHECK(!f.fail);
        BOOST_CHECK_EQUAL(static_cast<int>(f.before), 0xAA);
        for(unsigned char i : f.after)
          BOOST_CHECK_EQUAL(static_cast<int>(i), 0xBB);
        std::vector<Array<double, 2>> d = {od, ssa, aod2c, one_var(alb)[0],
                                           one_var(bb)[0]};
        PCAEigenSolverGeneric g(d, num_eofs);
        check_eigen(g, eofs, pc, "pca_eigensolver_aer_alb_qbb");
        BOOST_CHECK_CLOSE(albmean, g.data_mean()[3](0), 1e-10);
        BOOST_CHECK_CLOSE(qbbmean, g.data_mean()[4](0), 1e-10);
      }
    }
  }
}

namespace {
// The C++ correction for given principal components.
class FixedPcSolver : public PCAEigenSolver {
public:
  explicit FixedPcSolver(const Array<double, 2>& Pc) : pc(Pc.copy()) {}
  std::vector<Array<double, 1>> data_mean() const override
  {
    return std::vector<Array<double, 1>>();
  }
  std::vector<Array<double, 2>> eof_properties() const override
  {
    return std::vector<Array<double, 2>>();
  }
  Array<double, 2> principal_components() const override { return pc; }
  Array<double, 2> pc;
};

// The bin intensities in the Fortran layout (mean, then plus and minus
// of each EOF), for one geometry.
Array<double, 1> cpp_correction(const Array<double, 1>& Ld,
                                const Array<double, 1>& S2,
                                const Array<double, 1>& Fo,
                                const Array<double, 2>& Pc, bool Three_m)
{
  int neof = Pc.rows();
  Array<double, 1> lm(1), sm(1), fm(1);
  Array<double, 2> lp(neof, 1), ln(neof, 1), sp(neof, 1), sn(neof, 1),
      fp(neof, 1), fn(neof, 1);
  lm = Ld(0);
  sm = S2(0);
  fm = Fo(0);
  for(int m = 0; m < neof; ++m) {
    lp(m, 0) = Ld(2 * m + 1);
    ln(m, 0) = Ld(2 * m + 2);
    sp(m, 0) = S2(2 * m + 1);
    sn(m, 0) = S2(2 * m + 2);
    fp(m, 0) = Fo(2 * m + 1);
    fn(m, 0) = Fo(2 * m + 2);
  }
  FixedPcSolver s(Pc);
  Array<double, 2> c = Three_m
                           ? s.correction_3m(lm, sm, fm, lp, sp, fp, ln, sn, fn)
                           : s.correction_2m(lm, sm, lp, sp, ln, sn);
  return Array<double, 1>(c(Range::all(), 0).copy());
}

// Bin intensities, principal components and their derivatives along
// nd directions, made up but of the size the real ones have.
struct CorrectionData {
  CorrectionData(int Neof, int Npts, int Nd)
    : neof(Neof), npts(Npts), nd(Nd), n2p1(2 * Neof + 1), ld(n2p1), s2(n2p1),
      fo(n2p1), pc(Neof, Npts, ColumnMajorArray<2>()), dld(n2p1, Nd),
      ds2(n2p1, Nd), dfo(n2p1, Nd), dpc(Neof, Npts, Nd)
  {
    for(int j = 0; j < n2p1; ++j) {
      ld(j) = 2.4e-5 * (1 + 0.05 * sin(1.7 * j));
      s2(j) = 1.1e-5 * (1 + 0.04 * cos(1.1 * j + 0.3));
      fo(j) = 7.0e-4 * (1 + 0.01 * sin(0.9 * j + 1));
      for(int d = 0; d < nd; ++d) {
        dld(j, d) = ld(j) * 0.1 * cos(j + 2.0 * d);
        ds2(j, d) = s2(j) * 0.08 * sin(0.5 * j + d);
        dfo(j, d) = fo(j) * 0.05 * cos(0.3 * j - d);
      }
    }
    for(int m = 0; m < neof; ++m)
      for(int p = 0; p < npts; ++p) {
        pc(m, p) = 1.5 * sin(0.37 * p + 1.1 * m);
        for(int d = 0; d < nd; ++d)
          dpc(m, p, d) = 0.2 * cos(0.21 * p + m + 0.7 * d);
      }
  }
  // Finite difference of the C++ correction along each direction.
  Array<double, 2> fd(bool Three_m) const
  {
    Array<double, 2> res(npts, nd);
    double h = 1e-5;
    for(int d = 0; d < nd; ++d) {
      Array<double, 1> lp(ld + h * dld(Range::all(), d)),
          lm(ld - h * dld(Range::all(), d)), sp(s2 + h * ds2(Range::all(), d)),
          sm(s2 - h * ds2(Range::all(), d)), fp(fo + h * dfo(Range::all(), d)),
          fm(fo - h * dfo(Range::all(), d));
      Array<double, 2> pp(pc.shape()), pm(pc.shape());
      pp = pc + h * dpc(Range::all(), Range::all(), d);
      pm = pc - h * dpc(Range::all(), Range::all(), d);
      res(Range::all(), d) = (cpp_correction(lp, sp, fp, pp, Three_m) -
                              cpp_correction(lm, sm, fm, pm, Three_m)) /
                             (2 * h);
    }
    return res;
  }
  int neof, npts, nd, n2p1;
  Array<double, 1> ld, s2, fo;
  Array<double, 2> pc;
  Array<double, 2> dld, ds2, dfo;
  Array<double, 3> dpc;
};

// Fortran layout copies: intensities (n2p1, 1 geometry), Jacobians
// (n2p1, 1, nd), principal component Jacobian (neof, npts, nd).
Array<double, 3> bin_jac(const Array<double, 2>& D)
{
  Array<double, 3> r(D.rows(), 1, D.cols(), ColumnMajorArray<3>());
  r(Range::all(), 0, Range::all()) = D;
  return r;
}

Array<double, 3> fortran3(const Array<double, 3>& D)
{
  Array<double, 3> r(D.shape(), ColumnMajorArray<3>());
  r = D;
  return r;
}
}

BOOST_FIXTURE_TEST_CASE(correction_jacobian_column, GlobalFixture)
{
  // The correction factor's derivative from pca_3M/2M_correction_cplus
  // against a finite difference of the C++ correction, the bin
  // intensities and principal components moved along each direction.
  CorrectionData cd(3, 7, 4);
  int ngeom = 1, doj = 1;
  Array<double, 2> ld(cd.n2p1, 1, ColumnMajorArray<2>()),
      s2(cd.n2p1, 1, ColumnMajorArray<2>()),
      fo(cd.n2p1, 1, ColumnMajorArray<2>());
  ld(Range::all(), 0) = cd.ld;
  s2(Range::all(), 0) = cd.s2;
  fo(Range::all(), 0) = cd.fo;
  Array<double, 3> dld = bin_jac(cd.dld), ds2 = bin_jac(cd.ds2),
                   dfo = bin_jac(cd.dfo), dpc = fortran3(cd.dpc);
  Array<double, 2> pc(cd.pc.shape(), ColumnMajorArray<2>());
  pc = cd.pc;
  for(bool three_m : {true, false}) {
    Array<double, 2> corr(cd.npts, 1, ColumnMajorArray<2>());
    Array<double, 3> lcorr(cd.npts, 1, cd.nd, ColumnMajorArray<3>());
    if(three_m)
      __pca_correction_plus_m_MOD_pca_3m_correction_cplus(
          &cd.n2p1, &ngeom, &cd.nd, &doj, &cd.neof, &cd.npts, &ngeom, &cd.nd,
          pc.dataFirst(), dpc.dataFirst(), ld.dataFirst(), s2.dataFirst(),
          fo.dataFirst(), dld.dataFirst(), ds2.dataFirst(), dfo.dataFirst(),
          corr.dataFirst(), lcorr.dataFirst());
    else
      __pca_correction_plus_m_MOD_pca_2m_correction_cplus(
          &cd.n2p1, &ngeom, &cd.nd, &doj, &cd.neof, &cd.npts, &ngeom, &cd.nd,
          pc.dataFirst(), dpc.dataFirst(), ld.dataFirst(), s2.dataFirst(),
          dld.dataFirst(), ds2.dataFirst(), corr.dataFirst(),
          lcorr.dataFirst());
    std::string msg(three_m ? "3M column" : "2M column");
    BOOST_TEST_CONTEXT(msg)
    {
      Array<double, 1> c = cpp_correction(cd.ld, cd.s2, cd.fo, cd.pc, three_m);
      BOOST_CHECK_MATRIX_CLOSE_TOL(c, corr(Range::all(), 0), 1e-12);
      Array<double, 2> jac(lcorr(Range::all(), 0, Range::all()));
      check_jacobian(jac, cd.fd(three_m), 1e-7, 1e-12, msg);
      // Without the Jacobian, the same correction.
      int nojac = 0;
      Array<double, 2> corr2(cd.npts, 1, ColumnMajorArray<2>());
      if(three_m)
        __pca_correction_plus_m_MOD_pca_3m_correction_cplus(
            &cd.n2p1, &ngeom, &cd.nd, &nojac, &cd.neof, &cd.npts, &ngeom,
            &cd.nd, pc.dataFirst(), dpc.dataFirst(), ld.dataFirst(),
            s2.dataFirst(), fo.dataFirst(), dld.dataFirst(), ds2.dataFirst(),
            dfo.dataFirst(), corr2.dataFirst(), lcorr.dataFirst());
      else
        __pca_correction_plus_m_MOD_pca_2m_correction_cplus(
            &cd.n2p1, &ngeom, &cd.nd, &nojac, &cd.neof, &cd.npts, &ngeom,
            &cd.nd, pc.dataFirst(), dpc.dataFirst(), ld.dataFirst(),
            s2.dataFirst(), dld.dataFirst(), ds2.dataFirst(), corr2.dataFirst(),
            lcorr.dataFirst());
      BOOST_CHECK_MATRIX_CLOSE_TOL(corr2, corr, 1e-14);
    }
  }
}

BOOST_FIXTURE_TEST_CASE(correction_jacobian_profile_and_surface, GlobalFixture)
{
  // The profile form (pplus: 2 layers of 2 parameters, the second layer
  // not varied) and the column and surface form (csplus: 2 atmosphere
  // and 2 surface parameters), the same check.
  CorrectionData cd(3, 7, 4);
  int ngeom = 1, doj = 1;
  Array<double, 2> ld(cd.n2p1, 1, ColumnMajorArray<2>()),
      s2(cd.n2p1, 1, ColumnMajorArray<2>()),
      fo(cd.n2p1, 1, ColumnMajorArray<2>());
  ld(Range::all(), 0) = cd.ld;
  s2(Range::all(), 0) = cd.s2;
  fo(Range::all(), 0) = cd.fo;
  Array<double, 2> pc(cd.pc.shape(), ColumnMajorArray<2>());
  pc = cd.pc;
  Range ra = Range::all();
  for(bool three_m : {true, false}) {
    // Profile: direction d = layer (d / 2), parameter (d % 2). Layer 1
    // isn't varied (Kvary false), so directions 2 and 3 must give 0;
    // the finite difference along them is set to 0 to match.
    int nlay = 2, nw = 2;
    Array<int, 1> kvary(nlay), kpars(nlay);
    kvary = 1, 0;
    kpars = nw, nw;
    Array<double, 4> dld(cd.n2p1, 1, nlay, nw, ColumnMajorArray<4>()),
        ds2(dld.shape(), ColumnMajorArray<4>()),
        dfo(dld.shape(), ColumnMajorArray<4>()),
        dpc(cd.neof, cd.npts, nlay, nw, ColumnMajorArray<4>());
    for(int d = 0; d < 4; ++d) {
      dld(ra, 0, d / 2, d % 2) = cd.dld(ra, d);
      ds2(ra, 0, d / 2, d % 2) = cd.ds2(ra, d);
      dfo(ra, 0, d / 2, d % 2) = cd.dfo(ra, d);
      dpc(ra, ra, d / 2, d % 2) = cd.dpc(ra, ra, d);
    }
    Array<double, 2> corr(cd.npts, 1, ColumnMajorArray<2>());
    Array<double, 4> lpcorr(cd.npts, 1, nlay, nw, ColumnMajorArray<4>());
    lpcorr = 0;
    if(three_m)
      __pca_correction_plus_m_MOD_pca_3m_correction_pplus(
          &cd.n2p1, &ngeom, &nlay, &nw, &doj, &cd.neof, &cd.npts, &ngeom, &nlay,
          &nw, kvary.dataFirst(), kpars.dataFirst(), pc.dataFirst(),
          dpc.dataFirst(), ld.dataFirst(), s2.dataFirst(), fo.dataFirst(),
          dld.dataFirst(), ds2.dataFirst(), dfo.dataFirst(), corr.dataFirst(),
          lpcorr.dataFirst());
    else
      __pca_correction_plus_m_MOD_pca_2m_correction_pplus(
          &cd.n2p1, &ngeom, &nlay, &nw, &doj, &cd.neof, &cd.npts, &ngeom, &nlay,
          &nw, kvary.dataFirst(), kpars.dataFirst(), pc.dataFirst(),
          dpc.dataFirst(), ld.dataFirst(), s2.dataFirst(), dld.dataFirst(),
          ds2.dataFirst(), corr.dataFirst(), lpcorr.dataFirst());
    std::string msg(three_m ? "3M profile" : "2M profile");
    Array<double, 2> jac(cd.npts, 4), fd = cd.fd(three_m);
    for(int d = 0; d < 4; ++d)
      jac(ra, d) = lpcorr(ra, 0, d / 2, d % 2);
    // The layer not varied has a Jacobian of 0.
    check_jacobian(Array<double, 2>(jac(ra, Range(0, 1))),
                   Array<double, 2>(fd(ra, Range(0, 1))), 1e-7, 1e-12, msg);
    BOOST_CHECK(max(abs(jac(ra, Range(2, 3)))) == 0.0);
    BOOST_CHECK_MATRIX_CLOSE_TOL(
        corr(ra, 0), cpp_correction(cd.ld, cd.s2, cd.fo, cd.pc, three_m),
        1e-12);

    // Column and surface: directions 0, 1 atmosphere, 2, 3 surface.
    int na = 2, ns = 2;
    Array<double, 3> lcld(cd.n2p1, 1, na, ColumnMajorArray<3>()),
        lcs2(lcld.shape(), ColumnMajorArray<3>()),
        lcfo(lcld.shape(), ColumnMajorArray<3>()),
        lsld(lcld.shape(), ColumnMajorArray<3>()),
        lss2(lcld.shape(), ColumnMajorArray<3>()),
        lsfo(lcld.shape(), ColumnMajorArray<3>()),
        lcpc(cd.neof, cd.npts, na, ColumnMajorArray<3>()),
        lspc(cd.neof, cd.npts, ns, ColumnMajorArray<3>());
    for(int d = 0; d < 2; ++d) {
      lcld(ra, 0, d) = cd.dld(ra, d);
      lcs2(ra, 0, d) = cd.ds2(ra, d);
      lcfo(ra, 0, d) = cd.dfo(ra, d);
      lcpc(ra, ra, d) = cd.dpc(ra, ra, d);
      lsld(ra, 0, d) = cd.dld(ra, d + 2);
      lss2(ra, 0, d) = cd.ds2(ra, d + 2);
      lsfo(ra, 0, d) = cd.dfo(ra, d + 2);
      lspc(ra, ra, d) = cd.dpc(ra, ra, d + 2);
    }
    Array<double, 3> lccorr(cd.npts, 1, na, ColumnMajorArray<3>()),
        lscorr(cd.npts, 1, ns, ColumnMajorArray<3>());
    int dosj = 1;
    if(three_m)
      __pca_correction_plus_m_MOD_pca_3m_correction_csplus(
          &cd.n2p1, &ngeom, &na, &ns, &doj, &dosj, &cd.neof, &cd.npts, &ngeom,
          &na, &ns, pc.dataFirst(), lcpc.dataFirst(), lspc.dataFirst(),
          ld.dataFirst(), s2.dataFirst(), fo.dataFirst(), lcld.dataFirst(),
          lcs2.dataFirst(), lcfo.dataFirst(), lsld.dataFirst(),
          lss2.dataFirst(), lsfo.dataFirst(), corr.dataFirst(),
          lccorr.dataFirst(), lscorr.dataFirst());
    else
      __pca_correction_plus_m_MOD_pca_2m_correction_csplus(
          &cd.n2p1, &ngeom, &na, &ns, &doj, &dosj, &cd.neof, &cd.npts, &ngeom,
          &na, &ns, pc.dataFirst(), lcpc.dataFirst(), lspc.dataFirst(),
          ld.dataFirst(), s2.dataFirst(), lcld.dataFirst(), lcs2.dataFirst(),
          lsld.dataFirst(), lss2.dataFirst(), corr.dataFirst(),
          lccorr.dataFirst(), lscorr.dataFirst());
    for(int d = 0; d < 2; ++d) {
      jac(ra, d) = lccorr(ra, 0, d);
      jac(ra, d + 2) = lscorr(ra, 0, d);
    }
    check_jacobian(jac, fd, 1e-7, 1e-12,
                   three_m ? "3M column and surface" : "2M column and surface");
    BOOST_CHECK_MATRIX_CLOSE_TOL(
        corr(ra, 0), cpp_correction(cd.ld, cd.s2, cd.fo, cd.pc, three_m),
        1e-12);
  }
}

BOOST_FIXTURE_TEST_CASE(correction_errors, GlobalFixture)
{
  // Wrong numbers of EOFs or stokes in the bin intensities.
  Array<double, 2> pc(2, 3);
  pc = 0.5;
  FixedPcSolver s(pc);
  Array<double, 1> m1(1), m2(2);
  m1 = 1;
  m2 = 1;
  Array<double, 2> e2(2, 1), e3(3, 1), e22(2, 2);
  e2 = 1;
  e3 = 1;
  e22 = 1;
  BOOST_CHECK_THROW(s.correction_2m(m1, m1, e3, e2, e2, e2), Exception);
  BOOST_CHECK_THROW(s.correction_2m(m1, m1, e2, e3, e2, e2), Exception);
  BOOST_CHECK_THROW(s.correction_2m(m2, m1, e2, e2, e2, e2), Exception);
  BOOST_CHECK_THROW(s.correction_2m(m1, m2, e2, e2, e2, e2), Exception);
  BOOST_CHECK_THROW(s.correction_3m(m1, m1, m1, e3, e2, e2, e2, e2, e2),
                    Exception);
  BOOST_CHECK_THROW(s.correction_3m(m1, m1, m1, e2, e3, e2, e2, e2, e2),
                    Exception);
  BOOST_CHECK_THROW(s.correction_3m(m1, m1, m1, e2, e2, e3, e2, e2, e2),
                    Exception);
  BOOST_CHECK_THROW(s.correction_3m(m2, m1, m1, e2, e2, e2, e2, e2, e2),
                    Exception);
  BOOST_CHECK_THROW(s.correction_3m(m1, m2, m1, e2, e2, e2, e2, e2, e2),
                    Exception);
  BOOST_CHECK_THROW(s.correction_3m(m1, m1, m2, e2, e2, e2, e2, e2, e2),
                    Exception);
  // All equal intensities: no correction.
  Array<double, 2> c = s.correction_2m(m1, m1, e2, e2, e2, e2);
  Array<double, 1> one(3);
  one = 1;
  BOOST_CHECK_MATRIX_CLOSE(c(Range::all(), 0), one);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(solver_argument_checks)
{
  int num_eofs = 2;
  // Variables with different numbers of points
  std::vector<Array<double, 2>> gridded_data_g = gridded_data_generic();
  int npts = gridded_data_g[0].cols();
  gridded_data_g[1].reference(
      gridded_data_g[1](Range::all(), Range(0, npts - 2)));
  CHECK_THROW_EXCEPTION_CONTAINS(
      PCAEigenSolverGeneric(gridded_data_g, num_eofs),
      "The variable at index 1 does not have the same number of points " +
          std::to_string(npts) + " as other variables, instead it has " +
          std::to_string(npts - 1) + " points");
  // The Fortran form wants the optical depth and the single scattering albedo
  Array<double, 3> gridded_data_f(3, 4, 5);
  gridded_data_f = 1.0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      PCAEigenSolverFortran(gridded_data_f, num_eofs),
      "First dimension of gridded_data must equal 2");
}

// Origin: review pass 1, R8 (bug 252)
BOOST_FIXTURE_TEST_CASE(data_checks, GlobalFixture)
{
  firstIndex i1;
  secondIndex i2;
  Array<double, 2> a(3, 6);
  a = 0.1 * (1 + i1) + 0.01 * i2 * (1 + i1 * i1);
  std::vector<Array<double, 2>> data{a.copy(), a.copy()};
  data[1](1, 4) = 0;
  CHECK_THROW_EXCEPTION_CONTAINS(PCAEigenSolverGeneric(data, 2),
                                 "the value 0 of the variable at index 1, "
                                 "layer 1, point 4 is not greater");
  data[1](1, 4) = std::numeric_limits<double>::quiet_NaN();
  {
    // Comparing with a NaN is an invalid operation
    const FeDisableException disable_fp;
    BOOST_CHECK_THROW(PCAEigenSolverGeneric(data, 2), Exception);
  }
  data[1](1, 4) = 0.1;
  CHECK_THROW_EXCEPTION_CONTAINS(PCAEigenSolverGeneric(data, 7),
                                 "the number of EOFs 7 is outside 1 to 6");
  BOOST_CHECK_NO_THROW(PCAEigenSolverGeneric(data, 6));
  // The same at every point: nothing varies
  std::vector<Array<double, 2>> same{Array<double, 2>(3, 6)};
  same[0] = 0.5 + i1;
  const PCAEigenSolverGeneric s(same, 1);
  BOOST_CHECK(all(abs(s.principal_components()) < 1e10));
}

BOOST_AUTO_TEST_SUITE_END()
