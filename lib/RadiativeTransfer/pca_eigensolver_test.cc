#include "unit_test_support.h"
#include "pca_fixture.h"

#include "pca_eigensolver.h"
#include <functional>

using namespace FullPhysics;
using namespace blitz;

extern "C" {
    void pca_2m_correction(int *max_eofs_2p1, int *Max_geoms, int *n_eofs, int *npoints, int *ngeoms, double *PrinComps, double *intensity_LD_bin, double *intensity_2S_bin, double *Intensity_Corrfacs);
    void pca_3m_correction(int *max_eofs_2p1, int *Max_geoms, int *n_eofs, int *npoints, int *ngeoms, double *PrinComps, double *intensity_LD_bin, double *intensity_2S_bin, double *intensity_FO_bin, double *Intensity_Corrfacs);
}

extern "C" {
    // The other eigensolvers of pca_eigensolvers.f90 (bind(C), not used by
    // the C++ code).
    void pca_eigensolver_alb(int *Max_Eofs, int *maxpoints, int *maxlayers, int *maxlayers21, int *n_Eofs, int *npoints, int *nlayers, int *nlayers2, int *nlayers21, double *taudp, double *omega, double *albedo, double *Atmosmean, double *Albmean, double *Eofs, double *PrinComps, bool *fail, int *message_len, char *message, int *trace_len, char *trace);
    void pca_eigensolver_aer(int *Max_Eofs, int *maxpoints, int *maxlayers, int *maxlayers2pa, int *maxaggregates, int *n_Eofs, int *npoints, int *nlayers, int *nlayers2pa, int *naggregates, double *taudp, double *omega, double *aod, double *Atmosmean, double *aodmean, double *Eofs, double *PrinComps, bool *fail, int *message_len, char *message, int *trace_len, char *trace);
    void pca_eigensolver_aer_alb(int *Max_Eofs, int *maxpoints, int *maxlayers, int *maxlayers2pa, int *maxaggregates, int *n_Eofs, int *npoints, int *nlayers, int *nlayers2pa, int *naggregates, double *taudp, double *omega, double *aod, double *albedo, double *Atmosmean, double *aodmean, double *Albmean, double *Eofs, double *PrinComps, bool *fail, int *message_len, char *message, int *trace_len, char *trace);
    void pca_eigensolver_aer_alb_qbb(int *Max_Eofs, int *maxpoints, int *maxlayers, int *maxlayers2pa, int *maxaggregates, int *n_Eofs, int *npoints, int *nlayers, int *nlayers2pa, int *naggregates, double *taudp, double *omega, double *aod, double *albedo, double *surfbb, double *Atmosmean, double *aodmean, double *Albmean, double *Qbbmean, double *Eofs, double *PrinComps, bool *fail, int *message_len, char *message, int *trace_len, char *trace);
    void pca_eigensolver_continuum_alb(int *Max_Eofs, int *maxpoints, int *maxlayers, int *maxlayers1, int *n_Eofs, int *npoints, int *nlayers, int *nlayers1, double *taudp, double *albedo, double *Atmosmean, double *Albmean, double *Eofs, double *PrinComps, bool *fail, int *message_len, char *message, int *trace_len, char *trace);

    // pca_correction_plus.f90 (test only, module procedures without
    // bind(C), so the gfortran names; LOGICAL is a 4 byte int). The
    // Jacobian forms of the corrections: column (cplus), profile (pplus),
    // column and surface (csplus). Their "2M" forms take LD and FO, the
    // C++ correction_2m LD and 2S: the same formula with the second
    // intensity in the FO slot.
    void __pca_correction_plus_m_MOD_pca_3m_correction_cplus(int *max_eofs_2p1, int *Max_geoms, int *max_atmoswfs, int *do_Jacobian, int *n_eofs, int *npoints, int *ngeoms, int *n_atmoswfs, double *PrinComps, double *LC_PrinComps, double *I_LD, double *I_2S, double *I_FO, double *LC_LD, double *LC_2S, double *LC_FO, double *corrfacs, double *LC_corrfacs);
    void __pca_correction_plus_m_MOD_pca_2m_correction_cplus(int *max_eofs_2p1, int *Max_geoms, int *max_atmoswfs, int *do_Jacobian, int *n_eofs, int *npoints, int *ngeoms, int *n_atmoswfs, double *PrinComps, double *LC_PrinComps, double *I_LD, double *I_FO, double *LC_LD, double *LC_FO, double *corrfacs, double *LC_corrfacs);
    void __pca_correction_plus_m_MOD_pca_3m_correction_pplus(int *max_eofs_2p1, int *Max_geoms, int *maxlayers, int *max_atmoswfs, int *do_Jacobian, int *n_eofs, int *npoints, int *ngeoms, int *nlayers, int *n_atmoswfs, int *Kvary, int *Kpars, double *PrinComps, double *LP_PrinComps, double *I_LD, double *I_2S, double *I_FO, double *LP_LD, double *LP_2S, double *LP_FO, double *corrfacs, double *LP_corrfacs);
    void __pca_correction_plus_m_MOD_pca_2m_correction_pplus(int *max_eofs_2p1, int *Max_geoms, int *maxlayers, int *max_atmoswfs, int *do_Jacobian, int *n_eofs, int *npoints, int *ngeoms, int *nlayers, int *n_atmoswfs, int *Kvary, int *Kpars, double *PrinComps, double *LP_PrinComps, double *I_LD, double *I_FO, double *LP_LD, double *LP_FO, double *corrfacs, double *LP_corrfacs);
    void __pca_correction_plus_m_MOD_pca_3m_correction_csplus(int *max_eofs_2p1, int *Max_geoms, int *max_atmoswfs, int *max_surfacewfs, int *do_Jacobian, int *do_SJacobian, int *n_eofs, int *npoints, int *ngeoms, int *n_atmoswfs, int *n_surfacewfs, double *PrinComps, double *LC_PrinComps, double *LS_PrinComps, double *I_LD, double *I_2S, double *I_FO, double *LC_LD, double *LC_2S, double *LC_FO, double *LS_LD, double *LS_2S, double *LS_FO, double *corrfacs, double *LC_corrfacs, double *LS_corrfacs);
    void __pca_correction_plus_m_MOD_pca_2m_correction_csplus(int *max_eofs_2p1, int *Max_geoms, int *max_atmoswfs, int *max_surfacewfs, int *do_Jacobian, int *do_SJacobian, int *n_eofs, int *npoints, int *ngeoms, int *n_atmoswfs, int *n_surfacewfs, double *PrinComps, double *LC_PrinComps, double *LS_PrinComps, double *I_LD, double *I_FO, double *LC_LD, double *LC_FO, double *LS_LD, double *LS_FO, double *corrfacs, double *LC_corrfacs, double *LS_corrfacs);

    void pca_2m_correction(int *max_eofs_2p1, int *Max_geoms, int *n_eofs, int *npoints, int *ngeoms, double *PrinComps, double *intensity_LD_bin, double *intensity_2S_bin, double *Intensity_Corrfacs);
    void pca_3m_correction(int *max_eofs_2p1, int *Max_geoms, int *n_eofs, int *npoints, int *ngeoms, double *PrinComps, double *intensity_LD_bin, double *intensity_2S_bin, double *intensity_FO_bin, double *Intensity_Corrfacs);
}

namespace {
std::vector<Array<double, 2> > one_var(const Array<double, 1>& V)
{
  Array<double, 2> r(1, V.rows());
  r(0, Range::all()) = V;
  return std::vector<Array<double, 2> >{r};
}

void check_eigen(const PCAEigenSolverGeneric& G, const Array<double, 2>& Eofs_f,
                 const Array<double, 2>& Pc_f, const std::string& Msg)
{
  BOOST_TEST_CONTEXT(Msg) {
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

BOOST_FIXTURE_TEST_SUITE(pca_eigensolver, PcaFixture)

BOOST_AUTO_TEST_CASE(compare_with_fortran)
{
    int num_eofs = 4;

    std::vector<Array<double, 2> > gridded_data_g = gridded_data_generic();

    auto eigen_g = PCAEigenSolverGeneric(gridded_data_g, num_eofs);

    Array<double, 3> gridded_data_f = gridded_data_fortran();

    auto eigen_f = PCAEigenSolverFortran(gridded_data_f, num_eofs);

    int num_var = gridded_data_g.size();
    BOOST_CHECK_MATRIX_CLOSE_TOL(eigen_f.principal_components(), eigen_g.principal_components(), 1e-10);

    for (int ivar = 0; ivar < num_var; ivar++) {
        BOOST_CHECK_MATRIX_CLOSE_TOL(eigen_f.eof_properties()[ivar], eigen_g.eof_properties()[ivar], 1e-10);
        BOOST_CHECK_MATRIX_CLOSE_TOL(eigen_f.data_mean()[ivar], eigen_g.data_mean()[ivar], 1e-10);

        // These should always match since the routine is defined in the base class
        BOOST_CHECK_MATRIX_CLOSE_TOL(eigen_f.data_perturbations()[ivar], eigen_g.data_perturbations()[ivar], 1e-10);
    }
}

BOOST_AUTO_TEST_CASE(one_point)
{
    Range ra = Range::all();

    int num_eofs = 4;
    int num_points_used = 1; // Check for errors when using only 1 data point

    std::vector<Array<double, 2> > gridded_data_g = gridded_data_generic(num_points_used);

    auto eigen_g = PCAEigenSolverGeneric(gridded_data_g, num_eofs);

    Array<double, 3> gridded_data_f = gridded_data_fortran(num_points_used);

    auto eigen_f = PCAEigenSolverFortran(gridded_data_f, num_eofs);

    // Check that Fortran and C++ methods agree for 1 data point
    int num_var = gridded_data_g.size();
    BOOST_CHECK_MATRIX_CLOSE_TOL(eigen_f.principal_components(), eigen_g.principal_components(), 1e-10);

    for (int ivar = 0; ivar < num_var; ivar++) {
        BOOST_CHECK_MATRIX_CLOSE_TOL(eigen_f.eof_properties()[ivar], eigen_g.eof_properties()[ivar], 1e-10);
        BOOST_CHECK_MATRIX_CLOSE_TOL(eigen_f.data_mean()[ivar], eigen_g.data_mean()[ivar], 1e-10);

        // These should always match since the routine is defined in the base class
        BOOST_CHECK_MATRIX_CLOSE_TOL(eigen_f.data_perturbations()[ivar], eigen_g.data_perturbations()[ivar], 1e-10);

        // With only 1 data point the mean is the same as the input data
        BOOST_CHECK_MATRIX_CLOSE_TOL(gridded_data_g[ivar](ra, 0), exp(eigen_g.data_mean()[ivar]), 1e-10);
    }
}

BOOST_AUTO_TEST_CASE(correction)
{

    Range ra = Range::all();

    int num_eofs = 4;

    std::vector<Array<double, 2> > gridded_data_g = gridded_data_generic();

    auto eigen_g = PCAEigenSolverGeneric(gridded_data_g, num_eofs);

    // Use some real values extracted from the offline code, the numbers are
    // not that important given we will be comparing against the fortran code, but
    // its a good source for something with real variations instead of just
    // using some random numbers
    Array<double, 2> intensity_lidort(num_eofs*2+1, 1);
    intensity_lidort = 2.4064995192916996E-005, 2.3588829644955006E-005, 2.4566762449535553E-005, 2.6114228387539818E-005, 2.2182206896868496E-005, 2.5399849528192935E-005, 2.2847515948604265E-005, 2.4658610808848054E-005, 2.3495405676822065E-005;

    Array<double, 2> intensity_twostream(num_eofs*2+1, 1);
    intensity_twostream =  1.1095953790896775E-005, 1.0865986217343071E-005, 1.1340814520655838E-005, 1.2034765021963400E-005, 1.0233404237759563E-005, 1.1735165461935445E-005, 1.0514491219450307E-005, 1.1362391060291389E-005, 1.0841184599708410E-005;

    Array<double, 2> intensity_first_order(num_eofs*2+1, 1);
    intensity_first_order =  6.9918313186754838E-004, 7.0016319085633699E-004, 6.9817588710241810E-004, 7.0011172556585317E-004, 6.9811788370752247E-004, 7.0822910409202525E-004, 6.9018242119303706E-004, 6.9168810758034576E-004, 7.0673637868372610E-004;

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

    for (int eof_idx = 0; eof_idx < num_eofs; eof_idx++) {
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
    calc_correction_3m = eigen_g.correction_3m(lidort_mean, twostream_mean, first_order_mean, lidort_plus, twostream_plus, first_order_plus, lidort_minus, twostream_minus, first_order_minus);

    blitz::Array<double, 2> calc_correction_2m(num_data_points, nstokes);
    calc_correction_2m = eigen_g.correction_2m(lidort_mean, twostream_mean, lidort_plus, twostream_plus, lidort_minus, twostream_minus);

    blitz::Array<double, 2> expt_correction_3m(num_data_points, ngeoms, ColumnMajorArray<2>());
    blitz::Array<double, 2> expt_correction_2m(num_data_points, ngeoms, ColumnMajorArray<2>());

    int num_eofs_2p1 = num_eofs * 2 + 1;

    pca_3m_correction(&num_eofs_2p1, &ngeoms, &num_eofs, &num_data_points, &ngeoms, prin_comps.dataFirst(), intensity_lidort.dataFirst(), intensity_twostream.dataFirst(), intensity_first_order.dataFirst(), expt_correction_3m.dataFirst());
    pca_2m_correction(&num_eofs_2p1, &ngeoms, &num_eofs, &num_data_points, &ngeoms, prin_comps.dataFirst(), intensity_lidort.dataFirst(), intensity_twostream.dataFirst(), expt_correction_2m.dataFirst());

    BOOST_CHECK_MATRIX_CLOSE_TOL(expt_correction_3m(Range::all(), 0), calc_correction_3m(Range::all(), 0), 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(expt_correction_2m(Range::all(), 0), calc_correction_2m(Range::all(), 0), 1e-10);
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
    pca_eigensolver_alb(&num_eofs, &npts, &nlay, &nl21, &num_eofs, &npts,
                        &nlay, &nl2, &nl21, od.dataFirst(), ssa.dataFirst(),
                        alb.dataFirst(), amean.dataFirst(), &albmean,
                        eofs.dataFirst(), pc.dataFirst(), &fail, &mlen,
                        msg.dataFirst(), &tlen, trace.dataFirst());
    BOOST_CHECK(!fail);
    std::vector<Array<double, 2> > d = {od, ssa, one_var(alb)[0]};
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
    pca_eigensolver_continuum_alb(&num_eofs, &npts, &nlay, &nl1, &num_eofs,
                                  &npts, &nlay, &nl1, od.dataFirst(),
                                  alb.dataFirst(), amean.dataFirst(), &albmean,
                                  eofs.dataFirst(), pc.dataFirst(), &fail,
                                  &mlen, msg.dataFirst(), &tlen,
                                  trace.dataFirst());
    BOOST_CHECK(!fail);
    std::vector<Array<double, 2> > d = {od, one_var(alb)[0]};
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
    std::vector<Array<double, 2> > d = {od, ssa, aod};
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
    BOOST_TEST_CONTEXT("aggregates " << nagg2) {
      Array<double, 2> aod2(aod(Range(0, nagg2 - 1), Range::all()).copy());
      Array<double, 2> aod2c(nagg2, npts, ColumnMajorArray<2>());
      aod2c = aod2;
      {
        int nl2pa = 2 * nlay + nagg2 + 1;
        Array<double, 2> amean(nlay, 2, ColumnMajorArray<2>());
        Array<double, 1> aodmean(nagg2);
        Array<double, 2> eofs(num_eofs, nl2pa, ColumnMajorArray<2>());
        double albmean;
        GuardedFlag f = {0xAA, true, {0xBB, 0xBB, 0xBB}};
        pca_eigensolver_aer_alb(&num_eofs, &npts, &nlay, &nl2pa, &nagg2,
                                &num_eofs, &npts, &nlay, &nl2pa, &nagg2,
                                od.dataFirst(), ssa.dataFirst(),
                                aod2c.dataFirst(), alb.dataFirst(),
                                amean.dataFirst(), aodmean.dataFirst(),
                                &albmean, eofs.dataFirst(), pc.dataFirst(),
                                &f.fail, &mlen, msg.dataFirst(), &tlen,
                                trace.dataFirst());
        BOOST_CHECK(!f.fail);
        BOOST_CHECK_EQUAL((int) f.before, 0xAA);
        for(int i = 0; i < 3; ++i)
          BOOST_CHECK_EQUAL((int) f.after[i], 0xBB);
        std::vector<Array<double, 2> > d = {od, ssa, aod2c, one_var(alb)[0]};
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
        GuardedFlag f = {0xAA, true, {0xBB, 0xBB, 0xBB}};
        pca_eigensolver_aer_alb_qbb(&num_eofs, &npts, &nlay, &nl2pa, &nagg2,
                                    &num_eofs, &npts, &nlay, &nl2pa, &nagg2,
                                    od.dataFirst(), ssa.dataFirst(),
                                    aod2c.dataFirst(), alb.dataFirst(),
                                    bb.dataFirst(), amean.dataFirst(),
                                    aodmean.dataFirst(), &albmean, &qbbmean,
                                    eofs.dataFirst(), pc.dataFirst(), &f.fail,
                                    &mlen, msg.dataFirst(), &tlen,
                                    trace.dataFirst());
        BOOST_CHECK(!f.fail);
        BOOST_CHECK_EQUAL((int) f.before, 0xAA);
        for(int i = 0; i < 3; ++i)
          BOOST_CHECK_EQUAL((int) f.after[i], 0xBB);
        std::vector<Array<double, 2> > d = {od, ssa, aod2c, one_var(alb)[0],
                                            one_var(bb)[0]};
        PCAEigenSolverGeneric g(d, num_eofs);
        check_eigen(g, eofs, pc, "pca_eigensolver_aer_alb_qbb");
        BOOST_CHECK_CLOSE(albmean, g.data_mean()[3](0), 1e-10);
        BOOST_CHECK_CLOSE(qbbmean, g.data_mean()[4](0), 1e-10);
      }
    }
  }
}

BOOST_AUTO_TEST_SUITE_END()
