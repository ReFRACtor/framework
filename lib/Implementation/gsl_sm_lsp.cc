#include <stdlib.h>
#include <fp_gsl_matrix.h>
#include <gsl_sm_lsp.h>
#include <cmath>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_math.h>


using namespace FullPhysics;


int gsl_sm_lsp_f(const gsl_vector *x, void *data, gsl_vector *f)
{
  FullPhysics::NLLSProblem *lsp = (FullPhysics::NLLSProblem *) data;
  blitz::Array<double, 1> b_x(GslVector(const_cast<gsl_vector*>(x), false).blitz_array());
  blitz::Array<double, 1> b_f(lsp->residual_x(b_x));
  // This GSL solver rejects a step only if the norm of the residual is >= the
  // current one, which is false for a NaN, so it accepts a point where the
  // residual is a NaN. Give it a huge residual instead: it rejects the
  // step and tries a shorter one.
  for(int i = 0; i < b_f.rows(); ++i)
    if(!std::isfinite(b_f(i))) {
      gsl_vector_set_zero(f);
      gsl_vector_set(f, 0, GSL_SQRT_DBL_MAX);
      return GSL_SUCCESS;
    }
  gsl_vector_memcpy(f, GslVector(b_f).gsl());

  return GSL_SUCCESS;
}

int gsl_sm_lsp_j(const gsl_vector *x, void *data, gsl_matrix *j)
{
  FullPhysics::NLLSProblem *lsp = (FullPhysics::NLLSProblem *) data;
  blitz::Array<double, 1> b_x(GslVector(const_cast<gsl_vector*>(x), false).blitz_array());
  blitz::Array<double, 2> b_j(lsp->jacobian_x(b_x));
  // GSL would go on with a NaN and call the result a solution
  for(int i = 0; i < b_j.rows(); ++i)
    for(int k = 0; k < b_j.cols(); ++k)
      if(!std::isfinite(b_j(i, k)))
        return GSL_EBADFUNC;
  gsl_matrix_memcpy(j, GslMatrix(b_j).gsl());

  return GSL_SUCCESS;
}

gsl_multifit_nlinear_fdf gsl_sm_get_lsp_fdf(const FullPhysics::NLLSProblem *lsp)
{
  gsl_multifit_nlinear_fdf fdf;
  fdf.f = gsl_sm_lsp_f;
  fdf.df = gsl_sm_lsp_j;  /* set to NULL for finite-difference Jacobian */
  fdf.fvv = NULL;         /* no geodesic acceleration */
  fdf.n = lsp->residual_size();
  fdf.p = lsp->expected_parameter_size();
  fdf.params = (void *) lsp;
  return fdf;
}
