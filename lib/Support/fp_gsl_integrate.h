#pragma once
#include <boost/function.hpp>
#include <boost/utility.hpp>
#include <gsl/gsl_integration.h>
#include <vector>

namespace FullPhysics {

/****************************************************************/ /**
  This is a thin wrapper around the GSL integration functions
  gsl_integration_qags and, with breakpoints, gsl_integration_qagp.
  They choose the rule themselves, so the argument "key" is ignored.
*******************************************************************/
class GslIntegrate : public boost::noncopyable {
public:
  explicit GslIntegrate(int Max_intervals = 1000);
  virtual ~GslIntegrate();
  GslIntegrate(const GslIntegrate&) = delete;
  GslIntegrate& operator=(const GslIntegrate&) = delete;
  void integrate_err_est(const boost::function<double(double)>& F, double xmin,
                         double xmax, double& Res, double& Error_est,
                         double eps_abs = 0.0, double eps_rel = 1e-8,
                         int key = GSL_INTEG_GAUSS15) const;
  void integrate_err_est(const boost::function<double(double)>& F, double xmin,
                         double xmax, const std::vector<double>& breakpoints,
                         double& Res, double& Error_est, double eps_abs = 0.0,
                         double eps_rel = 1e-8,
                         int key = GSL_INTEG_GAUSS15) const;

  double integrate(const boost::function<double(double)>& F, double xmin,
                   double xmax, double eps_abs = 0.0, double eps_rel = 1e-8,
                   int key = GSL_INTEG_GAUSS15) const;
  double integrate(const boost::function<double(double)>& F, double xmin,
                   double xmax, const std::vector<double>& breakpoints,
                   double eps_abs = 0.0, double eps_rel = 1e-8,
                   int key = GSL_INTEG_GAUSS15) const;

private:
  gsl_integration_workspace* w;
  int max_ninterval{1000};
};

}
