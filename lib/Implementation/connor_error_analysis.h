#ifndef CONNOR_ERROR_ANALYSIS_H
#define CONNOR_ERROR_ANALYSIS_H
#include "connor_solver.h"
#include "error_analysis.h"

namespace FullPhysics {
/****************************************************************//**
  ErrorAnalysis of a retrieval done with the old ConnorSolver, which
  doesn't have a MaxAPosteriori. The error analysis is the same, only
  the solution comes from the solver.
*******************************************************************/

class ConnorErrorAnalysis : public ErrorAnalysis {
public:
  ConnorErrorAnalysis(const boost::shared_ptr<ConnorSolver>& Solver,
                      const boost::shared_ptr<RtAtmosphere>& Atm,
                      const boost::shared_ptr<ForwardModel>& Fm,
                      const boost::shared_ptr<Observation>& Inst_meas);
  virtual ~ConnorErrorAnalysis() {}
  virtual blitz::Array<double, 1> residual() const
  { return solver->residual(); }
  virtual blitz::Array<double, 2> aposteriori_covariance() const
  { return solver->aposteriori_covariance(); }
  virtual blitz::Array<double, 2> apriori_covariance() const
  { return solver->apriori_covariance(); }
  virtual blitz::Array<double, 2> averaging_kernel() const
  { return solver->averaging_kernel(); }
  virtual double reduced_chisq(int Band) const;
  virtual void print(std::ostream& Os) const
  { Os << "ConnorErrorAnalysis"; }
private:
  boost::shared_ptr<ConnorSolver> solver;
};
}
#endif
