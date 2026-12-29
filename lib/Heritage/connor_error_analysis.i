%include "fp_common.i"
%{
#include "connor_error_analysis.h"
%}
%base_import(error_analysis)
%import "connor_solver.i"
%fp_shared_ptr(FullPhysics::ConnorErrorAnalysis);

namespace FullPhysics {
class ConnorErrorAnalysis : public ErrorAnalysis {
public:
  ConnorErrorAnalysis(const boost::shared_ptr<ConnorSolver>& Solver,
                      const boost::shared_ptr<ForwardModel>& Fm,
                      const boost::shared_ptr<Observation>& Inst_meas);
  virtual ~ConnorErrorAnalysis();
};
}
