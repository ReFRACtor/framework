#include "connor_error_analysis.h"
using namespace FullPhysics;
using namespace blitz;

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(ConnorErrorAnalysis, ErrorAnalysis)
.def(luabind::constructor<const boost::shared_ptr<ConnorSolver>&,
     const boost::shared_ptr<RtAtmosphere>&,
     const boost::shared_ptr<ForwardModel>&,
     const boost::shared_ptr<Observation>&>())
REGISTER_LUA_END()
// clang-format on
#endif

    //-----------------------------------------------------------------------
    /// Constructor. As for ErrorAnalysis, Atm must be an AtmosphereStandard.
    //-----------------------------------------------------------------------

    ConnorErrorAnalysis::ConnorErrorAnalysis(
        const boost::shared_ptr<ConnorSolver>& Solver,
        const boost::shared_ptr<RtAtmosphere>& Atm,
        const boost::shared_ptr<ForwardModel>& Fm,
        const boost::shared_ptr<Observation>& Inst_meas)
  : ErrorAnalysis(Atm, Fm, Inst_meas),
solver(Solver)
{
}

//-----------------------------------------------------------------------
/// Return the reduced chisq for band
//-----------------------------------------------------------------------

double ConnorErrorAnalysis::reduced_chisq(int Band) const
{
  FeDisableException disable_fp;
  boost::optional<blitz::Range> pr = fm->stacked_pixel_range(Band);
  if(!pr || solver->residual().rows() == 0)
    return 0;
  return chisq_measure_norm(solver->residual()(*pr),
                            solver->residual_covariance_diagonal()(*pr));
}
