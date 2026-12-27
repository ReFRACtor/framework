#include "fe_disable_exception.h"

using namespace FullPhysics;

// Here rather than in the header, because HAVE_FEENABLEEXCEPT is only defined
// in framework's own build. Mac doesn't have feenableexcept, a GNU extension.

FeDisableException::FeDisableException()
{
#ifdef HAVE_FEENABLEEXCEPT
  fegetexceptflag(&initial_flag, FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW);
  initial_trap = fedisableexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW);
#endif
}

FeDisableException::~FeDisableException()
{
#ifdef HAVE_FEENABLEEXCEPT
  feclearexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW);
  fesetexceptflag(&initial_flag, FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW);
  feenableexcept(initial_trap);
#endif
}
