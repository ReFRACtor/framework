#ifndef SPURR_FAILURE_MESSAGE_H
#define SPURR_FAILURE_MESSAGE_H
#include "spurr_interface_types.h"
#include <string>

namespace FullPhysics {
/****************************************************************/ /**
  The reasons LIDORT, VLIDORT and their BRDF supplements give for a
  failure, for the exception that the masters' run() throws. Only
  what the Fortran filled in: no empty fields and no status codes. The
  whole status stays in the master object.
*******************************************************************/

/// An input check failure gives each check message, followed by its
/// action, a calculation failure its message and traces. success is
/// the solver's value for a status without error.
std::string spurr_failure_message(const Spurr_Exception_Handling_Base& status,
                                  int success);

/// The output messages of a BRDF supplement
std::string
spurr_failure_message(const Spurr_Brdf_Output_Exception_Handling_Base& status);
}
#endif
