#pragma once

#include "auto_derivative.h"

// Computes black body function plus derivative using LIDORT get_planckfunction_plus
namespace FullPhysics {

double planck(double wn, double temperature);
AutoDerivative<double> planck(double wn, double temperature,
                              const blitz::Array<double, 1>& gradient);

}
