#include "xsec_table_imp_base.h"
#include "fp_serialize_support.h"
#include <cmath>
#include <iomanip>

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void XSecTableImpBase::serialize(Archive& ar,
                                 [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(XSecTable) & FP_NVP(spectral_grid_values) &
      FP_NVP(conversion_factor) & FP_NVP(xsec_units) & FP_NVP(data_interp);
}

FP_IMPLEMENT(XSecTableImpBase);

XSecTableImpBase::XSecTableImpBase(
    const ArrayWithUnit<double, 1>& Spectral_grid,
    const ArrayWithUnit<double, 2>& XSec_values, double Conversion_factor)
  : spectral_grid_values(Spectral_grid), conversion_factor(Conversion_factor)
{
  init_interpolation(XSec_values);
}

XSecTableImpBase::XSecTableImpBase(
    const ArrayWithUnit<double, 1>& Spectral_grid,
    const std::vector<boost::shared_ptr<LinearInterpolate<double, double>>>
        Data_interp,
    const Unit& Data_units, double Conversion_factor)
  : spectral_grid_values(Spectral_grid), conversion_factor(Conversion_factor),
    xsec_units(Data_units), data_interp(Data_interp)
{
}

void XSecTableImpBase::init_interpolation(
    const ArrayWithUnit<double, 2>& xsec_values)
{
  if(xsec_values.cols() < 1 || xsec_values.rows() < 2) {
    throw Exception("No cross section values defined");
  }

  if(xsec_values.rows() != spectral_grid_values.rows()) {
    Exception err;
    err << "The number of cross section values: " << xsec_values.rows()
        << " must be the same as the number of spectral grid values: "
        << spectral_grid_values.rows();
    throw err;
  }

  xsec_units = xsec_values.units;

  using lin_interp_type = LinearInterpolate<double, double>;

  for(int xsec_values_col = 0; xsec_values_col < xsec_values.cols();
      xsec_values_col++) {
    Array<double, 1> col_values(xsec_values.rows());
    col_values = xsec_values.value(Range::all(), xsec_values_col);

    boost::shared_ptr<lin_interp_type> col_interp(new lin_interp_type(
        spectral_grid_values.value.begin(), spectral_grid_values.value.end(),
        col_values.begin()));
    data_interp.push_back(col_interp);
  }
}

//-----------------------------------------------------------------------
/// The spectral point in the units of the table's grid, checked to be in
/// the table.
//-----------------------------------------------------------------------

double XSecTableImpBase::table_point(const DoubleWithUnit& spectral_point) const
{
  double x = spectral_point.convert_wave(spectral_grid_values.units).value;
  double first = spectral_grid_values.value(0);
  double last = spectral_grid_values.value(spectral_grid_values.rows() - 1);
  // A window that ends where the table ends can be a little outside of it
  // after its conversion between wavelength and wavenumber, or in single
  // precision.
  const double tolerance = 1e-6;
  if(!(x >= first - tolerance * std::abs(first) &&
       x <= last + tolerance * std::abs(last))) {
    Exception err;
    err << std::setprecision(10) << "The cross section table has data from "
        << first << " to " << last << " " << spectral_grid_values.units.name()
        << ", but it is asked for " << x << " "
        << spectral_grid_values.units.name();
    throw err;
  }
  return x;
}

const DoubleWithUnit
XSecTableImpBase::cross_section_value(DoubleWithUnit& spectral_point) const
{
  double interp_point = table_point(spectral_point);

  return DoubleWithUnit((*data_interp[0])(interp_point) / conversion_factor,
                        xsec_units);
}

const ArrayWithUnit<double, 1> XSecTableImpBase::cross_section_coefficients(
    DoubleWithUnit& spectral_point) const
{
  if(data_interp.size() <= 1) {
    return ArrayWithUnit<double, 1>(Array<double, 1>(0), xsec_units);
  }

  double interp_point = table_point(spectral_point);

  Array<double, 1> coeffs(static_cast<int>(data_interp.size() - 1));

  for(int coeff_col = 1; coeff_col < static_cast<int>(data_interp.size());
      coeff_col++) {
    coeffs(coeff_col - 1) =
        (*data_interp[static_cast<std::size_t>(coeff_col)])(interp_point) /
        conversion_factor;
  }

  return ArrayWithUnit<double, 1>(coeffs, xsec_units);
}
