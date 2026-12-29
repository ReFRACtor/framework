#include "ils_grating.h"
#include "fp_serialize_support.h"
#include "hdf_file.h"
#include "ostream_pad.h"
#include "fp_logger.h"
#include <algorithm>
#include <boost/lexical_cast.hpp>
using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void IlsGrating::serialize(Archive& ar,
                           [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(IlsImpBase) & FP_NVP(ils_func);
}

FP_IMPLEMENT(IlsGrating);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(IlsGrating, Ils)
.def(luabind::constructor<const boost::shared_ptr<SampleGrid>&, const boost::shared_ptr<IlsFunction>&>())
.def(luabind::constructor<const boost::shared_ptr<SampleGrid>&, const boost::shared_ptr<IlsFunction>&, DoubleWithUnit&>())
REGISTER_LUA_END()
// clang-format on
#endif

IlsGrating::IlsGrating(const boost::shared_ptr<SampleGrid>& Sample_grid,
                       const boost::shared_ptr<IlsFunction>& Ils_func,
                       const DoubleWithUnit& Ils_half_width)
  : IlsImpBase(Sample_grid, Ils_half_width), ils_func(Ils_func)
{
}

//-----------------------------------------------------------------------
/// The half width in the units of the pixel grid. It is a width, so
/// convert_wave, which is for a position, can't take it from wavelength to
/// wavenumber or back.
//-----------------------------------------------------------------------

double IlsGrating::half_width(const Unit& Grid_unit) const
{
  const DoubleWithUnit w = high_res_extension();
  if(w.value == 0)
    return 0;
  if(!w.units.is_commensurate(Grid_unit)) {
    Exception err;
    err << "The ILS half width " << w
        << " is not commensurate with the units of the sample grid, "
        << Grid_unit.name();
    throw err;
  }
  return w.convert(Grid_unit).value;
}

//-----------------------------------------------------------------------
/// The result is divided by the integral of the response, which is 0 when
/// no high resolution point lies where the ILS function has a response
/// (a grid too coarse for a table, which gives 0 outside of its range).
//-----------------------------------------------------------------------

void IlsGrating::check_norm(double Norm, double Wn_center, int Index) const
{
  if(Norm != 0)
    return;
  Exception err;
  err << "The ILS response is 0 at all the high resolution grid points for "
      << "sample grid index: " << Index << " with the center " << Wn_center
      << ". The high resolution grid may be too coarse for the ILS.";
  throw err;
}

// See base class for description.
blitz::Array<double, 1>
IlsGrating::apply_ils(const blitz::Array<double, 1>& Hres_wn,
                      const blitz::Array<double, 1>& Hres_rad,
                      const std::vector<int>& Pixel_list) const
{
  if(Hres_wn.rows() != Hres_rad.rows()) {
    Exception err;
    err << "wave_number and radiance need to be the same size, they have sizes "
        << Hres_wn.rows() << " and " << Hres_rad.rows();
    throw err;
  }

  const SpectralDomain pixel_grid = sample_grid()->pixel_grid();
  const double width = half_width(pixel_grid.units());
  Array<double, 1> disp_wn(pixel_grid.data());
  ArrayAd<double, 1> response;
  Array<double, 1> res(static_cast<int>(Pixel_list.size()));

  for(int i = 0; i < res.rows(); ++i) {
    // Find the range of Hres_wn that lie within
    // wn_center +- high_res_extension

    double wn_center = disp_wn(Pixel_list[static_cast<std::size_t>(i)]);
    double wn_center_left = wn_center - width;
    double wn_center_right = wn_center + width;

    if(wn_center_left < Hres_wn.data()[0] ||
       wn_center_right > Hres_wn.data()[Hres_wn.rows() - 1]) {
      std::cout << "At sample grid index: " << i << ", ILS center range: ["
                << wn_center_left << ", " << wn_center_right << "]"
                << " exceeds the bounds of the high resolution grid range: ["
                << Hres_wn.data()[0] << ", "
                << Hres_wn.data()[Hres_wn.rows() - 1] << "]\n";
    }

    Array<double, 1>::const_iterator itmin =
        std::ranges::lower_bound(Hres_wn, wn_center_left);
    Array<double, 1>::const_iterator itmax =
        std::ranges::lower_bound(Hres_wn, wn_center_right);
    int jmin =
        (itmin == Hres_wn.end() ? Hres_wn.rows() - 1 : itmin.position()(0));
    int jmax =
        (itmax == Hres_wn.end() ? Hres_wn.rows() - 1 : itmax.position()(0));

    // Range(jmin, jmax) holds jmax - jmin + 1 points, and the
    // trapezoid integration needs 2.
    if(jmax - jmin < 1) {
      Exception err;
      err << "Only " << (jmax - jmin + 1)
          << " high resolution grid points available "
          << "from high resolution grid range: [" << Hres_wn.data()[0] << ", "
          << Hres_wn.data()[Hres_wn.rows() - 1] << "] "
          << "for sample grid index: " << i << " using ILS center range: ["
          << wn_center_left << ", " << wn_center_right << "]. "
          << "At least two needed.";
      throw err;
    }

    Range r(jmin, jmax);

    // Convolve with response

    ils_func->ils(wn_center, Hres_wn(r), response);
    Array<double, 1> conv(response.value() * Hres_rad(r));

    // And integrate to get pixel value.

    const double normfact = integrate(Hres_wn(r), response.value());
    check_norm(normfact, wn_center, i);
    res(i) = integrate(Hres_wn(r), conv) / normfact;
  }

  return res;
}

//-----------------------------------------------------------------------
/// Simple trapezoid rule for integration.
//-----------------------------------------------------------------------

double IlsGrating::integrate(const blitz::Array<double, 1>& x,
                             const blitz::Array<double, 1>& y) const
{
  double res = 0;

  for(int i = 1; i < x.rows(); ++i) {
    res += (x(i) - x(i - 1)) * (y(i) + y(i - 1));
  }

  return res / 2.0;
}

//-----------------------------------------------------------------------
/// Simple trapezoid rule for integration.
//-----------------------------------------------------------------------

AutoDerivative<double> IlsGrating::integrate(const blitz::Array<double, 1>& x,
                                             const ArrayAd<double, 1>& y) const
{
  double resv = 0;
  Array<double, 1> resgrad(y.number_variable());
  resgrad = 0;

  // A constant y may have an empty Jacobian, which can't be sliced
  bool have_jac = !y.is_constant();
  for(int i = 1; i < x.rows(); ++i) {
    double t = x(i) - x(i - 1);
    resv += t * (y.value()(i) + y.value()(i - 1));
    if(have_jac)
      resgrad += t * (y.jacobian()(i, Range::all()) +
                      y.jacobian()(i - 1, Range::all()));
  }

  resv /= 2.0;
  resgrad /= 2.0;
  return AutoDerivative<double>(resv, resgrad);
}

// See base class for description.
ArrayAd<double, 1>
IlsGrating::apply_ils(const blitz::Array<double, 1>& Hres_wn,
                      const ArrayAd<double, 1>& Hres_rad,
                      const std::vector<int>& Pixel_list) const
{
  firstIndex i1;
  secondIndex i2;

  if(Hres_wn.rows() != Hres_rad.rows()) {
    Exception err;
    err << "wave_number and radiance need to be the same size, they have sizes "
        << Hres_wn.rows() << " and " << Hres_rad.rows();
    throw err;
  }

  const SpectralDomain pixel_grid = sample_grid()->pixel_grid();
  const double width = half_width(pixel_grid.units());
  ArrayAd<double, 1> disp_wn(pixel_grid.data_ad());
  ArrayAd<double, 1> res(
      static_cast<int>(Pixel_list.size()),
      std::max(disp_wn.number_variable(), Hres_rad.number_variable()));
  // A few scratch variables, defined outside of loop so we don't keep
  // recreating them.
  Array<double, 1> one(1);
  one = 1;
  Array<double, 1> normfact_grad(disp_wn.number_variable());
  ArrayAd<double, 1> conv(1, res.number_variable());
  ArrayAd<double, 1> response;

  for(int i = 0; i < res.rows(); ++i) {
    // Find the range of Hres_wn that lie within
    // wn_center +- high_res_extension

    AutoDerivative<double> wn_center =
        disp_wn(Pixel_list[static_cast<std::size_t>(i)]);
    double wn_center_left = wn_center.value() - width;
    double wn_center_right = wn_center.value() + width;

    if(wn_center_left < Hres_wn.data()[0] ||
       wn_center_right > Hres_wn.data()[Hres_wn.rows() - 1]) {
      Logger::warning()
          << "At sample grid index: " << i << ", ILS center range: ["
          << wn_center_left << ", " << wn_center_right << "]"
          << " exceeds the bounds of the high resolution grid range: ["
          << Hres_wn.data()[0] << ", " << Hres_wn.data()[Hres_wn.rows() - 1]
          << "]\n";
    }

    Array<double, 1>::const_iterator itmin =
        std::ranges::lower_bound(Hres_wn, wn_center_left);
    Array<double, 1>::const_iterator itmax =
        std::ranges::lower_bound(Hres_wn, wn_center_right);

    int jmin =
        (itmin == Hres_wn.end() ? Hres_wn.rows() - 1 : itmin.position()(0));
    int jmax =
        (itmax == Hres_wn.end() ? Hres_wn.rows() - 1 : itmax.position()(0));

    // Range(jmin, jmax) holds jmax - jmin + 1 points, and the
    // trapezoid integration needs 2.
    if(jmax - jmin < 1) {
      Exception err;
      err << "Only " << (jmax - jmin + 1)
          << " high resolution grid points available "
          << "from high resolution grid range: [" << Hres_wn.data()[0] << ", "
          << Hres_wn.data()[Hres_wn.rows() - 1] << "] "
          << "for sample grid index: " << i << " using ILS center range: ["
          << wn_center_left << ", " << wn_center_right << "]. "
          << "At least two needed.";
      throw err;
    }

    Range r(jmin, jmax);

    // Convolve with response

    // For speed, we just calculate dresponse/dwn_center. This along
    // with the chain rule is enough to calculate the Jacobian, and is
    // faster.
    AutoDerivative<double> wn_center2(wn_center.value(), one);
    ils_func->ils(wn_center2, Hres_wn(r), response);

    // Response may not be normalized, so calculate normalization
    // factor.
    AutoDerivative<double> normfact_dwn = integrate(Hres_wn(r), response);
    check_norm(normfact_dwn.value(), wn_center.value(), i);
    // Convert gradient from dwn_center to dState
    normfact_grad = normfact_dwn.gradient()(0) * wn_center.gradient();
    AutoDerivative<double> normfact(normfact_dwn.value(), normfact_grad);

    conv.resize(response.rows(), res.number_variable());
    conv.value() = response.value() * Hres_rad(r).value();

    if(!Hres_rad.is_constant() && !wn_center.is_constant())
      conv.jacobian() =
          response.value()(i1) * Hres_rad(r).jacobian()(i1, i2) +
          response.jacobian()(Range::all(), 0)(i1)*wn_center.gradient()(i2) *
              Hres_rad(r).value()(i1);
    else if(!wn_center.is_constant())
      conv.jacobian() =
          response.jacobian()(Range::all(), 0)(i1)*wn_center.gradient()(i2) *
          Hres_rad(r).value()(i1);
    else if(!Hres_rad.is_constant()) {
      conv.jacobian() = response.value()(i1) * Hres_rad(r).jacobian()(i1, i2);
    }

    res(i) = integrate(Hres_wn(r), conv) / normfact;
  }

  return res;
}

void IlsGrating::print(std::ostream& Os) const
{
  Os << "IlsGrating:\n";
  OstreamPad opad(Os, "  ");
  opad << *sample_grid() << "\n"
       << *ils_func << "\n"
       << "Half Width: " << high_res_extension() << "\n";
  opad.strict_sync();
}
