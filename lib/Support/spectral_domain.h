#pragma once
#include "printable.h"
#include "unit.h"
#include "array_ad.h"
#include "array_with_unit.h"
#include <blitz/array.h>

namespace FullPhysics {
/****************************************************************/ /**
  For different instruments, it is more natural to either work with
  wavenumbers (e.g., GOSAT) or wavelength (e.g., OCO). Most of our
  code doesn't care if we are using wavenumber or wavelength, so we
  have this one class that can be either. For code that needs one or
  the other, we supply conversion routines to present the data as
  either wavenumber or wavelength.

  As far as I can determine, there isn't any commonly used name that
  means "either wavelength or wavenumber". We've named this
  "SpectralDomain", where "Domain" is used like "Domain and Range" of
  a function, i.e., this is the X-axis of a spectral plot. Perhaps a
  better name will arise and we can rename this class.

  This class is essentially just a blitz::array with units, and the
  additional functionality to convert to wavenumber or wavelength.

  Note that there are a few closely related classes, with similar 
  sounding names. See \ref spectrumdoxygen for a description of each
  of these.
*******************************************************************/
class SpectralDomain : public Printable<SpectralDomain> {
public:
  enum TypePreference : int { PREFER_WAVENUMBER, PREFER_WAVELENGTH };

  /// A copy has its own data, so changing one of the two leaves the other
  /// as it is. (Copying an ArrayAd or a blitz::Array shares the data.)
  SpectralDomain(const SpectralDomain& sd)
    : data_(sd.data_.copy()), sindex_(sd.sindex_.copy()), units_(sd.units_)
  {
  }
  SpectralDomain(SpectralDomain&& sd) noexcept { take(sd); }

  ~SpectralDomain() override = default;

  SpectralDomain(const ArrayAd<double, 1>& Data, const Unit& U);
  // Implicit: the radiative transfer functions are called with a plain grid
  // NOLINTNEXTLINE(google-explicit-constructor)
  SpectralDomain(const blitz::Array<double, 1>& Data,
                 const Unit& Units = units::inv_cm);
  // NOLINTNEXTLINE(google-explicit-constructor)
  SpectralDomain(const ArrayWithUnit<double, 1>& Data);
  SpectralDomain(const ArrayAd<double, 1>& Data,
                 const blitz::Array<int, 1>& Sindex, const Unit& U);
  SpectralDomain(const blitz::Array<double, 1>& Data,
                 const blitz::Array<int, 1>& Sindex,
                 const Unit& Units = units::inv_cm);
  SpectralDomain(const ArrayWithUnit<double, 1>& Data,
                 const blitz::Array<int, 1>& Sindex);

  //-----------------------------------------------------------------------
  /// Return data. This is either wavenumber or wavelength. This member
  /// function is intended for classes that don't care which one we are
  /// using. If you do care, then you should call either wavenumber or
  /// wavelength.
  ///
  /// Note that this is a reference to the actual data, so if you intend
  /// on modifying this you should make a deep copy.
  //-----------------------------------------------------------------------

  const blitz::Array<double, 1>& data() const { return data_.value(); }

  //-----------------------------------------------------------------------
  /// Underlying data, possibly with a Jacobian. The jacobian may have
  /// size 0.
  //-----------------------------------------------------------------------

  const ArrayAd<double, 1>& data_ad() const { return data_; }

  //-----------------------------------------------------------------------
  /// Return sample index. This may be empty if we aren't dealing with
  /// the lower resolution grid that maps to a sample index. If present,
  /// this gives the sample index for each of the data() points.
  ///
  /// Note that by convention the sample index is 1 based, so the first
  /// sample index is 1 rather than zero.
  //-----------------------------------------------------------------------

  const blitz::Array<int, 1>& sample_index() const { return sindex_; }

  //-----------------------------------------------------------------------
  /// Units that go with data()
  //-----------------------------------------------------------------------

  Unit units() const { return units_; }

  //-----------------------------------------------------------------------
  /// Clones object into a new copy
  //-----------------------------------------------------------------------

  SpectralDomain clone() const;

  //-----------------------------------------------------------------------
  /// Helper methods to give the size of the data
  //-----------------------------------------------------------------------

  int rows() const { return data_.rows(); }
  int size() const { return data_.rows(); }

  //-----------------------------------------------------------------------
  /// Indicate if this class prefers wavelength or wavenumber. This is
  /// what data() is.
  //-----------------------------------------------------------------------

  TypePreference type_preference() const
  {
    return (units_.is_commensurate(units::inv_cm) ? PREFER_WAVENUMBER
                                                  : PREFER_WAVELENGTH);
  }

  blitz::Array<double, 1> convert_wave(const Unit& Units) const;
  ArrayAd<double, 1> convert_wave_ad(const Unit& Units) const;
  blitz::Array<double, 1> wavenumber(const Unit& Units = units::inv_cm) const;
  blitz::Array<double, 1> wavelength(const Unit& Units = units::micron) const;
  ArrayWithUnit<double, 1> photon_to_radiance_factor() const;
  SpectralDomain add_padding(const DoubleWithUnit& padding) const;
  void print(std::ostream& Os) const { Os << "SpectralDomain"; }

  /// We can define != in terms of this operator.
  //-----------------------------------------------------------------------
  // TODO: Add robustness by converting to common unit instead of require ==
  bool operator==(const SpectralDomain& A) const
  {
    return (A.data_ == this->data_) && (A.units_ == this->units_);
  }
  bool operator!=(const SpectralDomain& A) const { return !(A == *this); }

  // Not the default ones: assigning a blitz::Array copies into the array on
  // the left, which has to have the right size already. SWIG uses the
  // assignment for directors.
  SpectralDomain& operator=(const SpectralDomain& sd)
  {
    if(this != &sd) {
      data_.reference(sd.data_.copy());
      sindex_.reference(sd.sindex_.copy());
      units_ = sd.units_;
    }
    return *this;
  }
  SpectralDomain& operator=(SpectralDomain&& sd) noexcept
  {
    if(this != &sd)
      take(sd);
    return *this;
  }

  SpectralDomain() = default;

private:
  ArrayAd<double, 1> data_;
  blitz::Array<int, 1> sindex_;
  Unit units_;

  // Take the data of sd without copying it, and leave sd empty, so that the
  // two don't share it
  void take(SpectralDomain& sd)
  {
    data_.reference(sd.data_);
    sindex_.reference(sd.sindex_);
    units_ = sd.units_;
    sd.data_.reference(ArrayAd<double, 1>());
    sd.sindex_.reference(blitz::Array<int, 1>());
  }
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(SpectralDomain);
