#pragma once
#include "printable.h"
#include "unit.h"
#include "array_with_unit.h"
#include "array_ad.h"

namespace FullPhysics {
/****************************************************************/ /**
  We have a number of different spectrums that appear in different
  parts of the code. The spectrum may represent radiances, solar
  spectrum, solar absorption spectrum, etc. In addition to different
  units, the value may have a Jacobian associated with it (e.g., the
  results for RadiativeTransfer), or an uncertainty (e.g., the Level
  1b data). For many purposes, it is convenient to treat these as
  essentially the same thing.

  This class captures this behavior. The data can be accessed just as
  data, as data possibly with a Jacobian, and possibly with an
  associated uncertainty. The data will always be present, but
  depending on the type of Spectrum the uncertainty or jacobian may be
  zero size arrays, indicating they aren't present.

  Similar to SpectralDomain, there doesn't seem to be a commonly used
  name for "stuff that is the Y-axis of a spectral plot". We use the
  name "SpectralRange" where "Range" is used like "Domain and Range"
  of a function. Perhaps a better name will arise and we can rename
  this class.

  Note that there are a few closely related classes, with similar 
  sounding names. See \ref spectrumdoxygen for a description of each
  of these.
*******************************************************************/
class SpectralRange : public Printable<SpectralRange> {
public:
  explicit SpectralRange(const ArrayWithUnit<double, 1>& Data)
    : data_(Data.value), units_(Data.units)
  {
  }
  SpectralRange(const ArrayAd<double, 1>& Data, const Unit& U)
    : data_(Data), units_(U)
  {
  }
  SpectralRange(const blitz::Array<double, 1>& Data, const Unit& U)
    : data_(Data), units_(U)
  {
  }
  SpectralRange(const blitz::Array<double, 1>& Data, const Unit& U,
                const blitz::Array<double, 1>& Uncertainty)
    : data_(Data), units_(U), uncertainty_(Uncertainty)
  {
    check_uncertainty_size(data_.rows());
  }
  SpectralRange(const ArrayAd<double, 1>& Data, const Unit& U,
                const blitz::Array<double, 1>& Uncertainty)
    : data_(Data), units_(U), uncertainty_(Uncertainty)
  {
    check_uncertainty_size(data_.rows());
  }

  /// A copy has its own data, so changing one of the two leaves the other
  /// as it is. (Copying an ArrayAd or a blitz::Array shares the data.)
  SpectralRange(const SpectralRange& V)
    : data_(V.data_.copy()), units_(V.units_),
      uncertainty_(V.uncertainty_.copy())
  {
  }
  SpectralRange(SpectralRange&& V) noexcept { take(V); }
  ~SpectralRange() override = default;

  //-----------------------------------------------------------------------
  /// Assignment operator so internals are correctly set
  //-----------------------------------------------------------------------

  SpectralRange& operator=(const SpectralRange& V)
  {
    if(this != &V) {
      data_.reference(V.data_.copy());
      units_ = V.units_;
      uncertainty_.reference(V.uncertainty_.copy());
    }
    return *this;
  }
  SpectralRange& operator=(SpectralRange&& V) noexcept
  {
    if(this != &V)
      take(V);
    return *this;
  }

  //-----------------------------------------------------------------------
  /// Underlying data.
  //-----------------------------------------------------------------------

  const blitz::Array<double, 1>& data() const { return data_.value(); }

  //-----------------------------------------------------------------------
  /// Underlying data.
  //-----------------------------------------------------------------------

  blitz::Array<double, 1>& data() { return data_.value(); }

  //-----------------------------------------------------------------------
  /// Underlying data, possibly with a Jacobian. The jacobian may have
  /// size 0.
  //-----------------------------------------------------------------------

  const ArrayAd<double, 1>& data_ad() const { return data_; }

  //-----------------------------------------------------------------------
  /// Underlying data, possibly with a Jacobian. The jacobian may have
  /// size 0.
  //-----------------------------------------------------------------------

  ArrayAd<double, 1>& data_ad() { return data_; }

  //-----------------------------------------------------------------------
  /// Set underlying data with Jacobian (overloaded setter for Python)
  //-----------------------------------------------------------------------

  void data_ad(const ArrayAd<double, 1>& V)
  {
    check_uncertainty_size(V.rows());
    data_.reference(V.copy());
  }

  //-----------------------------------------------------------------------
  /// Uncertainty. May be size 0 if we don't have an associated
  /// uncertainty.
  //-----------------------------------------------------------------------

  const blitz::Array<double, 1>& uncertainty() const { return uncertainty_; }

  //-----------------------------------------------------------------------
  /// Clones object into a new copy
  //-----------------------------------------------------------------------

  SpectralRange clone() const { return *this; }

  //-----------------------------------------------------------------------
  /// Units of data.
  //-----------------------------------------------------------------------
  const Unit& units() const { return units_; }
  SpectralRange convert(const Unit& R) const;
  void print(std::ostream& Os) const { Os << "SpectralRange"; }

  /// Default constructor needed for SWIG
  SpectralRange() = default;

private:
  // The uncertainty is empty or has a value for each point of the data
  void check_uncertainty_size(int Data_size) const
  {
    if(uncertainty_.rows() != 0 && uncertainty_.rows() != Data_size) {
      Exception e;
      e << "SpectralRange: the uncertainty has " << uncertainty_.rows()
        << " values, the data " << Data_size;
      throw e;
    }
  }
  ArrayAd<double, 1> data_;
  Unit units_;
  blitz::Array<double, 1> uncertainty_;

  // Take the data of V without copying it, and leave V empty, so that the
  // two don't share it
  void take(SpectralRange& V)
  {
    data_.reference(V.data_);
    units_ = V.units_;
    uncertainty_.reference(V.uncertainty_);
    V.data_.reference(ArrayAd<double, 1>());
    V.uncertainty_.reference(blitz::Array<double, 1>());
  }
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(SpectralRange);
