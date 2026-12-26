#ifndef STACKED_RADIANCE_MIXIN_H
#define STACKED_RADIANCE_MIXIN_H

#include "spectral_domain.h"
#include "spectrum.h"
#include <blitz/array.h>
#include <boost/optional.hpp>

namespace FullPhysics {

class StackedRadianceMixin : public Printable<StackedRadianceMixin> {
public:
  ~StackedRadianceMixin() override = default;

  //-----------------------------------------------------------------------
  /// Number of spectral channels
  //-----------------------------------------------------------------------

  virtual int num_channels() const = 0;

  //-----------------------------------------------------------------------
  /// The spectral grid of the radiance values, implemented by
  /// inheriting class
  //-----------------------------------------------------------------------

  virtual SpectralDomain spectral_domain(int sensor_index) const = 0;

  //-----------------------------------------------------------------------
  /// The range of indicies that corresponds to a particular
  /// band in the stacked radiances.
  ///
  /// The range may well be empty if a band is not used at all.
  /// This is a useful edge case, but unfortunately blitz::Range does not
  /// support empty ranges. As a simple work around, we use the
  /// boost::optional class to return a value only if the range is not
  /// empty.
  //-----------------------------------------------------------------------

  virtual boost::optional<blitz::Range>
  stacked_pixel_range(int sensor_index) const;

  //-----------------------------------------------------------------------
  /// Per channel radiance data, implemented by inheriting class
  //-----------------------------------------------------------------------

  virtual Spectrum radiance(int sensor_index,
                            bool skip_jacobian = false) const = 0;

  //-----------------------------------------------------------------------
  /// The spectral domain as one long SpectrumDomain. This is the same
  /// as the SpectrumDomain in radiance_all, but without needing to
  /// do the actual radiance calculation.
  //-----------------------------------------------------------------------

  virtual SpectralDomain spectral_domain_all() const;

  //-----------------------------------------------------------------------
  /// Radiance data all stacked together as one long
  /// spectrum (so band 0, followed by band 1, etc.).
  //-----------------------------------------------------------------------

  virtual Spectrum radiance_all(bool skip_jacobian = false) const;

  //-----------------------------------------------------------------------
  /// Print description of object.
  //-----------------------------------------------------------------------

  virtual void print(std::ostream& Os) const { Os << "StackedRadianceMixin"; }
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(StackedRadianceMixin);
#endif
