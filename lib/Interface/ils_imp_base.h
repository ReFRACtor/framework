#pragma once

#include "double_with_unit.h"
#include "sample_grid.h"
#include "ils.h"

namespace FullPhysics {

/****************************************************************/ /**
 Base class to inherit from to simplify the task of implementing 
 most of the necessary Ils behavior. Inheriting classes need to 
 define the apply_ils methods.
*******************************************************************/

class IlsImpBase : public Ils, public Observer<SampleGrid> {
public:
  //-----------------------------------------------------------------------
  /// Constructor.
  //-----------------------------------------------------------------------
  IlsImpBase(const boost::shared_ptr<SampleGrid>& Sample_grid,
             const DoubleWithUnit& High_res_extension)
    : sample_grid_(Sample_grid), high_res_extension_(High_res_extension)
  {
    sample_grid_->add_observer(*this);
  }

  void notify_update([[maybe_unused]] const SampleGrid& D) override
  {
    notify_update_do(*this);
  }

  blitz::Array<double, 1>
  apply_ils(const blitz::Array<double, 1>& High_resolution_wave_number,
            const blitz::Array<double, 1>& High_resolution_radiance,
            const std::vector<int>& Pixel_list) const override = 0;

  ArrayAd<double, 1>
  apply_ils(const blitz::Array<double, 1>& High_resolution_wave_number,
            const ArrayAd<double, 1>& High_resolution_radiance,
            const std::vector<int>& Pixel_list) const override = 0;

  void print(std::ostream& Os) const override { Os << "IlsImpBase"; }

  SpectralDomain pixel_grid() const override
  {
    return sample_grid_->pixel_grid();
  }
  DoubleWithUnit high_res_extension() const override
  {
    return high_res_extension_;
  }

  //-----------------------------------------------------------------------
  /// Underlying SampleGrid object
  //-----------------------------------------------------------------------
  boost::shared_ptr<SampleGrid> sample_grid() const { return sample_grid_; }

protected:
  IlsImpBase() = default;
private:
  boost::shared_ptr<SampleGrid> sample_grid_;
  DoubleWithUnit high_res_extension_;
  FP_SERIALIZABLE();
};

/****************************************************************/ /**
  Handle the degenerate case when we don't want to apply a ILS, this
  just returns the high resolution spectrum. The spectrum has to be at
  the pixels of the pixel list already (see NonuniformSpectrumSampling or
  UniformSpectrumSampling); the result is in the order of the pixels.
*******************************************************************/

class IdentityIls : public IlsImpBase {
public:
  //-----------------------------------------------------------------------
  /// Constructor. The high resolution extension is 0, in the given unit.
  //-----------------------------------------------------------------------
  explicit IdentityIls(const boost::shared_ptr<SampleGrid>& Sample_grid,
                       const Unit& Extension_unit = units::nm)
    : IlsImpBase(Sample_grid, DoubleWithUnit(0, Extension_unit))
  {
  }
  blitz::Array<double, 1>
  apply_ils(const blitz::Array<double, 1>& High_resolution_wave_number,
            const blitz::Array<double, 1>& High_resolution_radiance,
            const std::vector<int>& Pixel_list) const override;
  ArrayAd<double, 1>
  apply_ils(const blitz::Array<double, 1>& High_resolution_wave_number,
            const ArrayAd<double, 1>& High_resolution_radiance,
            const std::vector<int>& Pixel_list) const override;
private:
  bool is_reversed(const blitz::Array<double, 1>& High_resolution_wave_number,
                   const std::vector<int>& Pixel_list) const;
  IdentityIls() = default;
  FP_SERIALIZABLE();
};
}
FP_EXPORT_KEY(IdentityIls);
FP_EXPORT_KEY(IlsImpBase);
FP_CLASS_VERSION(IlsImpBase, 1);
