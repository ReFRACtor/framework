%include "fp_common.i"

%{
#include "ground_ross_li.h"
#include "sub_state_vector_array.h"
%}

%base_import(ground_imp_base)
%import "double_with_unit.i"
%import "array_with_unit.i"

%fp_shared_ptr(FullPhysics::GroundRossLi);
namespace FullPhysics {
// The MODIS-type BRDF: Kiso + Kvol * Ross-thick + Kgeo * Li-sparse.
// Coeffs is number of bands x 3, each row Kiso, Kvol, Kgeo. Scaled selects the
// scaled RTLS kernels (Lyapustin et al. 2025) in place of the standard RTLS.
class GroundRossLi: public GroundImpBase {
public:
  GroundRossLi(const blitz::Array<double, 2>& Coeffs,
               const ArrayWithUnit<double, 1>& Ref_points,
               const std::vector<std::string>& Desc_band_names,
               boost::shared_ptr<StateMapping> Mapping = boost::make_shared<StateMappingLinear>(),
               bool Scaled = false);
  %python_attribute(scaled, bool);
  virtual ArrayAd<double, 1> surface_parameter(const double wn, const int sensor_index) const;
  virtual int number_spectrometer() const;
  virtual const AutoDerivative<double> kiso(int sensor_index) const;
  virtual const AutoDerivative<double> kvol(int sensor_index) const;
  virtual const AutoDerivative<double> kgeo(int sensor_index) const;
  virtual const DoubleWithUnit reference_point(const int sensor_index) const;
  %python_attribute(sub_state_identifier, std::string);
  virtual std::string state_vector_name_i(int i) const;
  virtual void print(std::ostream& Os) const;
  %python_attribute(spurr_brdf_type, SpurrBrdfType);
  %pickle_serialization();
};
}
