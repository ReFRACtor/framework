%include "fp_common.i"

%{
#include "ground_lambertian_piecewise.h"
%}

%base_import(ground_piecewise)

%fp_shared_ptr(FullPhysics::GroundLambertianPiecewise);

namespace FullPhysics {
class GroundLambertianPiecewise: public GroundPiecewise {
public:
  GroundLambertianPiecewise(const ArrayWithUnit<double, 1>& spectral_points,
                            const blitz::Array<double, 1>& point_values,
                            const boost::shared_ptr<StateMapping>& in_map = boost::make_shared<StateMappingLinear>());

  virtual ArrayAd<double, 1> surface_parameter(const double wn, const int sensor_index) const;

  virtual const AutoDerivative<double> value_at_point(const DoubleWithUnit wave_point) const;

  %python_attribute(sub_state_identifier, std::string);
  virtual std::string state_vector_name_i(int i) const;
  virtual void print(std::ostream& Os) const;
  virtual std::string desc() const;
  %python_attribute(spurr_brdf_type, SpurrBrdfType);
  %pickle_serialization();
};
}

