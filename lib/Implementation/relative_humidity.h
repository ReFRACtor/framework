#ifndef RELATIVE_HUMIDITY_H
#define RELATIVE_HUMIDITY_H
#include "absorber.h"
#include "temperature.h"
#include "pressure.h"

namespace FullPhysics {
/****************************************************************/ /**
   This calculates the relative humidity. This is a straight forward
   calculation from the H2O AbsorberVmr, Temperature, and Pressure. 
   There is no existing class that this obviously goes to, so we 
   just pull this out into its own class.
*******************************************************************/
class RelativeHumidity : public Printable<RelativeHumidity> {
public:
  RelativeHumidity(const boost::shared_ptr<Absorber>& Abs,
                   const boost::shared_ptr<Temperature>& Temp,
                   const boost::shared_ptr<Pressure>& Press);
  ~RelativeHumidity() override = default;
  void print(std::ostream& Os) const;
  ArrayAd<double, 1> relative_humidity_grid() const;
  ArrayAd<double, 1> relative_humidity_layer() const;
  ArrayAd<double, 1> specific_humidity_grid() const;
private:
  boost::shared_ptr<Absorber> absorber;
  boost::shared_ptr<Temperature> temp;
  boost::shared_ptr<Pressure> press;
  double c = 0.0;
  RelativeHumidity() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}
FP_EXPORT_KEY(RelativeHumidity);
#endif
