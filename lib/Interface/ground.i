%include "fp_common.i"

%{
#include "ground.h"
#include "pressure.h"
%}

%base_import(observer)
%base_import(state_vector)
%import "array_ad.i"

%fp_shared_ptr(FullPhysics::Ground)
namespace FullPhysics {
  class Ground;
}
%fp_shared_ptr(FullPhysics::Observable<FullPhysics::Ground>)
%fp_shared_ptr(FullPhysics::Observer<FullPhysics::Ground>)

namespace FullPhysics {
%template(ObservableGround) FullPhysics::Observable<FullPhysics::Ground>;
%template(ObserverGround) FullPhysics::Observer<FullPhysics::Ground>;

// SpurrBrdfType is a scoped enum in C++. Python has its values as integer
// constants of the module, and its functions take and return plain integers.
// (NOT_SET is left out: only a C++ driver without a surface type returns it.)
enum class SpurrBrdfType : int;
%constant int LAMBERTIAN = static_cast<int>(FullPhysics::SpurrBrdfType::LAMBERTIAN);
%constant int ROSSTHIN = static_cast<int>(FullPhysics::SpurrBrdfType::ROSSTHIN);
%constant int ROSSTHICK = static_cast<int>(FullPhysics::SpurrBrdfType::ROSSTHICK);
%constant int LISPARSE = static_cast<int>(FullPhysics::SpurrBrdfType::LISPARSE);
%constant int LIDENSE = static_cast<int>(FullPhysics::SpurrBrdfType::LIDENSE);
%constant int HAPKE = static_cast<int>(FullPhysics::SpurrBrdfType::HAPKE);
%constant int ROUJEAN = static_cast<int>(FullPhysics::SpurrBrdfType::ROUJEAN);
%constant int RAHMAN = static_cast<int>(FullPhysics::SpurrBrdfType::RAHMAN);
%constant int COXMUNK = static_cast<int>(FullPhysics::SpurrBrdfType::COXMUNK);
%constant int BREONSOIL = static_cast<int>(FullPhysics::SpurrBrdfType::BREONSOIL);
%constant int BREONVEG = static_cast<int>(FullPhysics::SpurrBrdfType::BREONVEG);
%constant int BPDFNDVI = static_cast<int>(FullPhysics::SpurrBrdfType::BPDFNDVI);
%constant int NEWCMGLINT = static_cast<int>(FullPhysics::SpurrBrdfType::NEWCMGLINT);
%constant int RTKHOTSPOT = static_cast<int>(FullPhysics::SpurrBrdfType::RTKHOTSPOT);
%constant int MODFRESNEL = static_cast<int>(FullPhysics::SpurrBrdfType::MODFRESNEL);
%constant int SNOWBRDF = static_cast<int>(FullPhysics::SpurrBrdfType::SNOWBRDF);
%constant int EMISSIVITY = static_cast<int>(FullPhysics::SpurrBrdfType::EMISSIVITY);
%constant int ROSSLI = static_cast<int>(FullPhysics::SpurrBrdfType::ROSSLI);
%constant int ROSSLI_SCALED = static_cast<int>(FullPhysics::SpurrBrdfType::ROSSLI_SCALED);
%constant int ROSSTHICK_SCALED = static_cast<int>(FullPhysics::SpurrBrdfType::ROSSTHICK_SCALED);
%constant int LISPARSE_SCALED = static_cast<int>(FullPhysics::SpurrBrdfType::LISPARSE_SCALED);
%constant int UNKNOWN = static_cast<int>(FullPhysics::SpurrBrdfType::UNKNOWN);
  
class Ground : public Observable<Ground> {
public:
  virtual ~Ground();
  virtual void add_observer(Observer<Ground>& Obs); 
  virtual void remove_observer(Observer<Ground>& Obs);
  std::string print_to_string() const;
  std::string print_parent() const;
  %python_attribute_abstract(spurr_brdf_type, SpurrBrdfType);
  virtual ArrayAd<double, 1> surface_parameter
    (const double wn, const int sensor_index) const = 0;
  virtual void print(std::ostream& Os) const;
  %pickle_serialization();
};
}

