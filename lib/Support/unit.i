%include "fp_common.i"

%{
#include <sstream>
#include "unit.h"
%}

%base_import(generic_object)
%fp_shared_ptr(FullPhysics::Unit)
namespace FullPhysics {
// Python gets a tuple of fractions.Fraction. The size is Unit::number_base_unit,
// written out because SWIG only matches the number.
%typemap(out) const std::array<boost::rational<int>, 11>&
{
  PythonObject mod(PyImport_ImportModule("fractions"));
  if(!mod.obj)
    SWIG_fail;
  PythonObject res(PyTuple_New(static_cast<Py_ssize_t>($1->size())));
  if(!res.obj)
    SWIG_fail;
  Py_ssize_t i = 0;
  for(const auto& p : *$1) {
    PyObject* f = PyObject_CallMethod(mod.obj, "Fraction", "ii", p.numerator(),
                                      p.denominator());
    if(!f)
      SWIG_fail;
    PyTuple_SET_ITEM(res.obj, i++, f);
  }
  $result = res.obj;
  res.obj = nullptr;
}

class Unit : public GenericObject {
public:
  std::string print_to_string() const;
  std::string print_parent() const;
  const int number_base_unit = 11;
  Unit(const std::string& Name, double Conversion_to_si, 
	      const boost::rational<int>& Length_power,
	      const boost::rational<int>& Mass_power,
	      const boost::rational<int>& Time_power,
	      const boost::rational<int>& Temperature_power,
	      const boost::rational<int>& Current_power,
	      const boost::rational<int>& Amount_power,
	      const boost::rational<int>& Luminous_intensity_power,
	      const boost::rational<int>& Solid_angle_power,
	      const boost::rational<int>& Angle_power,
              const boost::rational<int>& Photon_count_power,
              const boost::rational<int>& Sample_index);
  Unit(const std::string& Name, const Unit& Dunit);
  Unit(const std::string& Name_to_parse);
  %python_attribute(base_unit_powers, const std::array<boost::rational<int>, number_base_unit>&);
  %python_attribute(conversion_to_si, double)
  %python_attribute(name, std::string)
  bool is_commensurate(const Unit& Units) const;
  Unit operator*=(const Unit& Dunit);
  Unit operator*=(double Scale_factor);
  Unit operator/=(const Unit& Dunit);
  %rename(_eq) operator==;
  bool operator==(const Unit& U) const;
  %extend {
    Unit __mul__(const Unit& Y) 
    { return *$self * Y; }
    Unit __mul__(double Y) 
    { return *$self * Y; }
    Unit __rmul__(double X) 
    { return X * *$self;}
    Unit __truediv__(const Unit& Y) 
    { return *$self / Y; }
    Unit __rtruediv__(double X) 
    { return X / *$self;}
    Unit __pow__(int X) 
    { return FullPhysics::pow(*$self,  X);}
    std::string _hash_key() const
    {
      std::ostringstream os;
      for(const auto& p : $self->base_unit_powers())
        os << p.numerator() << "/" << p.denominator() << " ";
      return os.str();
    }
  }
  %pickle_serialization();
  %pythoncode {
def __eq__(self, other):
    """Comparing with None, or anything else that is not a Unit, gives NotImplemented."""
    if not isinstance(other, Unit):
        return NotImplemented
    return self._eq(other)

def __hash__(self):
    """Only the powers of the base units: units are equal within a tolerance on the
    conversion factor, so it can't be a part of the hash."""
    return hash(self._hash_key())
  }
};

double conversion(const Unit& Dunit_from, const Unit& Dunit_to);
}

