%include "fp_common.i"

%{
#include "generic_object_map.h"
%}

%base_import(generic_object)
%fp_shared_ptr(FullPhysics::GenericObjectMap);

namespace FullPhysics {
class GenericObjectMap : public GenericObject {
public:
  GenericObjectMap() {}
  std::vector<std::string> keys();
  void set_generic(const std::string& Key,
		   const boost::shared_ptr<GenericObject>& V);
  boost::shared_ptr<GenericObject> get_generic(const std::string& Key) const;
  std::string print_to_string() const;
  std::string print_parent() const;
  %pickle_serialization();
  %pythoncode {
def __contains__(self, key):
  return key in self.keys()
  
def __getitem__(self, key):
  if(key not in self):
    raise KeyError(key)
  return self.get_generic(key)
      
def __setitem__(self, key, v):
  return self.set_generic(key, v)
      
def __getattr__(self, key):
  if(key not in self):
    raise AttributeError(f"{type(self).__name__} has no object named {key!r}")
  return self.get_generic(key)
      }
};
}

// List of things "import *" will include
%python_export("GenericObjectMap")

