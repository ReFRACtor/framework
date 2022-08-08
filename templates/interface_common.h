{% from "constructor_def.macro" import constructor -%}
{% from "include_array.macro" import includes -%}
#ifndef {{ file_name|upper }}_H
#define {{ file_name|upper }}_H

#include <iostream>
#include <blitz/array.h>
#include <boost/shared_ptr.hpp>

#include "fp_exception.h"
{{ includes(addl_includes) }}

/* This file was auto-generated */

#define FORTRAN_TRUE_INT 1

#define BYTE_SIZE_ERROR_CHECK(var_name, c_size, f_size) \
  if(c_size != f_size) { \
    std::stringstream err_msg; \
    err_msg << "Size of C variable: " << c_size \
            << " for " << var_name \
            << " does not match size of Fortran variable: " << f_size; \
    throw Exception(err_msg.str()); \
  }

namespace FullPhysics {

class {{ type_base_class_name }} : public Printable<{{ type_base_class_name }}> {
public:
  {{ type_base_class_name }}() : fortran_type_c(0), owns_pointer(true) {}
  {{ type_base_class_name }}(void* allocated_f_type_c) : fortran_type_c(allocated_f_type_c), owns_pointer(false) {}
  void* fortran_type_ptr() { return fortran_type_c; }

  virtual void print(std::ostream &output_stream) const = 0;

protected:
  void *fortran_type_c;
  bool owns_pointer;
};

}
#endif
