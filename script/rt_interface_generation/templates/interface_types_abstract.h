{% from "constructor_def.macro" import constructor -%}
{% from "include_array.macro" import includes -%}
#pragma once

#include <iostream>
#include <blitz/array.h>
#include <boost/shared_ptr.hpp>

#include "fp_exception.h"
{{ includes(addl_includes) }}

/* Written by {{ generated_by }}: do not edit */

#define FORTRAN_TRUE_INT 1

#define BYTE_SIZE_ERROR_CHECK(var_name, c_size, f_size) \
  if((c_size) != (f_size)) { \
    std::stringstream err_msg; \
    err_msg << "Size of C variable: " << (c_size) \
            << " for " << (var_name) \
            << " does not match size of Fortran variable: " << (f_size); \
    throw Exception(err_msg.str()); \
  }

namespace FullPhysics {

class {{ type_base_class_name }} : public Printable<{{ type_base_class_name }}> {
public:
  {{ type_base_class_name }}() : fortran_type_c(nullptr), owns_pointer(true) {}
  explicit {{ type_base_class_name }}(void* allocated_f_type_c) : fortran_type_c(allocated_f_type_c), owns_pointer(false) {}
  ~{{ type_base_class_name }}() override = default;
  // A copy would free the Fortran type a second time
  {{ type_base_class_name }}(const {{ type_base_class_name }}&) = delete;
  {{ type_base_class_name }}& operator=(const {{ type_base_class_name }}&) = delete;
  void* fortran_type_ptr() { return fortran_type_c; }

  virtual void print(std::ostream &output_stream) const = 0;

protected:
  void *fortran_type_c;
  bool owns_pointer;
};

{% if pars_wrapper -%}
class {{ pars_wrapper.abstract_name }} {
public:
  {{ pars_wrapper.abstract_name }}() = default;
  virtual ~{{ pars_wrapper.abstract_name }}() = default;
  {{ pars_wrapper.abstract_name }}(const {{ pars_wrapper.abstract_name }}&) = default;
  {{ pars_wrapper.abstract_name }}& operator=(const {{ pars_wrapper.abstract_name }}&) = default;

  {% for var in pars_wrapper.variables -%}
  virtual {{ var.c_get_accessor_sig()|indent(2) }} = 0;
  {% endfor %}
  {{ pars_wrapper.output_operator.signature }} = 0;

};
{% endif %}

{% for type in type_classes -%}

class {{ type.abstract_name }} : public {{ type_base_class_name }} {
public:

  {{ type.abstract_name }}() = default;

  explicit {{ type.abstract_name }}(void* allocated_f_type_c) : {{ type_base_class_name }}(allocated_f_type_c) { ; }

  {% for var in type.abstract_variables -%}
  {% if var.is_f_type("Type") -%}
  virtual {{ var.c_get_accessor_sig(return_const=False, method_const=False, abstract=True)|indent(2) }} = 0;
  virtual {{ var.c_get_accessor_sig(abstract=True)|indent(2) }} = 0;
  {% else -%}
  virtual {{ var.c_get_accessor_sig()|indent(2) }} = 0;
  {% endif -%}
  {% if not var.is_f_type("Character") and not var.is_f_type("Type") -%}
  virtual {{ var.c_set_accessor_sig()|indent(2) }} = 0;
  {% endif %}
  {% endfor -%}

  {{ type.output_operator.signature }} = 0;

  virtual void check_byte_sizes() = 0;
  {% if (type.concrete_variables | length) > 0 %}
  /* 

   Common methods in derived classes with mismatching signatures: 
   {% for var_name in type.concrete_variables -%}
   * {{ var_name }}
   {% endfor %}
  */
  {%- endif %}
};

{% endfor %}

}
