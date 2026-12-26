{% from "constructor_def.macro" import constructor -%}
{% from "include_array.macro" import includes -%}
#ifndef {{ file_name|upper }}_H
#define {{ file_name|upper }}_H

#include <iostream>
#include <blitz/array.h>

#include "fp_exception.h"
{{ includes(addl_includes) }}

/* This file was auto-generated */

namespace FullPhysics {

{% for master in master_classes -%}

class {{ master.abstract_name }} : public virtual Printable<{{ master.abstract_name }}> {

public:

  std::string print_to_string() const
  {
      std::ostringstream output;
      output << *this;
      return output.str();
  }

  {% for attr in master.abstract_attributes -%}
  {% if not attr.accessor_return_const and not attr.accessor_method_const -%}
  virtual {{ attr.c_get_accessor_sig(abstract=True) }} = 0;
  virtual {{ attr.c_get_accessor_sig(return_const=True, method_const=True, abstract=True) }} = 0;
  {% else -%}
  {{ attr.c_get_accessor_sig(abstract=True) }} = 0;
  {% endif %}
  {% endfor -%}
  {% if (master.concrete_attributes | length) > 0 %}
  /*

   Common attributes in derived classes with mismatching signatures:
   {% for attr_name in master.concrete_attributes -%}
   * {{ attr_name }}
   {% endfor %}
  */
  {%- endif %}
  {% for routine in master.abstract_routines -%}
  {%- set wrap = routine.c_wrapper() -%}
  virtual {{ wrap.signature }} = 0;
  {% endfor -%}
  {% if (master.concrete_routines | length) > 0 %}
  /*

   Common attributes in derived classes with mismatching signatures:
   {% for routine_name in master.concrete_routines -%}
   * {{ routine_name }}
   {% endfor %}
  */
  {%- endif %}
  {{ master.output_operator.signature }} = 0;

};

{% endfor -%}
}
#endif
