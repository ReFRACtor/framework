{% from "constructor_def.macro" import constructor -%}
// Written by {{ generated_by }}: do not edit

%include "fp_common.i"

{% for incl in addl_swig -%}
%include "{{ incl }}"
{% endfor %}
%{
#include "{{ file_name }}.h"
%}

{%if pars_wrapper %}// Not fp_shared_ptr: the classes are declared here without their GenericObject base
%shared_ptr(FullPhysics::{{ pars_wrapper.class_name }});{% endif %}

{% for type in type_classes %}%fp_shared_ptr(FullPhysics::{{ type.class_name }});
{% endfor %} 

namespace FullPhysics {
{% if pars_wrapper %}
%nodefaultctor {{ pars_wrapper.class_name }};

class {{ pars_wrapper.class_name }} : public {{ pars_wrapper.abstract_name }} {
public:

  {% for var in pars_wrapper.variables -%}
  {{ var.c_get_accessor_sig()|indent(2) }};
  {% endfor -%}
  static {{ pars_wrapper.class_name }}& instance();

  {{ pars_wrapper.c_output_operator(use_accessor=True, as_printable=True).signature }};

  {{ constructor(pars_wrapper.class_name) }};

};
{% endif %}

{% for type in type_classes -%}
{% set base_class_name = type_base_class_name if type.class_name in no_abstract_base else type.abstract_name -%}
class {{ type.class_name }} : public {{ base_class_name }} {
public:
  {{ type.class_name }}();
  {{ type.class_name }}(const {{ type.class_name }}& src);
  ~{{ type.class_name }}();

  {% for var in type.variables -%}
  {% if var.is_f_type("Type") -%}
  {{ var.c_get_accessor_sig() }};
  {% if var.class_name() not in no_abstract_base -%}
  {{ var.c_get_accessor_sig(abstract=True) }};
  {%- endif %}
  {% else -%}
  {{ var.c_get_accessor_sig() }};
  {% endif -%}
  {% if not var.is_f_type("Character") and not var.is_f_type("Type") -%}
  {{ var.c_set_accessor_sig() }};
  {% endif %}
  {% endfor -%}

  {{ type.c_output_operator(use_accessor=True, as_printable=True).signature }};
};

{% endfor %}

}
