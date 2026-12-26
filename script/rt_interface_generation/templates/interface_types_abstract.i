{% from "constructor_def.macro" import constructor -%}
/* Written by {{ generated_by }}: do not edit */

%include "fp_common.i"

%{
#include "{{ file_name }}.h"
%}

%fp_shared_ptr(FullPhysics::{{ type_base_class_name }});
{%if pars_wrapper %}%fp_shared_ptr(FullPhysics::{{ pars_wrapper.abstract_name }});{% endif %}

{% for type in type_classes %}%fp_shared_ptr(FullPhysics::{{ type.abstract_name }});
{% endfor %} 

namespace FullPhysics {

%nodefaultctor {{ type_base_class_name }};

class {{ type_base_class_name }} {
public:
    std::string print_to_string() const;
};

{% if pars_wrapper -%}
%nodefaultctor {{ pars_wrapper.abstract_name }};

class {{ pars_wrapper.abstract_name }} {
public:
  {% for var in pars_wrapper.variables -%}
  virtual {{ var.c_get_accessor_sig()|indent(2) }} = 0;
  {% endfor %}
  {{ pars_wrapper.output_operator.signature }} = 0;

};
{% endif %}

{% for type in type_classes -%}
%nodefaultctor {{ type.abstract_name }};

class {{ type.abstract_name }} : public {{ type_base_class_name }} {
public:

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
