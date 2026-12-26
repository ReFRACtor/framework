{% from "constructor_def.macro" import constructor -%}
// Written by {{ generated_by }}: do not edit

%include "fp_common.i"

%{
#include "{{ file_name }}.h"
%}

{% if types_filename %}%import "{{ types_filename }}.i"{% endif %}

{% for master in master_classes -%}
%fp_shared_ptr(FullPhysics::{{master.abstract_name}});
{% endfor %}
namespace FullPhysics {

{% for master in master_classes %}
class {{ master.abstract_name }} {

public:
  std::string print_to_string() const;

  {% for attr in master.abstract_attributes -%}
  {{ attr.i_get_accessor_sig(abstract=True) }}{% if "python_attribute" not in attr.i_get_accessor_sig() %};{% endif %}
  {% endfor -%}
  {% for routine in master.abstract_routines %}{%- set wrap = routine.c_wrapper() %}
  {{ wrap.signature }} = 0;{% endfor %}
};
{% endfor %}
}
