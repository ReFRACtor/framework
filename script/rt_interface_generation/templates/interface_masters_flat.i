// Written by {{ generated_by }}: do not edit

%include "fp_common.i"

{% from "constructor_def.macro" import constructor -%}

%{
#include "{{ file_name }}.h"
%}

{% if types_filename %}%import "{{ types_filename }}.i"{% endif %}

{% if generic_object -%}
%base_import(generic_object)

{% else -%}
// Not fp_shared_ptr: the classes are declared here without their GenericObject base
{% endif -%}
{% for master in master_classes -%}
%{{ "fp_" if generic_object }}shared_ptr(FullPhysics::{{master.class_name}});
{% endfor %}
namespace FullPhysics {

{% for master in master_classes %}
{% set def = master.c_class_def() %}
class {{ master.class_name }}{{ " : public GenericObject" if generic_object }} {

public:
  {{ constructor(master.class_name, def.constructor_args) }};
  virtual ~{{ master.class_name }}();
  std::string print_to_string() const;
  std::string print_parent() const;

  {% for attr in master.attributes if not attr.name in swig_ignore -%}
  {{ attr.i_get_accessor_sig()|indent(2) }}{% if "python_attribute" not in attr.i_get_accessor_sig() %};{% endif %}
  {% endfor -%}
  {% for routine in master.routines %}{%- set wrap = routine.c_wrapper() %}
  {{ wrap.signature }};{% endfor %}
{%- if generic_object %}

  %pickle_serialization();{% endif %}
};
{% endfor %}
}
