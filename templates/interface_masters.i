// This file was auto-generated

%include "common.i"

{% from "constructor_def.macro" import constructor -%}

%{
#include "{{ file_name }}.h"
%}

{% if types_filename %} %import "{{ types_filename }}.i"{% endif %}

namespace FullPhysics {

{% for master in master_classes %}
{% set def = master.c_class_def() %}
class {{ master.class_name }} {

public:
  {{ constructor(master.class_name, def.constructor_args) }};
  
  {% for attr in master.attributes -%}
  {{ attr.i_get_accessor_sig()|indent(2) }};
  {% endfor -%}
  {% for routine in master.routines %}{%- set wrap = routine.c_wrapper() %}
  {{ wrap.signature }};{% endfor %}
};
{% endfor %}
}
