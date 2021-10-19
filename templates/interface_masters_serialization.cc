#include "{{ interface_h_filename }}"
#include "fp_serialize_support.h"
#include "linear_algebra.h"

using namespace FullPhysics;

#ifdef FP_HAVE_BOOST_SERIALIZATION
{% for master in master_classes %}
////////
// Serialization functions of {{ master.class_name }}
template<class Archive>
void {{ master.class_name }}::serialize(Archive& ar, const unsigned int version)
{
  FP_GENERIC_BASE({{ master.class_name }});
    ar {% for attr in master.attributes %}
       & FP_NVP_({{ attr.accessor_name }})
  {%- endfor %};

  boost::serialization::split_member(ar, *this, version);
}

template<class Archive>
void {{ master.class_name }}::save(Archive & UNUSED(a), const unsigned int UNUSED(version)) const
{
  // Nothing more to do
}

template<class Archive>
void {{ master.class_name }}::load(Archive & UNUSED(ar), const unsigned int UNUSED(version))
{
  // The arrays come back from serialization in C order. We need them
  // in fortran order, so change them to that.
  {%- for attr in master.attributes %}{% if attr.num_dims >= 2 %}
  {{ attr.c_store_var_name }}.reference(to_fortran({{ attr.c_store_var_name }}));
  {%- endif %}{% endfor %}
}
{% endfor %}

{%- for master in master_classes %}
FP_IMPLEMENT({{ master.class_name }});
{%- endfor %}

#endif
