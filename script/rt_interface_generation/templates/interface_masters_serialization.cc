#include "{{ interface_h_filename }}"
#include "fp_serialize_support.h"
#include "fortran_record_image.h"
#include "temporary_file.h"
#include <fstream>

using namespace FullPhysics;

{% for master in master_classes %}
////////
// Serialization functions of {{ master.class_name }}
template<class Archive>
void {{ master.class_name }}::serialize(Archive& ar, const unsigned int version)
{
  FP_GENERIC_BASE({{ master.class_name }});

  FP_SPLIT_SAVE_LOAD(ar, version);
}

template<class Archive>
void {{ master.class_name }}::save(Archive & ar, [[maybe_unused]] const unsigned int version) const
{
  TemporaryFile tf;
  write_fortran_file(tf.file_name());
  std::string data = tf.content();
  ar & FP_NVP(data);
}

template<class Archive>
void {{ master.class_name }}::load(Archive & ar, [[maybe_unused]] const unsigned int version)
{
  TemporaryFile tf;
  std::string data;
  ar & FP_NVP(data);
  check_fortran_record_image(*this, data, "{{ master.class_name }}", "{{ rt_name }}");
  std::ofstream of(tf.file_name(), std::ios::binary);
  of.write(data.c_str(), static_cast<std::streamsize>(data.size()));
  of.close();
  read_fortran_file(tf.file_name());
}
{% endfor %}

{%- for master in master_classes %}
FP_IMPLEMENT({{ master.class_name }});
{%- endfor %}
