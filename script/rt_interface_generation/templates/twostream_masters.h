{% extends "interface_masters_flat.h" %}
{%- block post_wrap %}
{{- super() }}
{%- if master.name.find("brdf") >= 0 %}
    if( status_brdfsup() != 0 ) {
      std::stringstream err_msg;
      err_msg << "2stream BRDF supplement Error at " << __FILE__ << ":" << __LINE__ << std::endl
              << message() << std::endl
              << "  " << action() << std::endl;
      throw Exception(err_msg.str());
    }
{%- endif %}
{%- endblock %}
