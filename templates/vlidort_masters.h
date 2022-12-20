{% extends "interface_masters_concrete.h" %}
{%- block post_wrap %}
{{- super() }}
{%- if wrap.c_routine_name == "run" and master.name.find("brdf") < 0  %}
    VLidort_Pars vlid_pars = VLidort_Pars::instance();
    if( vlidort_out().status().ts_status_inputcheck() != vlid_pars.vlidort_success() ||
        vlidort_out().status().ts_status_calculation() != vlid_pars.vlidort_success() ) {
       std::stringstream err_msg;
       err_msg << "VLIDORT Error at " << __FILE__ << ":" << __LINE__ << std::endl;
       // Output the full details of the error message to stderr since the exception
       // class may truncate the message
       std::cerr << err_msg.str();
       std::cerr << vlidort_out().status();
       throw Exception(err_msg.str());
    }
{%- endif %}
{% endblock %}
