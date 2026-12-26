{% extends "interface_masters_concrete.h" %}
{%- block post_wrap %}
{{- super() }}
{%- if wrap.c_routine_name == "run" and master.name.find("brdf") < 0  %}
    Lidort_Pars& lid_pars = Lidort_Pars::instance();
    if( lidort_out().status().ts_status_inputcheck() != lid_pars.lidort_success() ||
        lidort_out().status().ts_status_calculation() != lid_pars.lidort_success() ) {
       std::stringstream err_msg;
       err_msg << "LIDORT Error at " << __FILE__ << ":" << __LINE__ << std::endl
               << spurr_failure_message(lidort_out().status(), lid_pars.lidort_success());
       throw Exception(err_msg.str());
    }
{%- elif wrap.c_routine_name == "run" %}
    if( brdf_sup_outputstatus().bs_status_output() != Lidort_Pars::instance().lidort_success() ) {
       std::stringstream err_msg;
       err_msg << "LIDORT BRDF supplement Error at " << __FILE__ << ":" << __LINE__ << std::endl
               << spurr_failure_message(brdf_sup_outputstatus());
       throw Exception(err_msg.str());
    }
{%- endif %}
{% endblock %}
