import os

from fp_interface_tools import *

# Names of templates filenames from templates/ directory
H_INTERFACE_ABSTRACT_TMPL = "interface_types_abstract.h"
TST_INTERFACE_ABSTRACT_TMPL = "interface_abstract_test.cc"
H_INTERFACE_CONCRETE_TMPL = "interface_types_concrete.h"

I_INTERFACE_ABSTRACT_TMPL = "interface_types_abstract.i"
I_INTERFACE_CONCRETE_TMPL = "interface_types_concrete.i"

F_INTERFACE_TYPES_TMPL = "interface_types.f90"

F_INTERFACE_TYPES_IO_TMPL = "interface_types_io.f90"
F_INTERFACE_MASTERS_IO_TMPL = "interface_masters_io.f90"

H_INTERFACE_MASTERS_CONCRETE_TMPL = {
    "lidort": "lidort_masters.h",
    "vlidort": "vlidort_masters.h",
}
I_INTERFACE_MASTERS_CONCRETE_TMPL = "interface_masters_concrete.i"


H_INTERFACE_MASTERS_ABSTRACT_TMPL = "interface_masters_abstract.h"
I_INTERFACE_MASTERS_ABSTRACT_TMPL = "interface_masters_abstract.i"

# How to name output files
# They share a common basename that is substituted upon output
H_INTERFACE_ABSTRACT_FILENAME = "{interface_abstract_base_name}.h"
I_INTERFACE_ABSTRACT_FILENAME = "{interface_abstract_base_name}.i"

F_INTERFACE_TYPES_FILENAME = "{interface_types_base_name}.F90"
F_INTERFACE_TYPES_IO_FILENAME = "{interface_types_base_name}_io.F90"
H_INTERFACE_TYPES_FILENAME = "{interface_types_base_name}.h"
I_INTERFACE_TYPES_FILENAME = "{interface_types_base_name}.i"
TST_INTERFACE_TYPES_FILENAME = "{interface_types_base_name}_test.cc"

F_INTERFACE_MASTERS_FILENAME = "{interface_masters_base_name}.F90"
F_INTERFACE_MASTERS_IO_FILENAME = "{interface_masters_base_name}_io.F90"
H_INTERFACE_MASTERS_FILENAME = "{interface_masters_base_name}.h"
I_INTERFACE_MASTERS_FILENAME = "{interface_masters_base_name}.i"
SERIALIZATION_MASTERS_FILENAME = "{interface_masters_base_name}_serialization.cc"

def create_common_interface(output_path, pars_def, type_def, master_modules, interface_base_name, type_base_class_name, master_interface_base_name):

    # Create C common include files, common between VLIDORT and scalar LIDORT
    h_interface_types_filename = H_INTERFACE_ABSTRACT_FILENAME.format(interface_abstract_base_name=interface_base_name)
    i_interface_types_filename = I_INTERFACE_ABSTRACT_FILENAME.format(interface_abstract_base_name=interface_base_name)

    h_output_filename = os.path.join(output_path, h_interface_types_filename)
    i_output_filename = os.path.join(output_path, i_interface_types_filename)

    write_cpp_interface_abstract(h_output_filename, i_output_filename,
                                 type_def, pars_def, 
                                 base_class_name=type_base_class_name, 
                                 addl_includes=["<vector>"],
                                 h_template_fn=H_INTERFACE_ABSTRACT_TMPL,
                                 i_template_fn=I_INTERFACE_ABSTRACT_TMPL)

    # Create C abstract masters classes
    h_output_filename = os.path.join(output_path, H_INTERFACE_MASTERS_FILENAME.format(interface_masters_base_name=master_interface_base_name))
    i_output_filename = os.path.join(output_path, I_INTERFACE_MASTERS_FILENAME.format(interface_masters_base_name=master_interface_base_name))

    write_cpp_master_classes(h_output_filename, i_output_filename, 
                             master_modules, 
                             h_interface_types_filename,
                             h_template_fn=H_INTERFACE_MASTERS_ABSTRACT_TMPL,
                             i_template_fn=I_INTERFACE_MASTERS_ABSTRACT_TMPL,
                             addl_includes=[h_interface_types_filename])

    # Create tests of the abstract classes
    render(os.path.join(output_path, f"{interface_base_name}_test.cc"),
           TMPL_ENV.get_template(TST_INTERFACE_ABSTRACT_TMPL),
           suite_name=interface_base_name,
           types_h=h_interface_types_filename,
           masters_h=os.path.basename(h_output_filename),
           class_names=[type_base_class_name, pars_def["abstract_name"]] +
           [t["abstract_name"] for t in type_def] + [m["abstract_name"] for m in master_modules])

def create_type_interfaces(output_path, pars_wrapper, def_type_wrappers, rt_func_name,
        type_interface_base_name, abstract_interface_base_name, type_base_class_name, no_abstract_base, pars_module_name):

   ###
    # Create C types interface 
    h_output_filename = os.path.join(output_path, H_INTERFACE_TYPES_FILENAME.format(interface_types_base_name=type_interface_base_name))
    i_output_filename = os.path.join(output_path, I_INTERFACE_TYPES_FILENAME.format(interface_types_base_name=type_interface_base_name))
    write_cpp_type_classes(h_output_filename, i_output_filename,
                           def_type_wrappers, pars_wrapper, 
                           base_class_name=type_base_class_name,
                           addl_includes=[H_INTERFACE_ABSTRACT_FILENAME.format(interface_abstract_base_name=abstract_interface_base_name)], 
                           addl_swig=[I_INTERFACE_ABSTRACT_FILENAME.format(interface_abstract_base_name=abstract_interface_base_name)],
                           rt_func_name=rt_func_name,
                           no_abstract_base=no_abstract_base,
                           h_template_fn=H_INTERFACE_CONCRETE_TMPL,
                           i_template_fn=I_INTERFACE_CONCRETE_TMPL)

    ###
    # Create C type tests
    tst_output_filename = os.path.join(output_path, TST_INTERFACE_TYPES_FILENAME.format(interface_types_base_name=type_interface_base_name))
    write_cpp_type_tests(tst_output_filename, def_type_wrappers, pars_wrapper, 
        suite_name=type_interface_base_name, 
        addl_includes=[os.path.basename(h_output_filename)])

    ###
    # Create F type interface
    f_output_filename = os.path.join(output_path, F_INTERFACE_TYPES_FILENAME.format(interface_types_base_name=type_interface_base_name))
    write_fortran_type_module(f_output_filename, 
                              def_type_wrappers, pars_wrapper, 
                              module_name=type_interface_base_name, 
                              addl_modules=[pars_module_name], 
                              rt_func_name=rt_func_name,
                              template_fn=F_INTERFACE_TYPES_TMPL)

    f_io_output_filename = os.path.join(output_path, F_INTERFACE_TYPES_IO_FILENAME.format(interface_types_base_name=type_interface_base_name))
    write_fortran_type_module(f_io_output_filename, 
                              def_type_wrappers, pars_wrapper, 
                              module_name=type_interface_base_name, 
                              addl_modules=[pars_module_name], 
                              template_fn=F_INTERFACE_TYPES_IO_TMPL)

def create_master_interfaces(output_path, masters_list, rt_func_name, master_interface_base_name, type_interface_base_name, pars_module_name, master_abstract_name):

    ###
    # Create C masters classes
    h_output_filname = os.path.join(output_path, H_INTERFACE_MASTERS_FILENAME).format(interface_masters_base_name=master_interface_base_name)
    i_output_filname = os.path.join(output_path, I_INTERFACE_MASTERS_FILENAME).format(interface_masters_base_name=master_interface_base_name)

    h_interface_types_filename = H_INTERFACE_TYPES_FILENAME.format(interface_types_base_name=type_interface_base_name)
    h_interface_abstract_filename = H_INTERFACE_MASTERS_FILENAME.format(interface_masters_base_name=master_abstract_name)
    i_interface_abstract_filename = I_INTERFACE_MASTERS_FILENAME.format(interface_masters_base_name=master_abstract_name)

    write_cpp_master_classes(h_output_filname, i_output_filname, 
                             masters_list, h_interface_types_filename,
                             h_template_fn=H_INTERFACE_MASTERS_CONCRETE_TMPL[rt_func_name],
                             i_template_fn=I_INTERFACE_MASTERS_CONCRETE_TMPL,
                             addl_includes=[h_interface_types_filename, h_interface_abstract_filename, "spurr_failure_message.h"],
                             addl_swig=[i_interface_abstract_filename])
    ###
    # Create serialization functions
    ser_output_filename = os.path.join(output_path, SERIALIZATION_MASTERS_FILENAME).format(interface_masters_base_name=master_interface_base_name)
    write_serialization_master_functions(ser_output_filename, h_output_filname, masters_list, rt_func_name.upper())

    ###
    # Create F masters wrapper
    f_output_filename = os.path.join(output_path, F_INTERFACE_MASTERS_FILENAME).format(interface_masters_base_name=master_interface_base_name) 
    write_fortran_master_modules(f_output_filename, 
                                 masters_list, 
                                 addl_modules=[pars_module_name])

    f_io_output_filename = os.path.join(output_path, F_INTERFACE_MASTERS_IO_FILENAME.format(interface_masters_base_name=master_interface_base_name))

    interface_types_io_mod_name = os.path.splitext(F_INTERFACE_TYPES_IO_FILENAME.format(interface_types_base_name=type_interface_base_name))[0]
    write_fortran_master_modules(f_io_output_filename, 
                                 masters_list, 
                                 addl_modules=[interface_types_io_mod_name],
                                 template_fn=F_INTERFACE_MASTERS_IO_TMPL)
