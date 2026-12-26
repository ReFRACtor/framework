import os
import re
import string
import sys
from string import Formatter

from collections.abc import Iterable

import fortran_model
import fortran_model as ftypes

from jinja2 import Environment, FileSystemLoader

from variable_wrappers import *
from class_wrappers import *

################################################################################

def parse_master_files(filename_modules, **kwargs):
    master_objs = []
    for master_fn, mod_name in filename_modules.items():
        mod_obj = fortran_model.parse_file(master_fn)[mod_name]
        master_class_obj = MasterClass(mod_obj, **kwargs)
        master_objs.append(master_class_obj)
    return master_objs

################################################################################

def c_arg_decl_list(arg_dict):
    arg_list = []
    for name, decl in arg_dict.items():
        if isinstance(decl, Iterable) and not isinstance(decl, str):
            var_str = "%s %s" % (decl[0], name)
        else:
            var_str = "%s %s" % (decl, name)
        arg_list.append(var_str)
    return ", ".join(arg_list)

def c_decl_lines(arg_dict):
    arg_lines = []
    for name, decl in arg_dict.items():
        if isinstance(decl, Iterable) and not isinstance(decl, str):
            var_str = "%s %s%s;" % (decl[0], name, decl[1])
        else:
            var_str = "%s %s;" % (decl, name)
        arg_lines.append(var_str)
    return "\n".join(arg_lines)

def c_member_lines(arg_dict):
    """c_decl_lines for the members of a class: the scalars start as 0."""
    lines = []
    for line in c_decl_lines(arg_dict).split("\n"):
        if re.match(r"(int|bool|double|float) \w+;$", line):
            value = {"bool": "false", "int": "0"}.get(line.split()[0], "0.0")
            line = f"{line[:-1]} = {value};"
        lines.append(line)
    return "\n".join(lines)

def f_arg_name_list(arg_dict):
    return ", &\n".join([ "%s" % n for n in arg_dict.keys() ])

def f_decl_lines(arg_dict):
    arg_lines = []
    for name, decl in arg_dict.items():
        if isinstance(decl, Iterable) and not isinstance(decl, str):
            var_str = "%s :: %s%s" % (decl[0], name, decl[1])
        else:
            var_str = "%s :: %s" % (decl, name)
        arg_lines.append(var_str)
    return "\n".join(arg_lines)

def one_or_more_lines(lines, postfix=""):
    if not isinstance(lines, Iterable) or isinstance(lines, str):
        lines = [ lines ]
    return (postfix+"\n").join(lines)

def render(filename, template, **kwargs):
    """Write a file from a template. The file says which script and template it comes from."""
    generated_by = "script/rt_interface_generation/%s from templates/%s" % (os.path.basename(sys.argv[0]), template.name)
    text = template.render(generated_by=generated_by, **kwargs)
    print("Writing to file: %s" % filename)
    with open(filename, 'w') as o_stream:
        o_stream.write(text.rstrip() + "\n")

TMPL_ENV = Environment(loader=FileSystemLoader(os.path.join(os.path.dirname(__file__), 'templates')))
TMPL_ENV.filters['c_arg_decl_list'] = c_arg_decl_list
TMPL_ENV.filters['c_decl_lines'] = c_decl_lines
TMPL_ENV.filters['c_member_lines'] = c_member_lines
TMPL_ENV.filters['f_arg_name_list'] = f_arg_name_list
TMPL_ENV.filters['f_decl_lines'] = f_decl_lines
TMPL_ENV.filters['one_or_more_lines'] = one_or_more_lines

def write_fortran_master_modules(filename, master_classes, template_fn="interface_masters.f90", addl_modules=[]):
    template = TMPL_ENV.get_template(template_fn)

    render(filename, template, master_classes=master_classes,
                                       addl_used_modules=addl_modules)


def write_cpp_master_classes(h_filename, i_filename, master_classes, 
                             types_filename=None, has_read_write=True,
                             h_template_fn="interface_masters_flat.h", 
                             i_template_fn="interface_masters_flat.i",
                             no_abstract_base=[],
                             addl_includes=[], addl_swig=[],
                             generic_object=False, swig_ignore=()):

    h_template = TMPL_ENV.get_template(h_template_fn)
    i_template = TMPL_ENV.get_template(i_template_fn)

    if types_filename is not None:
        full_types_filename = os.path.splitext(os.path.basename(types_filename))[0]
    else:
        full_types_filename = None

    for fn, tmpl in zip((h_filename, i_filename), (h_template, i_template)):
        render(fn, tmpl, master_classes=master_classes,
                                       addl_includes=addl_includes,
                                       addl_swig=addl_swig,
                                       no_abstract_base=no_abstract_base,
                                       file_name=os.path.splitext(os.path.basename(fn))[0],
                                       types_filename=full_types_filename,
                                       generic_object=generic_object,
                                       swig_ignore=swig_ignore,
                                       has_read_write=has_read_write)

def write_serialization_master_functions(ser_filename, h_filename, master_classes, rt_name, template_fn="interface_masters_serialization.cc"):
    template = TMPL_ENV.get_template(template_fn)

    render(ser_filename, template, master_classes=master_classes,
                                       interface_h_filename=os.path.basename(h_filename),
                                       rt_name=rt_name)  


def write_cpp_type_tests(filename, type_classes, pars_wrapper=None, suite_name="interface_types", template_fn="interface_types_test.cc", addl_includes=[]):
    template = TMPL_ENV.get_template(template_fn)

    render(filename, template, type_classes=type_classes,
                                       pars_wrapper=pars_wrapper,
                                       suite_name=suite_name,
                                       addl_includes=addl_includes)

def write_fortran_type_module(filename, type_classes,
                              pars_wrapper=None, module_name="interface_types", 
                              template_fn="interface_types.f90", 
                              rt_func_name="undefined_rt_name",
                              addl_modules=[]):
    template = TMPL_ENV.get_template(template_fn)

    render(filename, template, type_classes=type_classes,
                                       pars_wrapper=pars_wrapper,
                                       module_name=module_name,
                                       rt_func_name=rt_func_name,
                                       addl_used_modules=addl_modules)

def write_cpp_interface_abstract(h_filename, i_filename, 
                                 type_classes, pars_wrapper=None,
                                 h_template_fn="interface_types_abstract.h", 
                                 i_template_fn="interface_types_abstract.i", 
                                 base_class_name="InterfaceStructure",
                                 pars_var_names=[],
                                 addl_includes=[]):

    h_template = TMPL_ENV.get_template(h_template_fn)
    i_template = TMPL_ENV.get_template(i_template_fn)

    for fn, tmpl in zip((h_filename, i_filename), (h_template, i_template)):
        render(fn, tmpl, type_classes=type_classes,
                                       addl_includes=addl_includes,
                                       pars_wrapper=pars_wrapper,
                                       type_base_class_name=base_class_name,
                                       pars_var_names=pars_var_names,
                                       file_name=os.path.splitext(os.path.basename(fn))[0])

def write_cpp_type_classes(h_filename, i_filename,
                           type_classes, pars_wrapper=None,
                           h_template_fn="interface_types.h", 
                           i_template_fn="interface_types.i",
                           rt_func_name="undefined_rt_name",
                           base_class_name="InterfaceStructure",
                           no_abstract_base=[],
                           addl_includes=[], addl_swig=[]):

    h_template = TMPL_ENV.get_template(h_template_fn)
    i_template = TMPL_ENV.get_template(i_template_fn)

    for fn, tmpl in zip((h_filename, i_filename), (h_template, i_template)):
        render(fn, tmpl, type_classes=type_classes,
                                       addl_includes=addl_includes,
                                       addl_swig=addl_swig,
                                       pars_wrapper=pars_wrapper,
                                       rt_func_name=rt_func_name,
                                       type_base_class_name=base_class_name,
                                       no_abstract_base=no_abstract_base,
                                       file_name=os.path.splitext(os.path.basename(fn))[0])
