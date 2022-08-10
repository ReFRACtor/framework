#!/usr/bin/env python

import os
import sys

from fparser import api as fapi, block_statements as block

from fp_interface_tools import *
from spurr_common import *
from lidort_config import *

import argparse

parser = argparse.ArgumentParser(description='Create LIDORT C++ interfaces')
parser.add_argument('lidort_path', help='Path to LIDORT source code')
parser.add_argument('output_path', help='Path where output files will be written')
args = parser.parse_args()

##
# Fortran input filenames

LIDORT_BASE_DIR = args.lidort_path

# Filenames with files containing type definitions 
DEF_FILENAMES = [ os.path.join(args.lidort_path, fn) for fn in DEF_FILENAMES ] # TEMP

# Ignore these when parsing each file, they are loaded by the use statements
# into each file we parse
DEF_IGNORE_MODULES = ('lidort_pars') 



# Not sure if it really matters to supply this to fparser or not
USE_SOURCES = (
    PARS_FILENAME,
    )
PARS_IGNORE_VARIABLES = ( # Ignore debug write formats
                          "^dw", 
                          # Ignore kind storage variables
                          "lidort_dpkind",
                          "lidort_spkind",
                          "fpk",
                          "sdu",
                          "ldu",
                        )

##
# Name of some templates used from the templates directory

F_INTERFACE_TYPES_IO_TMPL = "interface_types_io.f90"
F_INTERFACE_MASTERS_IO_TMPL = "interface_masters_io.f90"

##
# Output control

# Same name for VLIDORT and LIDORT
H_INTERFACE_ABSTRACT_FILENAME = os.path.join(args.output_path, H_INTERFACE_ABSTRACT_BASENAME)

INTERFACE_TYPES_MODULE_NAME = "lidort_interface_types"
F_INTERFACE_TYPES_FILENAME = os.path.join(args.output_path, "%s.F90" % INTERFACE_TYPES_MODULE_NAME)
F_INTERFACE_TYPES_IO_FILENAME = os.path.join(args.output_path, "%s_io.F90" % INTERFACE_TYPES_MODULE_NAME)
H_INTERFACE_TYPES_FILENAME = os.path.join(args.output_path, "%s.h" % INTERFACE_TYPES_MODULE_NAME)
I_INTERFACE_TYPES_FILENAME = os.path.join(args.output_path, "%s.i" % INTERFACE_TYPES_MODULE_NAME)
TST_INTERFACE_TYPES_FILENAME = os.path.join(args.output_path, "%s_test.cc" % INTERFACE_TYPES_MODULE_NAME)

INTERFACE_MASTERS_NAME = "lidort_interface_masters"
F_INTERFACE_MASTERS_FILENAME = os.path.join(args.output_path, "%s.F90" % INTERFACE_MASTERS_NAME)
F_INTERFACE_MASTERS_IO_FILENAME = os.path.join(args.output_path, "%s_io.F90" % INTERFACE_MASTERS_NAME)
H_INTERFACE_MASTERS_FILENAME = os.path.join(args.output_path, "%s.h" % INTERFACE_MASTERS_NAME)
I_INTERFACE_MASTERS_FILENAME = os.path.join(args.output_path, "%s.i" % INTERFACE_MASTERS_NAME)
TST_INTERFACE_MASTERS_FILENAME = os.path.join(args.output_path, "%s_test.cc" % INTERFACE_MASTERS_NAME)
SERIALIZATION_MASTERS_FILENAME = os.path.join(args.output_path, "%s_serialization.cc" % INTERFACE_MASTERS_NAME)

############################################################

def use_pars_var(var_name):
    # Do include certain pars variabls
    if not type(var_name) is str:
        return False
    elif re.match("fmt_", var_name):
        return False
    else:
        return True

# Use this for where else for fparse to search for information
source_only_list = [os.path.join(args.lidort_path, MAIN_DEF_DIR, fn) for fn in USE_SOURCES]

# Parse PARS file
pars_tree = fapi.parse(os.path.join(args.lidort_path, MAIN_DEF_DIR, PARS_FILENAME),
                       isfree=True, isstrict=False,
                       source_only=source_only_list)

pars_module = pars_tree.a.module[LIDORT_PARS_NAME]
pars_var_names = filter(use_pars_var, pars_module.a.variable_names)
pars_wrapper = TypeClass(pars_module, 
                         variable_names=pars_var_names, 
                         c_store_var_name="{name}",
                         ignore_variables=PARS_IGNORE_VARIABLES)

# Parse definition files
def_type_vars = []
for def_fn in DEF_FILENAMES:
    def_tree = fapi.parse(def_fn, isfree=True, isstrict=False,
                          source_only=source_only_list)
    for mod_name, mod_obj in def_tree.a.module.items():
        # Ignore some modules coming from use statements
        if mod_name not in DEF_IGNORE_MODULES:
            # Pull in the types from each module
            # Scan through content manually because .a.type_decls
            # does not preserve order and order is important 
            # when types are used within other types
            for content_obj in mod_obj.content:
                # Cannot link to private types
                if isinstance(content_obj, block.Type) and content_obj.is_public():
                    def_type_vars.append(content_obj)

# Specialized routines for copying supplement BRDF values into
# the Lidort BRDF types
def sup_brdf_copy_routines(type_obj):
    sup_config = {}
    if type_obj.name.find("linsup") >= 0:
        source_obj = "Brdf_Linsup_Outputs"
    else:
        source_obj = "Brdf_Sup_Outputs"

    copy_routine = """

void copy_from_sup({source_obj}& supp_obj) {{ 
  // This is only safe for LIDORT 3.6 because the BRDF and LIDORT
  // sup structures are the exact same structure, but with different
  // names. This MUST be reevaluated on future LIDORT versions
  void* sup_ptr = supp_obj.fortran_type_ptr();
  {name}_c_copy(&sup_ptr, &fortran_type_c);
}}
""".format(source_obj=source_obj, name=type_obj.name)

    sup_config['addl_c_public_methods'] = copy_routine

    return sup_config 

def_type_wrappers = []
for def_type_obj in def_type_vars:
    addl_config = {}
    if re.search('lidort_.*sup_brdf', def_type_obj.name):
        addl_config.update( sup_brdf_copy_routines(def_type_obj) )
    def_type_wrappers.append( TypeClass(def_type_obj, **addl_config) )

# Masters
masters_list = parse_spurr_master_modules(args.lidort_path, MASTER_FILE_MODULES,
        MASTERS_IGNORE_ROUTINES, MASTERS_CONSTRUCTOR_ARGUMENTS, MASTERS_NON_ATTRIBUTE_TYPES)

# ############################################################

###
# Create C common include files, common between VLIDORT and scalar LIDORT
write_cpp_interface_abstract(H_INTERFACE_ABSTRACT_FILENAME,
                             def_type_wrappers, pars_wrapper, 
                             base_class_name=DEF_BASE_CLASS_NAME, 
                             addl_includes=["<vector>"],
                             pars_var_names=PARS_BASE_CLASS_VARS,
                             h_template_fn="interface_types_abstract.h")

###
# Create C types interface 
write_cpp_type_classes(H_INTERFACE_TYPES_FILENAME, I_INTERFACE_TYPES_FILENAME, 
                       def_type_wrappers, pars_wrapper, 
                       base_class_name=DEF_BASE_CLASS_NAME, 
                       addl_includes=[os.path.basename(H_INTERFACE_ABSTRACT_FILENAME)], 
                       rt_func_name=RT_FUNC_NAME,
                       h_template_fn="interface_types_concrete.h")

###
# Create C type tests
write_cpp_type_tests(TST_INTERFACE_TYPES_FILENAME, def_type_wrappers, pars_wrapper, suite_name=INTERFACE_TYPES_MODULE_NAME, addl_includes=[os.path.basename(H_INTERFACE_TYPES_FILENAME)])

###
# Create F type interface
write_fortran_type_module(F_INTERFACE_TYPES_FILENAME, 
                          def_type_wrappers, pars_wrapper, 
                          module_name=INTERFACE_TYPES_MODULE_NAME, 
                          addl_modules=[LIDORT_PARS_NAME], 
                          rt_func_name=RT_FUNC_NAME,
                          template_fn="interface_types.f90")

write_fortran_type_module(F_INTERFACE_TYPES_IO_FILENAME, def_type_wrappers, pars_wrapper, module_name=INTERFACE_TYPES_MODULE_NAME, addl_modules=[LIDORT_PARS_NAME], template_fn=F_INTERFACE_TYPES_IO_TMPL)

###
# Create C masters classes
write_cpp_master_classes(H_INTERFACE_MASTERS_FILENAME, I_INTERFACE_MASTERS_FILENAME, 
                         masters_list, I_INTERFACE_TYPES_FILENAME,
                         h_template_fn="lidort_masters.h",
                         addl_includes=[os.path.basename(H_INTERFACE_TYPES_FILENAME)])
###
# Create serialization functions
write_serialization_master_functions(SERIALIZATION_MASTERS_FILENAME, H_INTERFACE_MASTERS_FILENAME, masters_list)

###
# Create F masters wrapper
write_fortran_master_modules(F_INTERFACE_MASTERS_FILENAME, 
                             masters_list, 
                             addl_modules=[LIDORT_PARS_NAME])

write_fortran_master_modules(F_INTERFACE_MASTERS_IO_FILENAME, 
                             masters_list, 
                             addl_modules=[LIDORT_INTERFACE_TYPES_IO_NAME],
                             template_fn=F_INTERFACE_MASTERS_IO_TMPL)
