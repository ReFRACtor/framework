#!/usr/bin/env python

import os
import sys

from fparser import api as fapi, block_statements as block

from fp_interface_tools import *
from spurr_common import *

from collections import OrderedDict

##

import argparse

parser = argparse.ArgumentParser(description='Create VLIDORT C++ interfaces')
parser.add_argument('vlidort_path', help='Path to VLIDORT source code')
parser.add_argument('output_path', help='Path where output files will be written')
args = parser.parse_args()

##
# Fortran input filenames

VLIDORT_BASE_DIR = args.vlidort_path
VLIDORT_DEFS_DIR = os.path.join(VLIDORT_BASE_DIR, "vlidort_def")
VLIDORT_REG_MAIN_DIR = os.path.join(VLIDORT_BASE_DIR, "vlidort_main/regular")
VLIDORT_LIN_MAIN_DIR = os.path.join(VLIDORT_BASE_DIR, "vlidort_main/linearized")
BRDF_MAIN_DIR = os.path.join(VLIDORT_BASE_DIR, "vsup/vbrdf")
SLEAVE_MAIN_DIR = os.path.join(VLIDORT_BASE_DIR, "vsup/vsleave")

RT_FUNC_NAME = "vlidort"

PARS_FILENAME = "vlidort_pars.f90.in"
VLIDORT_PARS_NAME = "vlidort_pars_m"
VLIDORT_INTERFACE_TYPES_IO_NAME = "vlidort_interface_types_io"

# Filenames with files containing type definitions 
DEF_FILENAMES = []

# BRDF type definitions
BRDF_DEF_FILENAMES = (
    "vbrdf_lin_sup_inputs_def.f90",
    "vbrdf_lin_sup_outputs_def.f90",
    "vbrdf_sup_inputs_def.f90",
    "vbrdf_sup_outputs_def.f90",
        )

for brdf_def_fn in BRDF_DEF_FILENAMES:
    DEF_FILENAMES.append(os.path.join(BRDF_MAIN_DIR, brdf_def_fn))

SLEAVE_DEF_FILENAMES = (
    "vsleave_sup_inputs_def.f90",
    )

for sleave_def_fn in SLEAVE_DEF_FILENAMES:
    DEF_FILENAMES.append(os.path.join(SLEAVE_MAIN_DIR, sleave_def_fn))

# Derived type definitions
VLIDORT_DEF_FILENAMES = (
    "vlidort_io_defs.f90",
    "vlidort_lin_inputs_def.f90",
    "vlidort_lin_io_defs.f90",
    "vlidort_lin_outputs_def.f90",
    "vlidort_lin_sup_brdf_def.f90",
    "vlidort_lin_sup_sleave_def.f90",
    "vlidort_lin_sup_ss_def.f90",
    "vlidort_lin_sup_def.f90",
    "vlidort_outputs_def.f90",
    "vlidort_sup_brdf_def.f90",
    "vlidort_sup_sleave_def.f90",
    "vlidort_sup_ss_def.f90",
    "vlidort_sup_def.f90",
    "vlidort_inputs_def.f90",
        )

for vlidort_def_fn in VLIDORT_DEF_FILENAMES:
    DEF_FILENAMES.append(os.path.join(VLIDORT_DEFS_DIR, vlidort_def_fn))

# BRDF supplement drivers
BRDF_FILENAMES = (
    ("vbrdf_lin_sup_masters.f90", "vbrdf_linsup_masters_m"),
    ("vbrdf_sup_masters.f90", "vbrdf_sup_masters_m"),
    )

# Master routines
REG_MASTER_FILENAMES = (
    "vlidort_inputs.f90",
    "vlidort_masters.f90",
    )

LIN_MASTER_FILENAMES = (
    "vlidort_l_inputs.f90",
    "vlidort_lcs_masters.f90",
    "vlidort_lps_masters.f90",
    )

# Preserve order for easier diffing against earlier versions of generation
MASTER_FILE_MODULES = OrderedDict() 

# BRDF masters do not follow the pattern of filename being the same as module name
for fn, module_name in BRDF_FILENAMES:
    MASTER_FILE_MODULES[os.path.join(BRDF_MAIN_DIR, fn)] = module_name

# Master modules have same module name as base filename + '_m'
for fn in REG_MASTER_FILENAMES:
    MASTER_FILE_MODULES[os.path.join(VLIDORT_REG_MAIN_DIR, fn)] = os.path.splitext(fn)[0] + '_m'

for fn in LIN_MASTER_FILENAMES:
    MASTER_FILE_MODULES[os.path.join(VLIDORT_LIN_MAIN_DIR, fn)] = os.path.splitext(fn)[0] + '_m'

# Add testing routines
MASTER_FILE_MODULES[os.path.join(VLIDORT_BASE_DIR, 'vsup/vaccessories/vlidort_vbrdf_sup_accessories.f90')]   = "vlidort_vbrdf_sup_accessories_m"

# Ignore these when parsing each file, they are loaded by the use statements
# into each file we parse
DEF_IGNORE_MODULES = ('vlidort_pars') 

# Ignore these since they should be private inside VLIDORT
MASTERS_IGNORE_ROUTINES = ( 'vlidort_check_input_dims',
                            'vlidort_check_input',
                            'vlidort_check_input_optical',
                            'vlidort_derive_input',
                            'vlidort_l_check_input_dims',
                            'vlidort_lcs_fourier',
                            'vlidort_lps_fourier',
                            'vlidort_fourier',
                            'vlidort_init_inputs',
                            'vlidort_read_inputs',
                            'vlidort_l_init_inputs',
                            'vlidort_l_read_inputs',
                            'vlidort_l_check_input',
                            'vlidort_l_check_input_dims_hold',
                            'set_vlidort_brdf_inputs'
                            'vlidort_sleave_input_check',
                            'vlidort_sleave_input_check_error',
                            'set_vlidort_sleave_inputs'
                          )

MASTERS_CONSTRUCTOR_ARGUMENTS={}
MASTERS_CONSTRUCTOR_ARGUMENTS["brdf_linsup_masters_m"] = ( 'thread' )
MASTERS_CONSTRUCTOR_ARGUMENTS["brdf_sup_masters_m"] = ( 'thread' )
MASTERS_CONSTRUCTOR_ARGUMENTS["vlidort_lcs_masters_m"] = ( 'thread' )
MASTERS_CONSTRUCTOR_ARGUMENTS["vlidort_lps_masters_m"] = ( 'thread' )
MASTERS_CONSTRUCTOR_ARGUMENTS["vlidort_masters_m"] = ( 'thread' )
MASTERS_CONSTRUCTOR_ARGUMENTS["vlidort_brdf_sup_accessories_m"] = ( 'brdf_sup_in',
                                                                   'vlidort_fixin',
                                                                   'vlidort_modin', )

# These types will be passed instead of being
# made attributes
BRDF_TYPES = ( 'vlidort_sup_inputs', 'vlidort_linsup' )

NON_ATTRIBUTE_TYPES={}
NON_ATTRIBUTE_TYPES["vlidort_lcs_master_module"] = BRDF_TYPES
NON_ATTRIBUTE_TYPES["vlidort_lps_master_module"] = BRDF_TYPES
NON_ATTRIBUTE_TYPES["vlidort_master_module"] = BRDF_TYPES

# Not sure if it really matters to supply this to fparser or not
USE_SOURCES = (
    PARS_FILENAME,
    )
PARS_IGNORE_VARIABLES = ( # Ignore debug write formats
                          "^dw", 
                          # Ignore kind storage variables
                          "vlidort_dpkind",
                          "vlidort_spkind",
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

INTERFACE_TYPES_MODULE_NAME = "vlidort_interface_types"
F_INTERFACE_TYPES_FILENAME = os.path.join(args.output_path, "%s.F90" % INTERFACE_TYPES_MODULE_NAME)
F_INTERFACE_TYPES_IO_FILENAME = os.path.join(args.output_path, "%s_io.F90" % INTERFACE_TYPES_MODULE_NAME)
H_INTERFACE_TYPES_FILENAME = os.path.join(args.output_path, "%s.h" % INTERFACE_TYPES_MODULE_NAME)
I_INTERFACE_TYPES_FILENAME = os.path.join(args.output_path, "%s.i" % INTERFACE_TYPES_MODULE_NAME)
TST_INTERFACE_TYPES_FILENAME = os.path.join(args.output_path, "%s_test.cc" % INTERFACE_TYPES_MODULE_NAME)

INTERFACE_MASTERS_NAME = "vlidort_interface_masters"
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
source_only_list = [os.path.join(VLIDORT_DEFS_DIR, fn) for fn in USE_SOURCES]

# Parse PARS file
pars_tree = fapi.parse(os.path.join(VLIDORT_DEFS_DIR, PARS_FILENAME),
                       isfree=True, isstrict=False,
                       source_only=source_only_list)

pars_module = pars_tree.a.module[VLIDORT_PARS_NAME]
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
        source_obj = "VBrdf_Linsup_Outputs"
    else:
        source_obj = "VBrdf_Sup_Outputs"

    copy_routine = """

void copy_from_sup({source_obj}& supp_obj) {{ 
  // This is only safe for VLIDORT 3.6 because the BRDF and VLIDORT
  // sup structures are the exact same structure, but with different
  // names. This MUST be reevaluated on future VLIDORT versions
  void* sup_ptr = supp_obj.fortran_type_ptr();
  {name}_c_copy(&sup_ptr, &fortran_type_c);
}}
""".format(source_obj=source_obj, name=type_obj.name)

    sup_config['addl_c_public_methods'] = copy_routine

    return sup_config 

def_type_wrappers = []
for def_type_obj in def_type_vars:
    addl_config = {}
    if re.search('vlidort_.*sup_brdf', def_type_obj.name):
        addl_config.update( sup_brdf_copy_routines(def_type_obj) )
    def_type_wrappers.append( TypeClass(def_type_obj, **addl_config) )

# Parse master files
def vlidort_variable_configuration(routine_obj, var_obj):
    constructor_arg = False
    class_attribute = False

    if var_obj.name in MASTERS_CONSTRUCTOR_ARGUMENTS.get(routine_obj.parent.name, []):
        constructor_arg = True
        class_attribute = True
    elif type(var_obj.typedecl) is ftypes.Type and not var_obj.name in NON_ATTRIBUTE_TYPES.get(routine_obj.parent.name, []):
        class_attribute = True

    var_conf = { "constructor_arg": constructor_arg,
                 "class_attribute": class_attribute,
                 "store_bool_as_int": True,
               }

    if type(var_obj.typedecl) is ftypes.Type:
        var_conf["accessor_return_const"] = False
        var_conf["accessor_method_const"] = False 

    return var_conf

masters_list = parse_master_files(MASTER_FILE_MODULES,
                                  variable_configuration=vlidort_variable_configuration,
                                  ignore_routines=MASTERS_IGNORE_ROUTINES)

# ############################################################

###
# Create C common include file, common between VLIDORT and scalar LIDORT
write_cpp_interface_abstract(H_INTERFACE_ABSTRACT_FILENAME,
                             def_type_wrappers, pars_wrapper, 
                             base_class_name=DEF_BASE_CLASS_NAME, 
                             addl_includes=["<vector>"],
                             pars_var_names=PARS_BASE_CLASS_VARS,
                             h_template_fn="interface_types_abstract.h")
#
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
                          addl_modules=[VLIDORT_PARS_NAME], 
                          rt_func_name=RT_FUNC_NAME,
                          template_fn="interface_types.f90")

write_fortran_type_module(F_INTERFACE_TYPES_IO_FILENAME, def_type_wrappers, pars_wrapper, module_name=INTERFACE_TYPES_MODULE_NAME, addl_modules=[VLIDORT_PARS_NAME], template_fn=F_INTERFACE_TYPES_IO_TMPL)

###
# Create C masters classes
write_cpp_master_classes(H_INTERFACE_MASTERS_FILENAME, I_INTERFACE_MASTERS_FILENAME, 
                         masters_list, I_INTERFACE_TYPES_FILENAME,
                         h_template_fn="vlidort_masters.h",
                         addl_includes=[os.path.basename(H_INTERFACE_TYPES_FILENAME)])
###
# Create serialization functions
write_serialization_master_functions(SERIALIZATION_MASTERS_FILENAME, H_INTERFACE_MASTERS_FILENAME, masters_list)

###
# Create F masters wrapper
write_fortran_master_modules(F_INTERFACE_MASTERS_FILENAME, 
                             masters_list, 
                             addl_modules=[VLIDORT_PARS_NAME])

write_fortran_master_modules(F_INTERFACE_MASTERS_IO_FILENAME, 
                             masters_list, 
                             addl_modules=[VLIDORT_INTERFACE_TYPES_IO_NAME],
                             template_fn=F_INTERFACE_MASTERS_IO_TMPL)
