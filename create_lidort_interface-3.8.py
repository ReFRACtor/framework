#!/usr/bin/env python

import os
import sys

from fp_interface_tools import *

from spurr_ms_config import *
from lidort_config import *
from spurr_ms_parse import *

import argparse

parser = argparse.ArgumentParser(description='Create LIDORT C++ interfaces')
parser.add_argument('lidort_path', help='Path to LIDORT source code')
parser.add_argument('output_path', help='Path where output files will be written')
args = parser.parse_args()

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

# Parse wrapper
pars_wrapper = parse_pars_wrapper(args.lidort_path, PARS_FILENAME, PARS_MODULE_NAME, PARS_IGNORE_VARIABLES, TYPE_USE_SOURCE_ONLY)

# Type wrappers
def_type_wrappers = parse_spurr_type_wrappers(args.lidort_path, DEF_FILENAMES,
        TYPE_IGNORE_MODULES, TYPE_USE_SOURCE_ONLY)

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
                          addl_modules=[PARS_MODULE_NAME], 
                          rt_func_name=RT_FUNC_NAME,
                          template_fn="interface_types.f90")

write_fortran_type_module(F_INTERFACE_TYPES_IO_FILENAME, def_type_wrappers, pars_wrapper, module_name=INTERFACE_TYPES_MODULE_NAME, addl_modules=[PARS_MODULE_NAME], template_fn=F_INTERFACE_TYPES_IO_TMPL)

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
                             addl_modules=[PARS_MODULE_NAME])

write_fortran_master_modules(F_INTERFACE_MASTERS_IO_FILENAME, 
                             masters_list, 
                             addl_modules=[LIDORT_INTERFACE_TYPES_IO_NAME],
                             template_fn=F_INTERFACE_MASTERS_IO_TMPL)
