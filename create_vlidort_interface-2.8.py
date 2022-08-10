#!/usr/bin/env python

import os
import sys

from spurr_ms_config import *
from vlidort_config import *
from spurr_ms_parse import *
from spurr_ms_output import *

import argparse

parser = argparse.ArgumentParser(description='Create VLIDORT C++ interfaces')
parser.add_argument('vlidort_path', help='Path to VLIDORT source code')
parser.add_argument('output_path', help='Path where output files will be written')
args = parser.parse_args()

# Parse wrapper
pars_wrapper = parse_pars_wrapper(args.vlidort_path, PARS_FILENAME, PARS_MODULE_NAME, PARS_IGNORE_VARIABLES, TYPE_USE_SOURCE_ONLY)

# Type wrappers
def_type_wrappers = parse_spurr_type_wrappers(args.vlidort_path, DEF_FILENAMES,
        TYPE_IGNORE_MODULES, TYPE_USE_SOURCE_ONLY)

# Masters
masters_list = parse_spurr_master_modules(args.vlidort_path, MASTER_FILE_MODULES,
        MASTERS_IGNORE_ROUTINES, MASTERS_CONSTRUCTOR_ARGUMENTS, MASTERS_NON_ATTRIBUTE_TYPES)

# Create interfaces

create_common_interface(args.output_path, pars_wrapper, def_type_wrappers, INTERFACE_ABSTRACT_BASE_NAME,
        TYPES_BASE_CLASS_NAME, PARS_BASE_CLASS_VARS)

create_type_interfaces(args.output_path, pars_wrapper, def_type_wrappers, RT_FUNC_NAME,
        INTERFACE_TYPES_BASE_NAME, INTERFACE_ABSTRACT_BASE_NAME, TYPES_BASE_CLASS_NAME, PARS_MODULE_NAME)

create_master_interfaces(args.output_path, masters_list, RT_FUNC_NAME,
        INTERFACE_MASTERS_BASE_NAME, INTERFACE_TYPES_BASE_NAME, PARS_MODULE_NAME)
