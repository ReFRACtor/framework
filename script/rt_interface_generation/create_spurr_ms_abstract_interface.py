#!/usr/bin/env python

import os
import sys
from collections import OrderedDict

from spurr_ms_config import INTERFACE_ABSTRACT_BASE_NAME, TYPES_BASE_CLASS_NAME, MASTERS_ABSTRACT_BASE_NAME
from spurr_ms_parse import define_abstract_pars, define_abstract_types, define_abstract_masters
from spurr_ms_output import create_common_interface

from lidort_parse import parse_lidort_source
from vlidort_parse import parse_vlidort_source

import argparse

parser = argparse.ArgumentParser(description='Create LIDORT/VLIDORT C++ interfaces')
parser.add_argument('lidort_path', help='Path to LIDORT source code')
parser.add_argument('vlidort_path', help='Path to VLIDORT source code')
parser.add_argument('output_path', help='Path where output files will be written')
args = parser.parse_args()

# Parse wrappers
lidort_pars_wrapper, lidort_type_wrappers, lidort_master_modules = parse_lidort_source(args.lidort_path)
vlidort_pars_wrapper, vlidort_type_wrappers, vlidort_master_modules = parse_vlidort_source(args.vlidort_path)

# Derive common functionality
abstract_pars_def = define_abstract_pars([lidort_pars_wrapper, vlidort_pars_wrapper])

abstract_type_defs = define_abstract_types(lidort_type_wrappers + vlidort_type_wrappers)

abstract_master_modules = define_abstract_masters(lidort_master_modules + vlidort_master_modules)

# Create output file
create_common_interface(args.output_path, abstract_pars_def, abstract_type_defs, abstract_master_modules, INTERFACE_ABSTRACT_BASE_NAME,
       TYPES_BASE_CLASS_NAME, MASTERS_ABSTRACT_BASE_NAME)
