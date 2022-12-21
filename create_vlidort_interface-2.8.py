#!/usr/bin/env python

import os
import sys

from spurr_ms_config import *
from vlidort_config import *
from spurr_ms_output import *
from vlidort_parse import parse_vlidort_source

import argparse

parser = argparse.ArgumentParser(description='Create VLIDORT C++ interfaces')
parser.add_argument('vlidort_path', help='Path to VLIDORT source code')
parser.add_argument('output_path', help='Path where output files will be written')
args = parser.parse_args()

# Parse source

pars_wrapper, type_wrappers, master_modules = parse_vlidort_source(args.vlidort_path)

# Create interfaces

create_type_interfaces(args.output_path, pars_wrapper, type_wrappers, RT_FUNC_NAME,
        INTERFACE_TYPES_BASE_NAME, INTERFACE_ABSTRACT_BASE_NAME, 
        TYPES_BASE_CLASS_NAME, TYPE_NO_ABSTRACT_BASE,
        PARS_MODULE_NAME)

create_master_interfaces(args.output_path, master_modules, RT_FUNC_NAME,
        INTERFACE_MASTERS_BASE_NAME, INTERFACE_TYPES_BASE_NAME, PARS_MODULE_NAME, MASTERS_ABSTRACT_BASE_NAME)
