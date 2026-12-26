#!/usr/bin/env python

import os

import fparser.one.parsefortran

from fp_interface_tools import *

##

import argparse

parser = argparse.ArgumentParser(description='Create First Order C++ interfaces')
parser.add_argument('first_order_path', help='Path to 2steam source code')
parser.add_argument('output_path', help='Path where output files will be written')
args = parser.parse_args()

##

FIRST_ORDER_MAIN_DIR = args.first_order_path
MASTER_FILE_MODULES = {
    os.path.join(FIRST_ORDER_MAIN_DIR, 'FO_DTWPgeometry_master.f90'): 'fo_dtwpgeometry_master_m',
    os.path.join(FIRST_ORDER_MAIN_DIR, 'FO_SSWPgeometry_master.f90'): 'fo_sswpgeometry_master_m',
    os.path.join(FIRST_ORDER_MAIN_DIR, 'FO_ScalarSS_RTCalcs_I.f90'): 'fo_scalarss_rtcalcs_i_m',
    os.path.join(FIRST_ORDER_MAIN_DIR, 'FO_ScalarSS_RTCalcs_ILPS.f90'): 'fo_scalarss_rtcalcs_ilps_m',
    os.path.join(FIRST_ORDER_MAIN_DIR, 'FO_ScalarSS_Spherfuncs.f90'): 'fo_scalarss_spherfuncs_m',
    os.path.join(FIRST_ORDER_MAIN_DIR, 'FO_Thermal_RTCalcs_I.f90'): 'fo_thermal_rtcalcs_i_m',
    os.path.join(FIRST_ORDER_MAIN_DIR, 'FO_Thermal_RTCalcs_ILPS.f90'): 'fo_thermal_rtcalcs_ilps_m',
    }

MASTERS_IGNORE_ROUTINES = ()

SIZE_VARIABLE_NAMES = [ 
    "nlayers",
    "maxgeoms",
    "maxpartials",
    "maxszas",
    "maxvzas",
    "maxazms",
    "maxlayers",
    "maxfine",
    "max_surfacewfs",
    "max_atmoswfs",
    "maxfinelayers",
    "maxmoments",
    "maxmoments_input",
    "max_sleavewfs",
    "ngeoms",
    "npartials",
    "nszas",
    "nvzas",
    "nazms",
    "nfine",
    "n_surfacewfs",
    "nmoments",
    "nmoments_input",
    "n_sleavewfs",
    "max_user_levels",
    "n_user_levels",
]

MASTERS_CONSTRUCTOR_ARGUMENTS={}
MASTERS_CONSTRUCTOR_ARGUMENTS["fo_dtwpgeometry_master_m"] = SIZE_VARIABLE_NAMES
MASTERS_CONSTRUCTOR_ARGUMENTS["fo_sswpgeometry_master_m"] = SIZE_VARIABLE_NAMES
MASTERS_CONSTRUCTOR_ARGUMENTS["fo_scalarss_rtcalcs_i_m"] = SIZE_VARIABLE_NAMES
MASTERS_CONSTRUCTOR_ARGUMENTS["fo_scalarss_rtcalcs_ilps_m"] = SIZE_VARIABLE_NAMES
MASTERS_CONSTRUCTOR_ARGUMENTS["fo_scalarss_spherfuncs_m"] = SIZE_VARIABLE_NAMES
MASTERS_CONSTRUCTOR_ARGUMENTS["fo_thermal_rtcalcs_i_m"] = SIZE_VARIABLE_NAMES
MASTERS_CONSTRUCTOR_ARGUMENTS["fo_thermal_rtcalcs_ilps_m"] = SIZE_VARIABLE_NAMES

NON_ATTRIBUTE_TYPES={}

ACCESSOR_CONST = {}
#ACCESSOR_CONST["fo_dtgeometry_master_m"] = lambda x: x == "message" or x == "trace"
#ACCESSOR_CONST["fo_ssgeometry_master_m"] = lambda x: x == "message" or x == "trace"

##
# Output control

INTERFACE_MASTERS_NAME = "first_order_interface"
F_INTERFACE_MASTERS_FILENAME = os.path.join(args.output_path, "%s.F90" % INTERFACE_MASTERS_NAME)
H_INTERFACE_MASTERS_FILENAME = os.path.join(args.output_path, "%s.h" % INTERFACE_MASTERS_NAME)
I_INTERFACE_MASTERS_FILENAME = os.path.join(args.output_path, "%s.i" % INTERFACE_MASTERS_NAME)
TST_INTERFACE_MASTERS_FILENAME = os.path.join(args.output_path, "%s_test.cc" % INTERFACE_MASTERS_NAME)
SERIALIZATION_MASTERS_FILENAME = os.path.join(args.output_path, "%s_serialization.cc" % INTERFACE_MASTERS_NAME)

#### 

# Parse master files
def first_order_variable_configuration(routine_obj, var_obj):
    var_conf = { # Use name itself in fortran code since the 
        # size for arrays are passed along with the array
        "f_arg_var_name": "{name}",
        }

    if var_obj.name in SIZE_VARIABLE_NAMES:
        var_conf["size_variable"] = True
    else:
        var_conf["size_variable"] = False
    
    if var_obj.name in MASTERS_CONSTRUCTOR_ARGUMENTS.get(routine_obj.parent.name, []):
        var_conf["constructor_arg"] = True
        var_conf["class_attribute"] = True
    elif type(var_obj.typedecl) is ftypes.Type and not var_obj.name in NON_ATTRIBUTE_TYPES.get(routine_obj.parent.name, []):
        var_conf["class_attribute"] = True
    elif not var_obj.name in NON_ATTRIBUTE_TYPES.get(routine_obj.parent.name, []):
        var_conf["class_attribute"] = True

    # Base shape and len variables name itself instead of arg name
    if var_conf["class_attribute"]:
        var_conf["c_shape_var_name"] = "{name}_shape_{{0}}"
        var_conf["c_len_var_name"] = "{name}_len"

    # Make non-const accessors for certain variables
    is_accessor_const = ACCESSOR_CONST.get(routine_obj.parent.name, lambda x: True)
    var_conf["accessor_return_const"] = is_accessor_const(var_obj.name)
    var_conf["accessor_method_const"] = is_accessor_const(var_obj.name)

    # Use a different variable for the lower bound of these string arrays
    if var_obj.name.lower() == "c_messages" or var_obj.name.lower() == "c_actions":
        var_conf["f_shape_loop_var_name"] = "min(c_nmessages, {f_shape_var_name})"

    return var_conf

def c_routine_name(module_name, routine_name):
    # Rename fo_scalarss_spherfuncs call in class to something more generic
    routine_name = routine_name.replace("fo_dtwpgeometry_master", "run")
    routine_name = routine_name.replace("fo_sswpgeometry_master", "run")
    routine_name = routine_name.replace("fo_scalarss_spherfuncs", "run")
    routine_name = re.sub("_optimized", "", routine_name, flags=re.IGNORECASE)

    return routine_name


masters_list = parse_master_files(MASTER_FILE_MODULES,
                                  variable_configuration=first_order_variable_configuration,
                                  c_routine_name_func=c_routine_name,
                                  ignore_routines=MASTERS_IGNORE_ROUTINES)

###
# Create C masters classes
write_cpp_master_classes(H_INTERFACE_MASTERS_FILENAME, I_INTERFACE_MASTERS_FILENAME, masters_list, has_read_write=False)

###
# Create serialization functions
write_serialization_master_functions(SERIALIZATION_MASTERS_FILENAME, H_INTERFACE_MASTERS_FILENAME, masters_list)

###
# Create F masters wrapper
write_fortran_master_modules(F_INTERFACE_MASTERS_FILENAME, masters_list, addl_modules=[])
