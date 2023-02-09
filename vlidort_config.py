import os

RT_FUNC_NAME = "vlidort"

# --------------------------------
# Fortran input filenames to parse

####
# Directory structure under main path
MAIN_DEF_DIR = "vlidort_def"
REG_MAIN_DIR = "vlidort_main/regular"
LIN_MAIN_DIR = "vlidort_main/linearized"

BRDF_MAIN_DIR = "vsup/vbrdf"
SLEAVE_MAIN_DIR = "vsup/vsleave"
SUP_ACCESSORIES_DIR = "vsup/vaccessories"

####
# Parameter definition
PARS_FILENAME = os.path.join(MAIN_DEF_DIR, "vlidort_pars.f90.in")

####
# Type definition filenames
MAIN_DEF_FILENAMES = [
    os.path.join(MAIN_DEF_DIR, "vlidort_io_defs.f90"),
    os.path.join(MAIN_DEF_DIR, "vlidort_lin_inputs_def.f90"),
    os.path.join(MAIN_DEF_DIR, "vlidort_lin_io_defs.f90"),
    os.path.join(MAIN_DEF_DIR, "vlidort_lin_outputs_def.f90"),
    os.path.join(MAIN_DEF_DIR, "vlidort_lin_sup_brdf_def.f90"),
    os.path.join(MAIN_DEF_DIR, "vlidort_lin_sup_sleave_def.f90"),
    os.path.join(MAIN_DEF_DIR, "vlidort_lin_sup_ss_def.f90"),
    os.path.join(MAIN_DEF_DIR, "vlidort_lin_sup_def.f90"),
    os.path.join(MAIN_DEF_DIR, "vlidort_outputs_def.f90"),
    os.path.join(MAIN_DEF_DIR, "vlidort_sup_brdf_def.f90"),
    os.path.join(MAIN_DEF_DIR, "vlidort_sup_sleave_def.f90"),
    os.path.join(MAIN_DEF_DIR, "vlidort_sup_ss_def.f90"),
    os.path.join(MAIN_DEF_DIR, "vlidort_sup_def.f90"),
    os.path.join(MAIN_DEF_DIR, "vlidort_inputs_def.f90"),
]

# BRDF type definitions
BRDF_DEF_FILENAMES = [
    os.path.join(BRDF_MAIN_DIR, "vbrdf_lin_sup_inputs_def.f90"),
    os.path.join(BRDF_MAIN_DIR, "vbrdf_lin_sup_outputs_def.f90"),
    os.path.join(BRDF_MAIN_DIR, "vbrdf_sup_inputs_def.f90"),
    os.path.join(BRDF_MAIN_DIR, "vbrdf_sup_outputs_def.f90"),
]

SLEAVE_DEF_FILENAMES = [
    os.path.join(SLEAVE_MAIN_DIR, "vsleave_sup_inputs_def.f90"),
]

# Order is important due to dependencies
DEF_FILENAMES = BRDF_DEF_FILENAMES + SLEAVE_DEF_FILENAMES + MAIN_DEF_FILENAMES

#### 
# Master routine filenames
# Specify a tuple to supply filename and module name otherwise the module name is expected to be the filename followed by _m

BRDF_MASTER_FILENAMES = [
    (os.path.join(BRDF_MAIN_DIR, "vbrdf_lin_sup_masters.f90"), "vbrdf_linsup_masters_m"),
    (os.path.join(BRDF_MAIN_DIR, "vbrdf_sup_masters.f90"), "vbrdf_sup_masters_m"),
]

REG_MASTER_FILENAMES = [
    os.path.join(REG_MAIN_DIR, "vlidort_inputs.f90"),
    os.path.join(REG_MAIN_DIR, "vlidort_masters.f90"),
]

LIN_MASTER_FILENAMES = [
    os.path.join(LIN_MAIN_DIR, "vlidort_l_inputs.f90"),
    os.path.join(LIN_MAIN_DIR, "vlidort_lcs_masters.f90"),
    os.path.join(LIN_MAIN_DIR, "vlidort_lps_masters.f90"),
]

SUP_MASTER_FILENAMES = [
    (os.path.join(SUP_ACCESSORIES_DIR, "vlidort_vbrdf_sup_accessories.f90"), "vlidort_vbrdf_sup_accessories_m")
]

# Order is important due to dependencies
MASTER_FILE_MODULES = BRDF_MASTER_FILENAMES + REG_MASTER_FILENAMES + LIN_MASTER_FILENAMES + SUP_MASTER_FILENAMES

# -------------
# Configuration

####
# Parameters configuration

PARS_MODULE_NAME = "vlidort_pars_m"

PARS_IGNORE_VARIABLES = [
    # Ignore debug write formats
    "^dw", 
    # Ignore kind storage variables
    "vlidort_dpkind",
    "vlidort_spkind",
    "fpk",
    "sdu",
    "ldu",
] 

####
# Type wrapper configuration

# Ignore these when parsing each file, they are loaded by the use statements into each file we parse
TYPE_IGNORE_MODULES = [
    'vlidort_pars' ## Use PARS_MODULE_NAME ?
]

# Use this to indicate other source files for fparse to search for information when parsing types
TYPE_USE_SOURCE_ONLY = [
    PARS_FILENAME,
]

# Classes without an abstract base class
TYPE_NO_ABSTRACT_BASE = [
    'VLidort_Lincol',
    'VLidort_Linprof',
    'VLidort_Linsup_Ss_Col',
    'VLidort_Linsup_Ss_Prof',
]

####
# Masters configuration

# Ignore these since they should be private inside LIDORT
MASTERS_IGNORE_ROUTINES = [
    'vlidort_check_input_dims',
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
]

MASTERS_CONSTRUCTOR_ARGUMENTS = {}
MASTERS_CONSTRUCTOR_ARGUMENTS["vbrdf_lin_sup_masters_m"] = ( 'thread' )
MASTERS_CONSTRUCTOR_ARGUMENTS["vbrdf_sup_masters_m"] = ( 'thread' )
MASTERS_CONSTRUCTOR_ARGUMENTS["vlidort_lcs_masters_m"] = ( 'thread' )
MASTERS_CONSTRUCTOR_ARGUMENTS["vlidort_lps_masters_m"] = ( 'thread' )
MASTERS_CONSTRUCTOR_ARGUMENTS["vlidort_masters_m"] = ( 'thread' )
MASTERS_CONSTRUCTOR_ARGUMENTS["vlidort_vbrdf_sup_accessories_m"] = ( 'vbrdf_sup_in',
                                                                     'vlidort_fixin',
                                                                     'vlidort_modin', )

# These types will be passed instead of being made attributes
MASTERS_COMMON_NON_ATTRS = ( 'vlidort_sup_inputs', 'vlidort_linsup' )

MASTERS_NON_ATTRIBUTE_TYPES = {}
MASTERS_NON_ATTRIBUTE_TYPES["vlidort_lcs_master_module"] = MASTERS_COMMON_NON_ATTRS
MASTERS_NON_ATTRIBUTE_TYPES["vlidort_lps_master_module"] = MASTERS_COMMON_NON_ATTRS
MASTERS_NON_ATTRIBUTE_TYPES["vlidort_master_module"] = MASTERS_COMMON_NON_ATTRS

####
# Output configuration

INTERFACE_TYPES_BASE_NAME = "vlidort_interface_types"

INTERFACE_MASTERS_BASE_NAME = "vlidort_interface_masters"
