import os

RT_FUNC_NAME = "lidort"

# --------------------------------
# Fortran input filenames to parse

####
# Directory structure under main path
MAIN_DEF_DIR = "lidort_def"
REG_MAIN_DIR = "lidort_main/regular"
LIN_MAIN_DIR = "lidort_main/linearized"

BRDF_MAIN_DIR = "sup/brdf"
SLEAVE_MAIN_DIR = "sup/sleave"
SUP_ACCESSORIES_DIR = "sup/accessories"

####
# Parameter definition
PARS_FILENAME = os.path.join(MAIN_DEF_DIR, "lidort_pars.f90.in")

####
# Type definition filenames
MAIN_DEF_FILENAMES = [
    os.path.join(MAIN_DEF_DIR, "lidort_io_defs.f90"),
    os.path.join(MAIN_DEF_DIR, "lidort_lin_inputs_def.f90"),
    os.path.join(MAIN_DEF_DIR, "lidort_lin_io_defs.f90"),
    os.path.join(MAIN_DEF_DIR, "lidort_lin_outputs_def.f90"),
    os.path.join(MAIN_DEF_DIR, "lidort_lin_sup_brdf_def.f90"),
    os.path.join(MAIN_DEF_DIR, "lidort_lin_sup_sleave_def.f90"),
    os.path.join(MAIN_DEF_DIR, "lidort_lin_sup_ss_def.f90"),
    os.path.join(MAIN_DEF_DIR, "lidort_lin_sup_def.f90"),
    os.path.join(MAIN_DEF_DIR, "lidort_outputs_def.f90"),
    os.path.join(MAIN_DEF_DIR, "lidort_sup_brdf_def.f90"),
    os.path.join(MAIN_DEF_DIR, "lidort_sup_sleave_def.f90"),
    os.path.join(MAIN_DEF_DIR, "lidort_sup_ss_def.f90"),
    os.path.join(MAIN_DEF_DIR, "lidort_sup_def.f90"),
    os.path.join(MAIN_DEF_DIR, "lidort_inputs_def.f90"),
]

# BRDF type definitions
BRDF_DEF_FILENAMES = [
    os.path.join(BRDF_MAIN_DIR, "brdf_lin_sup_inputs_def.f90"),
    os.path.join(BRDF_MAIN_DIR, "brdf_lin_sup_outputs_def.f90"),
    os.path.join(BRDF_MAIN_DIR, "brdf_sup_inputs_def.f90"),
    os.path.join(BRDF_MAIN_DIR, "brdf_sup_outputs_def.f90"),
]

SLEAVE_DEF_FILENAMES = [
    os.path.join(SLEAVE_MAIN_DIR, "sleave_sup_inputs_def.f90"),
]

# Order is important due to dependencies
DEF_FILENAMES = BRDF_DEF_FILENAMES + SLEAVE_DEF_FILENAMES + MAIN_DEF_FILENAMES

#### 
# Master routine filenames
# Specify a tuple to supply filename and module name otherwise the module name is expected to be the filename followed by _m

BRDF_MASTER_FILENAMES = [
    (os.path.join(BRDF_MAIN_DIR, "brdf_lin_sup_masters.f90"), "brdf_lin_sup_masters_m"),
    (os.path.join(BRDF_MAIN_DIR, "brdf_sup_masters.f90"), "brdf_sup_masters_m"),
]

REG_MASTER_FILENAMES = [
    os.path.join(REG_MAIN_DIR, "lidort_inputs.f90"),
    os.path.join(REG_MAIN_DIR, "lidort_masters.f90"),
]

LIN_MASTER_FILENAMES = [
    os.path.join(LIN_MAIN_DIR, "lidort_l_inputs.f90"),
    os.path.join(LIN_MAIN_DIR, "lidort_lcs_masters.f90"),
    os.path.join(LIN_MAIN_DIR, "lidort_lps_masters.f90"),
]

SUP_MASTER_FILENAMES = [
    (os.path.join(SUP_ACCESSORIES_DIR, "lidort_brdf_sup_accessories.f90"), "lidort_brdf_sup_accessories_m")
]

# Order is important due to dependencies
MASTER_FILE_MODULES = BRDF_MASTER_FILENAMES + REG_MASTER_FILENAMES + LIN_MASTER_FILENAMES + SUP_MASTER_FILENAMES

# -------------
# Configuration

####
# Parameters configuration

PARS_MODULE_NAME = "lidort_pars_m"

PARS_IGNORE_VARIABLES = [
    # Ignore debug write formats
    "^dw", 
    # Ignore kind storage variables
    "lidort_dpkind",
    "lidort_spkind",
    "fpk",
    "sdu",
    "ldu",
] 

####
# Type wrapper configuration

# Ignore these when parsing each file, they are loaded by the use statements into each file we parse
TYPE_IGNORE_MODULES = [
    'lidort_pars' ## Use PARS_MODULE_NAME ?
]

# Use this to indicate other source files for fparse to search for information when parsing types
TYPE_USE_SOURCE_ONLY = [
    PARS_FILENAME,
]

# Classes without an abstract base class
TYPE_NO_ABSTRACT_BASE = [
    "Lidort_Linsup_Ss_Atmos",
]

####
# Masters configuration

# Ignore these since they should be private inside LIDORT
MASTERS_IGNORE_ROUTINES = [
        'lidort_check_input_dims',
        'lidort_check_input',
        'lidort_check_input_optical',
        'lidort_derive_input',
        'lidort_l_check_input_dims',
        'lidort_lcs_fourier',
        'lidort_lps_fourier',
        'lidort_fourier',
        'lidort_init_inputs',
        'lidort_read_inputs',
        'lidort_l_init_inputs',
        'lidort_l_read_inputs',
        'set_lidort_brdf_inputs'
        'lidort_sleave_input_check',
        'lidort_sleave_input_check_error',
        'set_lidort_sleave_inputs'
]

MASTERS_CONSTRUCTOR_ARGUMENTS = {}
MASTERS_CONSTRUCTOR_ARGUMENTS["brdf_lin_sup_masters_m"] = ( 'thread' )
MASTERS_CONSTRUCTOR_ARGUMENTS["brdf_sup_masters_m"] = ( 'thread' )
MASTERS_CONSTRUCTOR_ARGUMENTS["lidort_lcs_masters_m"] = ( 'thread' )
MASTERS_CONSTRUCTOR_ARGUMENTS["lidort_lps_masters_m"] = ( 'thread' )
MASTERS_CONSTRUCTOR_ARGUMENTS["lidort_masters_m"] = ( 'thread' )
MASTERS_CONSTRUCTOR_ARGUMENTS["lidort_brdf_sup_accessories_m"] = ( 'brdf_sup_in',
                                                                   'lidort_fixin',
                                                                   'lidort_modin', )

# These types will be passed instead of being made attributes
MASTERS_COMMON_NON_ATTRS = ( 'lidort_sup_inputs', 'lidort_linsup' )

MASTERS_NON_ATTRIBUTE_TYPES = {}
MASTERS_NON_ATTRIBUTE_TYPES["lidort_lcs_master_module"] = MASTERS_COMMON_NON_ATTRS
MASTERS_NON_ATTRIBUTE_TYPES["lidort_lps_master_module"] = MASTERS_COMMON_NON_ATTRS
MASTERS_NON_ATTRIBUTE_TYPES["lidort_master_module"] = MASTERS_COMMON_NON_ATTRS

####
# Output configuration

INTERFACE_TYPES_BASE_NAME = "lidort_interface_types"

INTERFACE_MASTERS_BASE_NAME = "lidort_interface_masters"
