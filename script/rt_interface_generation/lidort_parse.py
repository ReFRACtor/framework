from spurr_ms_parse import parse_pars_wrapper, parse_spurr_type_wrappers, parse_spurr_master_modules
from lidort_config import *

# Rename variable C accessors to make LIDORT and VLIDORT interfaces match through the abstract interface
RENAME_ACCESSOR = {
    "ts_lidort_accuracy": "ts_fourier_accuracy",
} 

# Parse wrapper
def parse_lidort_source(source_path):

    pars_wrapper = parse_pars_wrapper(source_path, PARS_FILENAME, PARS_MODULE_NAME, PARS_IGNORE_VARIABLES, TYPE_USE_SOURCE_ONLY)

    # Type wrappers
    type_wrappers = parse_spurr_type_wrappers(source_path, DEF_FILENAMES,
            TYPE_IGNORE_MODULES, TYPE_USE_SOURCE_ONLY, RENAME_ACCESSOR)

    # Masters
    master_modules = parse_spurr_master_modules(source_path, MASTER_FILE_MODULES,
            MASTERS_IGNORE_ROUTINES, MASTERS_CONSTRUCTOR_ARGUMENTS, MASTERS_NON_ATTRIBUTE_TYPES)

    return pars_wrapper, type_wrappers, master_modules
