from spurr_ms_parse import parse_pars_wrapper, parse_spurr_type_wrappers, parse_spurr_master_modules
from vlidort_config import *

# Parse wrapper
def parse_vlidort_source(source_path):

    pars_wrapper = parse_pars_wrapper(source_path, PARS_FILENAME, PARS_MODULE_NAME, PARS_IGNORE_VARIABLES, TYPE_USE_SOURCE_ONLY)

    # Type wrappers
    type_wrappers = parse_spurr_type_wrappers(source_path, DEF_FILENAMES,
            TYPE_IGNORE_MODULES, TYPE_USE_SOURCE_ONLY)

    # Masters
    master_modules = parse_spurr_master_modules(source_path, MASTER_FILE_MODULES,
            MASTERS_IGNORE_ROUTINES, MASTERS_CONSTRUCTOR_ARGUMENTS, MASTERS_NON_ATTRIBUTE_TYPES)

    return pars_wrapper, type_wrappers, master_modules
