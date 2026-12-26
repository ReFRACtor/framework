from spurr_ms_parse import parse_pars_wrapper, parse_spurr_type_wrappers, parse_spurr_master_modules
from vlidort_config import *

# Rename variable C accessors to make LIDORT and VLIDORT interfaces match through the abstract interface
RENAME_ACCESSOR = {
    "ts_ngreek_moments_input": "ts_nmoments_input",
    "ts_greekmat_total_input" : "ts_phasmoms_total_input",
    "ts_l_greekmat_total_input" : "ts_l_phasmoms_total_input",

    "ts_vlidort_accuracy": "ts_fourier_accuracy",

    "ts_do_user_vzangles": "ts_do_user_streams",
    "ts_n_user_vzangles": "ts_n_user_streams",
    "ts_user_vzangles_input": "ts_user_angles_input",

    "ts_n_szangles": "ts_nbeams",
    "ts_szangles": "ts_beam_szas",
}

# Parse wrapper
def parse_vlidort_source(source_path):

    pars_wrapper = parse_pars_wrapper(source_path, PARS_FILENAME, PARS_MODULE_NAME, PARS_IGNORE_VARIABLES, TYPE_USE_SOURCE_ONLY)

    # Type wrappers
    type_wrappers = parse_spurr_type_wrappers(source_path, DEF_FILENAMES,
            TYPE_IGNORE_MODULES, TYPE_USE_SOURCE_ONLY, RENAME_ACCESSOR)

    # Masters
    master_modules = parse_spurr_master_modules(source_path, MASTER_FILE_MODULES,
            MASTERS_IGNORE_ROUTINES, MASTERS_CONSTRUCTOR_ARGUMENTS, MASTERS_NON_ATTRIBUTE_TYPES)

    return pars_wrapper, type_wrappers, master_modules
