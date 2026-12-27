import importlib.resources
import os


def input_path():
    '''The directory of framework's data files: the environment variable
    REFRACTOR_INPUT_PATH if it is set, otherwise the data directory
    installed in the package.'''
    path = os.environ.get("REFRACTOR_INPUT_PATH")
    if path:
        return path
    return str(importlib.resources.files("refractor.framework") / "data")


refractor_input_path = input_path()

####

# General data files

aerosol_properties_filename = os.path.join(refractor_input_path, "l2_aerosol_combined.h5")
reference_atmosphere_filename = os.path.join(refractor_input_path, "reference_atmosphere.h5")

# Inputs of the program create_solar_tables
solar_line_list_filename = os.path.join(refractor_input_path, "solar_merged.108")
solar_solspec_filename = os.path.join(refractor_input_path, "solspec.composite.atl1_1.txt")
solar_continuum_param_filename = os.path.join(refractor_input_path, "solar_continuum_params.h5")

####

# Cross section related paths

cross_section_base_path = os.path.join(refractor_input_path, 'cross_sections')

# Maps gas species names to cross section filenames
cross_section_filenames = {
    'O3':     "o3abs_brion_195_660_vacfinal.dat", 
    'H2O':    "H2O_280K900mb.dat",
    'NO2':    "no2r_97.nm",
    'SO2':    "SO2_298_BISA.nm",
    'HCHO':   "H2CO_Meller_Moortgat_MPI.txt",
    'BrO':    "228kbro10cm_padded.nm",
    'CHOCHO': "CHOCHO_Xsections_250-510nm.dat",
}

# Add path to all filenames at once
for gas_name, base_name in cross_section_filenames.items():
    cross_section_filenames[gas_name] = os.path.join(cross_section_base_path, base_name)

# Conversion factors for the files above, ideally we should test rolling these conversions into the files themselves
cross_section_file_conversion_factors = {
    "O3":     1e20,
    "CHOCHO": 5e18,
}


__all__ = [
    "aerosol_properties_filename",
    "cross_section_base_path",
    "cross_section_file_conversion_factors",
    "cross_section_filenames",
    "reference_atmosphere_filename",
    "refractor_input_path",
    "solar_continuum_param_filename",
    "solar_line_list_filename",
    "solar_solspec_filename",
]
