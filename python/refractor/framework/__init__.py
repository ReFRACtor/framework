"""ReFRACtor framework: the C++ classes, and what is written in Python around
them. The rest are subpackages, imported by name:

    factory     creator, param, process_config
    config      refractor_config, strategy_list
    executor    load_config_module, find_config_function
    heritage    StrategyExecutor, output
    programs    what the installed programs run
"""
# The block between <AUTOGEN_INIT> and </AUTOGEN_INIT> is written by mkinit from
# the modules' __all__: run script/update_init.sh after a change of a module's
# __all__, or a module added or removed (python/tests/init_test.py fails until then).
# There is no __all__ here: the C++ names come from a star import mkinit can't see.

# For mkinit: what isn't imported here. Nothing that needs netCDF4, matplotlib or
# scipy may be (init_test.py checks).
__private__ = ["config", "data", "executor", "factory", "heritage", "programs", "version_util"]

# The C++ classes. First, so that a Python module can replace a C++ name.
from refractor.framework_swig.all import *

# isort: split
# SWIG's modules have no __all__, so their star import brings what they import
del BUILD_USER, CM_VERSION, MAJOR_VERSION, SOURCE_DIRECTORY, dt, mname, np, os, refractor, typing, weakref  # noqa: F821
from refractor.framework_swig.version import __version__

# isort: off
# <AUTOGEN_INIT>
from .swig_shelve import (
    SQLiteShelf,
    have_jsonpickle,
    read_shelve,
    shelve_time_after,
    write_shelve,
)
# </AUTOGEN_INIT>
# isort: on

# mkinit doesn't look into subpackages
from .director import OSSForwardModel, OSSForwardModelSpectralGrid, SpectralFitSampleGrid, SpectrumEffectNone
from .input import (
    aerosol_properties_filename,
    cross_section_base_path,
    cross_section_file_conversion_factors,
    cross_section_filenames,
    reference_atmosphere_filename,
    refractor_input_path,
    solar_continuum_param_filename,
    solar_line_list_filename,
    solar_solspec_filename,
)

# Adds methods to GenericObject, and has nothing to import by name
from . import generic_object_extend

# Adds constructors to StateMappingBasisMatrix, and has nothing to import by name
from . import state_mapping_extend

# Sends the C++ messages to Python's logging, and has nothing to import by name
from . import python_logger
