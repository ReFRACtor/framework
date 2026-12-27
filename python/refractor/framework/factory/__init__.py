"""Objects made from a configuration: process_config makes them with the creators
in creator, whose parameters are the classes of param."""
# The block between <AUTOGEN_INIT> and </AUTOGEN_INIT> is written by mkinit from
# the modules' __all__: run script/update_init.sh after a change of a module's
# __all__, or a module added or removed (python/tests/init_test.py fails until then).

# For mkinit: imported below the block
__private__ = ["creator"]

# isort: off
# <AUTOGEN_INIT>
from .param import (
    AnyValue,
    Array,
    ArrayWithUnit,
    Choice,
    ConfigParam,
    Dict,
    DoubleWithUnit,
    InstanceOf,
    Iterable,
    NoneValue,
    ObjectVector,
    ParamError,
    Scalar,
)
from .process_config import (
    process_config,
)
# </AUTOGEN_INIT>
# isort: on

# After param, whose ArrayWithUnit is not the creator of that name
from . import creator, param
from .creator import *
