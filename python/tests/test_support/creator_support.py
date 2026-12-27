# Support for the factory_creator_<module>_test.py files (plan FT5): the
# inputs a creator needs, taken from a processed example configuration,
# and a helper that builds one creator from a small config dict.
import os
import warnings

import numpy as np
import pytest

# The tests take rf from here with their star import
import refractor.framework as rf  # noqa: F401

from refractor.framework.executor import find_config_function, load_config_module
from refractor.framework.factory import creator, param
from refractor.framework.factory.creator import base as creator_base

# The tests do not check the deprecation warnings of the creators
warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.filterwarnings("ignore", category=UserWarning)

example_config_dir = os.path.join(os.path.dirname(__file__),
                                  "../../../test/unit/config")
unit_test_dir = os.path.join(os.path.dirname(__file__),
                             "../../../test/unit/data")


def example_config(name="lambertian"):
    pytest.importorskip("h5py")    # the example configurations read with it
    fname = os.path.join(example_config_dir, f"{name}_example_config.py")
    return find_config_function(load_config_module(fname))()


_store_cache = {}


def processed_common_store(name="lambertian"):
    '''The common store of a processed example configuration: every
    object the configuration's creators saved (l1b, met, spec_win,
    instrument, pressure, temperature, absorber, aerosol, ground,
    atmosphere, radiative_transfer, forward_model, state_vector,
    retrieval_components, ...). Cached, so tests must not change the
    objects. A creator test makes its own copy of the dict.'''
    if name not in _store_cache:
        top = creator.base.SaveToCommon(example_config(name))
        top()
        _store_cache[name] = top.common_store
    return _store_cache[name]


@pytest.fixture(scope="session")
def lam():
    '''Common store of the processed lambertian example configuration.'''
    return processed_common_store("lambertian")


@pytest.fixture(autouse=True)
def clean_creator_registry():
    '''Creators that listen for objects (StateVector, ObjectCapture, ...)
    register in a module global: leave it empty after each test.'''
    creator_base.subscribed_observers.clear()
    yield
    creator_base.subscribed_observers.clear()


def make(cls, store=None, **config):
    '''Make a creator from a config dict, with a copy of the (common)
    store, so its saves into the store do not leak into other tests.'''
    return cls(config, common_store=dict(store or {}))


def build(cls, store=None, create_args=None, **config):
    '''Build the creator's object (the create function, which the
    __call__ of a creator wraps).'''
    return make(cls, store, **config).create(**(create_args or {}))
