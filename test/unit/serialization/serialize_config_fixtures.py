#!/usr/bin/env python3

import os
import sys
import logging

from refractor import framework as rf
from refractor.framework.executor import load_config_module, find_config_function
from refractor.framework.factory import creator, param, process_config
from refractor.framework import write_shelve, GenericObjectMap

logging.basicConfig(level=logging.INFO)

config_dir = os.path.realpath(os.path.join(os.path.dirname(__file__), "../config"))
input_dir = os.path.realpath(os.path.join(os.path.dirname(__file__), "../data/in"))
# The fixtures are written to configuration_fixture/ under the test data, or
# to the directory given as the first argument (to compare with the
# committed ones without writing over them)
output_dir = (os.path.realpath(sys.argv[1]) if len(sys.argv) > 1 else
              os.path.join(input_dir, "configuration_fixture"))

# Define this environment variable so that it can be used within configuration to set paths that get expended out during unit testing execution
os.environ['abs_top_srcdir'] = os.path.realpath(os.path.join(os.path.dirname(__file__), "../../.."))

class SpectrumEffectListWithNull(creator.forward_model.SpectrumEffectList):
    """SpectrumEffectList, but a channel without an effect holds a null
    pointer, as the committed fixtures do, not the Python SpectrumEffectNone
    the creator puts there: that is serialized as a SWIG director holding a
    pickle, which C++ can't load (bug 37). None can't be passed through SWIG
    until F5 (DR32), and assigning an element hits SWIG's "own" assertion (bug
    73), so each channel's vector is made from its real effects and resize()
    adds the null entries, which must come last (the fluorescence effect is
    the last effect in these configurations). Never print one of these
    vectors: a null element crashes its print (bug 33)."""

    def create(self, **kwargs):
        res = []
        for chan_index, chan_eff in enumerate(super().create(**kwargs)):
            is_none = [isinstance(eff, rf.SpectrumEffectNone) for eff in chan_eff]
            nreal = is_none.index(True) if True in is_none else len(chan_eff)
            if not all(is_none[nreal:]):
                raise RuntimeError(f"Channel {chan_index}: an effect follows an empty one")
            v = rf.vector_spectrum_effect(list(chan_eff[:nreal]))
            v.resize(len(chan_eff))
            res.append(v)
        return res

class RetrievalWithoutSolver(creator.retrieval.RetrievalBaseCreator):
    """NLLSRetrieval without its solver"""

    a_priori = param.Array(dims=1)
    covariance = param.Array(dims=2)

    def create(self, **kwargs):
        res = super().create(**kwargs)
        for name in ("a_priori", "covariance"):
            res[name] = self.common_store[name] = getattr(self, name)()
        return res

class SerializeConfigObjects(object):

    def __init__(self, config_fn):

        self.config_fn = config_fn

        self._load_config_definition()
        self._instantiate_config()
        self._extract_objects()

    def _load_config_definition(self):
        """Load the configuration definition structure"""

        logging.info(f"Loading configuration: {self.config_fn}")

        config_module = load_config_module(self.config_fn)
        config_func = find_config_function(config_module)

        self.config_def = config_func()

        # The fixtures hold no solver: a test that needs one makes it from
        # the state vector, forward model and observation. The examples'
        # solver isn't made here either, since it would set the state
        # vector's covariance.
        self.config_def["retrieval"]["creator"] = RetrievalWithoutSolver
        del self.config_def["retrieval"]["solver"]
        self.config_def["forward_model"]["spectrum_effect"]["creator"] = \
            SpectrumEffectListWithNull

    def _instantiate_config(self):
        """Loads config definition and processes it into an instantiated config"""

        logging.info(f"Processing configuration")

        self.config_inst = process_config(self.config_def)

        # Update state vector with initial guess so that individual SubStateVectorObserver objects
        # have a value for their sv_full values and the state_vector state itself is non zero
        self.config_inst.retrieval.state_vector.update_state(self.config_inst.retrieval.initial_guess)

    def _extract_objects(self):
        """Copy objects from Python config into a serializable object in the form
           used by the ConfigurationFixture classes"""

        logging.info("Extracting objects to serialize")

        self.obj_map = GenericObjectMap()

        # Copy base objects
        config_object_names = [
            "atmosphere",
            "instrument",
            "spectrum_sampling",
            "forward_model",
        ]

        for config_name in config_object_names:
            self.obj_map[config_name] = self.config_inst[config_name]

        # Copy atmosphere objects
        config_object_names = [
            "absorber",
            "aerosol",
            "pressure",
            "temperature",
            "ground",
        ]

        for config_name in config_object_names:
            self.obj_map[config_name] = getattr(self.config_inst.atmosphere, config_name)

        retrieval = self.config_inst.retrieval
        self.obj_map["state_vector"] = retrieval.state_vector

        # A GenericObjectMap holds objects, not arrays, so these are wrapped
        for name, cls in (("initial_guess", rf.ArrayWithUnit_double_1),
                          ("a_priori", rf.ArrayWithUnit_double_1),
                          ("covariance", rf.ArrayWithUnit_double_2)):
            self.obj_map[name] = cls(retrieval[name], "dimensionless")

        # Remaining objects
        self.obj_map["spectral_window"] = self.config_inst.spec_win
        self.obj_map["level_1b"] = self.config_inst.input.l1b
        self.obj_map["observation"] = rf.ObservationLevel1b(
            self.config_inst.input.l1b, self.config_inst.instrument,
            self.config_inst.forward_model.spectral_grid)
        self.obj_map["rt"] = self.config_inst.radiative_transfer

    def dump(self, serialized_fn):
        """Serialized objects into an output file"""

        logging.info(f"Writing serialized objects: {serialized_fn}")
        write_shelve(serialized_fn, self.obj_map)

class SerializeWithFluorescence(SerializeConfigObjects):

    def _load_config_definition(self):
        super()._load_config_definition()
        
        self.config_def["fluorescence"] = creator.util.ObjectCapture(rf.FluorescenceEffect)
        self.config_def["order"].append("fluorescence")

    def _extract_objects(self):
        super()._extract_objects()

        self.obj_map["fluorescence"] = self.config_inst.fluorescence
 
def serialize_config(config_fn, serialized_fn):

    ser = SerializeConfigObjects(config_fn)
    ser.dump(serialized_fn)

def serialize_fluor_config(config_fn, serialized_fn):

    ser = SerializeWithFluorescence(config_fn)
    ser.dump(serialized_fn)

serialize_config(os.path.join(config_dir, "lambertian_example_config.py"),
                 os.path.join(output_dir, "lambertian_example_config.bin.gz"))

serialize_config(os.path.join(config_dir, "coxmunk_example_config.py"),
                 os.path.join(output_dir, "coxmunk_example_config.bin.gz"))

serialize_config(os.path.join(config_dir, "coxmunk_lambertian_example_config.py"),
                 os.path.join(output_dir, "coxmunk_lambertian_example_config.bin.gz"))

serialize_config(os.path.join(config_dir, "brdf_veg_example_config.py"),
                 os.path.join(output_dir, "brdf_veg_example_config.bin.gz"))

serialize_config(os.path.join(config_dir, "brdf_soil_example_config.py"),
                 os.path.join(output_dir, "brdf_soil_example_config.bin.gz"))

serialize_config(os.path.join(config_dir, "two_broadener_example_config.py"),
                 os.path.join(output_dir, "two_broadener_example_config.bin.gz"))

serialize_fluor_config(os.path.join(config_dir, "fluorescence_example_config.py"),
                       os.path.join(output_dir, "fluorescence_example_config.bin.gz"))

serialize_fluor_config(os.path.join(config_dir, "rayleigh_only_example_config.py"),
                       os.path.join(output_dir, "rayleigh_only_example_config.bin.gz"))
