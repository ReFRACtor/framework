
import os

import numpy as np

from .base import Creator, ParamPassThru
from .util import clear_pressure
from .. import param

import refractor.framework as rf


class AerosolDefinition(ParamPassThru):
    "Defines the interface expected for aerosol config defnition blocks, values are pass through as a dictionary"

    extinction = param.InstanceOf(rf.AerosolExtinction)
    properties = param.InstanceOf(rf.AerosolProperty)


class AerosolOptical(Creator):
    "Creates an AerosolOptical object that satisfies the AtmosphereCreator's aerosol parameter"

    aerosols = param.Iterable()
    pressure = param.InstanceOf(rf.Pressure)
    relative_humidity = param.InstanceOf(rf.RelativeHumidity)
    reference_wn = param.Scalar(float, default=1e4 / 0.755)

    # The aerosol definitions are keys, by the names listed in aerosols
    open_keys = True

    def create(self, **kwargs):

        vec_extinction = []
        vec_properties = []

        for aerosol_name in self.aerosols():
            self.register_parameter(aerosol_name, param.Dict())
            aerosol_def = self.param(aerosol_name, aerosol_name=aerosol_name)

            if not "extinction" in aerosol_def:
                raise param.ParamError("exitinction value not in aerosol definition for aerosol: %s" % aerosol_name)

            if not "properties" in aerosol_def:
                raise param.ParamError("peroperties value not in aerosol definition for aerosol: %s" % aerosol_name)

            vec_extinction.append(aerosol_def['extinction'])
            vec_properties.append(aerosol_def['properties'])

        return rf.AerosolOptical(vec_extinction, vec_properties, self.pressure(), self.relative_humidity(), self.reference_wn())


class AerosolShapeGaussian(Creator):

    shape_params = param.Array(dims=1)
    pressure = param.InstanceOf(rf.Pressure)
    log_retrieval = param.Scalar(bool, default=True)

    def create(self, aerosol_name=None, **kwargs):

        if aerosol_name is None:
            raise param.ParamError("aerosol_name not supplied to creator")

        return rf.AerosolShapeGaussian(clear_pressure(self.pressure()), self.shape_params(), aerosol_name, not self.log_retrieval())


class AerosolProfileExtinction(Creator):

    extinction_profile = param.Array(dims=1)
    pressure = param.InstanceOf(rf.Pressure)

    # Callers should specify either log_retrieval or mapping; not both
    log_retrieval = param.Scalar(bool, required=False)
    mapping = param.InstanceOf(rf.StateMapping, required=False)

    def create(self, aerosol_name=None, **kwargs):

        if self.log_retrieval() is not None and self.mapping() is not None:
            raise param.ParamError("Specifying both log_retrieval and mapping is ambiguous")
        elif self.log_retrieval() is not None:
            if self.log_retrieval():
                effective_mapping = rf.StateMappingLog()
            else:
                effective_mapping = rf.StateMappingLinear()
        elif self.mapping() is not None:
            effective_mapping = self.mapping()
        else:
            effective_mapping = rf.StateMappingLinear()

        if aerosol_name is None:
            raise param.ParamError(f"aerosol_name not supplied to creator {self.__class__.__name__}")

        return rf.AerosolExtinctionLevel(clear_pressure(self.pressure()), self.extinction_profile(), aerosol_name, effective_mapping)


class AerosolPropertyHdf(Creator):

    pressure = param.InstanceOf(rf.Pressure)
    filename = param.Scalar(str)
    prop_name = param.Scalar(str, required=False)

    def create(self, aerosol_name=None, **kwargs):

        aerosol_file = rf.HdfFile(self.filename())

        if self.prop_name() is None:
            prop_name = aerosol_name
        else:
            prop_name = self.prop_name()

        if prop_name is None:
            raise param.ParamError(f"Neither prop_name nor aerosol_name supplied to creator {self.__class__.__name__}")

        return rf.AerosolPropertyHdf(aerosol_file, prop_name + "/Properties", self.pressure())


__all__ = [
    "AerosolDefinition",
    "AerosolOptical",
    "AerosolProfileExtinction",
    "AerosolPropertyHdf",
    "AerosolShapeGaussian",
]
