import numpy as np

import refractor.framework as rf

from .base import Creator
from .util import clear_pressure
from .. import param

class Linear(Creator):
    '''Creator for Linear or "one-to-one" mapping'''

    def create(self, **kwargs):
        return rf.StateMappingLinear()


class Log(Creator):
    '''Creator for Log mapping'''

    def create(self, **kwargs):
        return rf.StateMappingLog()


class Offset(Creator):
    '''Creator for Offset mapping'''
    offset = param.Scalar(float, required=False, default=0.0)
    # TODO: Be nice to get offsetee from value() of our parent
    offsetee = param.Array(dims=1)

    def create(self, **kwargs):
        return rf.StateMappingOffset(self.offset(), self.offsetee())


class Scale(Creator):
    '''Creator for Scale mapping'''
    scaling = param.Scalar(float, required=False, default=1.0)
    # TODO: Be nice to get scalee from value() of our parent
    scalee = param.Array(dims=1)

    def create(self, **kwargs):
        return rf.StateMappingScale(self.scaling(), self.scalee())


class Gaussian(Creator):
    '''Creator for Gaussian mapping'''
    pressure = param.InstanceOf(rf.Pressure)
    linear_aod = param.Scalar(bool, default=True)

    def create(self, **kwargs):
        return rf.StateMappingGaussian(clear_pressure(self.pressure()), self.linear_aod())


class InterpolateLinearLinear(Creator):
    '''Creator for the StateMappingInterpolateLinearLinear mapping, from pressure_from to pressure_to'''
    pressure_to = param.InstanceOf(rf.Pressure)
    pressure_from = param.InstanceOf(rf.Pressure)

    def create(self, **kwargs):
        return rf.StateMappingInterpolateLinearLinear(self.pressure_to(), self.pressure_from())

class InterpolateLogLinear(Creator):
    '''Creator for the StateMappingInterpolateLogLinear mapping, from pressure_from to pressure_to'''
    pressure_to = param.InstanceOf(rf.Pressure)
    pressure_from = param.InstanceOf(rf.Pressure)

    def create(self, **kwargs):
        return rf.StateMappingInterpolateLogLinear(self.pressure_to(), self.pressure_from())

class InterpolateLogLog(Creator):
    '''Creator for the StateMappingInterpolateLogLog mapping, from pressure_from to pressure_to'''
    pressure_to = param.InstanceOf(rf.Pressure)
    pressure_from = param.InstanceOf(rf.Pressure)

    def create(self, **kwargs):
        return rf.StateMappingInterpolateLogLog(self.pressure_to(), self.pressure_from())

class InterpolateLinearLog(Creator):
    '''Creator for the StateMappingInterpolateLinearLog mapping, from pressure_from to pressure_to'''
    pressure_to = param.InstanceOf(rf.Pressure)
    pressure_from = param.InstanceOf(rf.Pressure)

    def create(self, **kwargs):
        return rf.StateMappingInterpolateLinearLog(self.pressure_to(), self.pressure_from())

class Composite(Creator):
    '''Creator for a mapping composed of others'''

    mappings = param.Iterable(rf.StateMapping)

    def create(self, **kwargs):

        mappings_inp = self.mappings()
        mappings_vec = []

        for map_obj in mappings_inp:
            mappings_vec.append(map_obj)
        
        return rf.StateMappingComposite(mappings_vec)

class NotRetrieved(Creator):
    '''Creates a mapping where the element is not retrieved by setting as having no retrieval indexes'''

    def create(self, **kwargs):
        no_indexes = np.zeros(0, dtype=bool)
        return rf.StateMappingAtIndexes(no_indexes)


__all__ = [
    "Composite",
    "Gaussian",
    "InterpolateLinearLinear",
    "InterpolateLinearLog",
    "InterpolateLogLinear",
    "InterpolateLogLog",
    "Linear",
    "Log",
    "NotRetrieved",
    "Offset",
    "Scale",
]
