import numpy as np

from .base import Creator, CreatorError
from .util import as_vector_string
from .. import param

from .atmosphere import AtmosphereCreator
from .forward_model import ForwardModel

import refractor.framework as rf

class PressureWithCloudHandling(Creator):
    """Creates a PressureWithCloudHandling object that encapsulates another Pressure object 
    with the ability to switch on and off cloud computations when used in conjunction with
    ForwardModelWithCloudHandling"""

    pressure_clear = param.InstanceOf(rf.Pressure)
    cloud_pressure_level = param.Scalar(float)

    def create(self, **kwargs):

        return rf.PressureWithCloudHandling(self.pressure_clear(), self.cloud_pressure_level())

class GroundWithCloudHandling(Creator):
    """Creates a GroundWithCloudHandling object that encapsulates another Ground object 
    with the ability to switch on and off cloud computations when used in conjunction with
    ForwardModelWithCloudHandling"""

    ground_clear = param.InstanceOf(rf.Ground)
    cloud_albedo = param.Scalar(float)

    # The cloud ground is a Lambertian surface of the fixed cloud albedo in
    # every channel, so it needs the channels' names and reference points
    num_channels = param.Scalar(int)
    band_reference = param.ArrayWithUnit(dims=1)
    desc_band_name = param.Iterable()

    def create(self, **kwargs):

        ground_clear = self.ground_clear()
        num_channels = self.num_channels()
        albedo = np.full((num_channels, 1), self.cloud_albedo())
        not_retrieved = rf.StateMappingAtIndexes(np.zeros(num_channels, dtype=bool))
        ground_cloud = rf.GroundLambertian(albedo, self.band_reference(),
                                           as_vector_string(self.desc_band_name()),
                                           not_retrieved)

        return rf.GroundWithCloudHandling(ground_clear, ground_cloud)

class AtmosphereWithCloudHandling(AtmosphereCreator):

    """This creator stands in place for the nominal atmosphere creator. It wraps the Pressure and Ground objects 
    with those that enable the ability to model clouds using these values:

    * cloud_pressure_level
    * cloud_albedo

    This creator is convenience over using PressureWithCloudHandling and GroundWithCloudHandling seperately
    by replacing the pressure and ground values with in config definition

    This creator must be used with the ForwardModelWithCloudHandling creator which defines:
    * cloud_fraction
    """

    cloud_pressure_level = param.Scalar(float)
    cloud_albedo = param.Scalar(float)

    def __init__(self, config_def, common_store=None):

        # The caller's dictionary stays as it is: another creator may be made from it
        config_def = dict(config_def)

        config_def['pressure'] = { 
            'creator': PressureWithCloudHandling,
            'pressure_clear': config_def['pressure'],
            'cloud_pressure_level': config_def['cloud_pressure_level'],
        }

        config_def['ground'] = {
            'creator': GroundWithCloudHandling,
            'ground_clear': config_def['ground'],
            'cloud_albedo': config_def['cloud_albedo'],
        }
 
        super().__init__(config_def, common_store)

class ForwardModelWithCloudHandling(ForwardModel):

    """Creates a ForwardModelWithCloudHandling object that handles computing cloudy atmospheres defined by:
    * cloud_fraction

    It must be used with a AtmosphereWithCloudHandling creator or with the PressureWithCloudHandling and
    GroundWithCloudHandling creators together which define:
    * cloud_pressure_level
    * cloud_albedo

    Currently, the only retrievable component is cloud_fraction.
    """

    cloud_fraction = param.Scalar(float)

    def create(self, **kwargs):

        fm_clear = super().create(**kwargs)
        cloud_fraction = rf.CloudFractionFromState(self.cloud_fraction())

        fm_cloud = rf.ForwardModelWithCloudHandling(fm_clear, cloud_fraction)

        # What the forward model switches between clear and cloudy
        found = list(fm_clear.find_all_subobject_of_type(rf.GenericObjectWithCloudHandling))
        for obj in found:
            fm_cloud.add_cloud_handling_object(obj)

        if len(found) == 0:
            raise CreatorError("The forward model has no object that handles clouds, so the cloud fraction would have no effect. "
                               "Use the AtmosphereWithCloudHandling creator for the atmosphere")

        # Monkey patch this attribute since it is needed in other Creators
        # TODO: Add spectral_grid to forward model interface or move out to its own Creator
        fm_cloud.spectral_grid = fm_clear.spectral_grid

        return fm_cloud


__all__ = [
    "AtmosphereWithCloudHandling",
    "ForwardModelWithCloudHandling",
    "GroundWithCloudHandling",
    "PressureWithCloudHandling",
]
