import copy
import numpy as np

from test_support import *

import refractor.framework as rf
from refractor.framework.factory.creator.ground import GroundRossLi


def make_creator(**extra):
    weights = np.array([[0.04, 0.02, 0.01],
                        [0.30, 0.15, 0.05]])
    ref = rf.ArrayWithUnit_double_1(np.array([0.46, 0.86]), "micron")
    params = dict(kernel_weights=weights, band_reference=ref, desc_band_name=["B1", "B2"])
    params.update(extra)
    return weights, GroundRossLi(params)


def test_creator_builds_the_ground():
    weights, creator = make_creator()
    ground = creator.create()
    assert isinstance(ground, rf.GroundRossLi)
    assert ground.number_spectrometer() == 2
    # kiso, kvol, kgeo of each band are the columns of the weights array
    for band in range(2):
        assert ground.kiso(band).value == pytest.approx(weights[band, 0])
        assert ground.kvol(band).value == pytest.approx(weights[band, 1])
        assert ground.kgeo(band).value == pytest.approx(weights[band, 2])
        sp = ground.surface_parameter(15000.0, band).value
        assert list(sp) == pytest.approx(list(weights[band]))


def test_which_retrieved_selects_state_vector_elements():
    # only the volumetric weight of the second band is retrieved
    which = np.zeros((2, 3), dtype=bool)
    which[1, 1] = True
    _, creator = make_creator(which_retrieved=which)
    ground = creator.create()
    # one retrieved element, and it is the volumetric weight of the second band
    sv = rf.StateVector()
    sv.add_observer(ground)
    sv.update_state(np.array([0.15]))
    assert ground.kvol(1).value == pytest.approx(0.15)
    assert list(sv.state_vector_name) == ["Ground Ross-Li B2 Kvol"]


def test_wrong_number_of_weights_is_refused():
    ref = rf.ArrayWithUnit_double_1(np.array([0.46, 0.86]), "micron")
    creator = GroundRossLi({"kernel_weights": np.zeros((2, 2)), "band_reference": ref, "desc_band_name": ["B1", "B2"]})
    with pytest.raises(Exception):
        creator.create()


def test_scaled_option_selects_the_scaled_kernels():
    _, creator = make_creator()
    standard = creator.create()
    assert standard.scaled is False
    assert standard.spurr_brdf_type == rf.ROSSLI
    _, creator = make_creator(scaled=True)
    scaled = creator.create()
    assert scaled.scaled is True
    assert scaled.spurr_brdf_type == rf.ROSSLI_SCALED
    # a copy keeps the choice
    assert copy.deepcopy(scaled).spurr_brdf_type == rf.ROSSLI_SCALED
