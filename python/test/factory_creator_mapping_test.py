from test_support import *
from test_support.creator_support import *


# Origin: plan FT5 (A15)
def test_linear_log_mappings():
    assert isinstance(build(creator.mapping.Linear), rf.StateMappingLinear)
    assert isinstance(build(creator.mapping.Log), rf.StateMappingLog)


# Origin: plan FT5 (A15)
def test_offset_scale_mappings():
    m = build(creator.mapping.Offset, offset=2.0, offsetee=np.array([1.0]))
    assert isinstance(m, rf.StateMappingOffset)
    m = build(creator.mapping.Scale, scaling=3.0, scalee=np.array([2.0]))
    assert isinstance(m, rf.StateMappingScale)


# Origin: plan FT5 (A15, A16): the defaults of offset and scaling
def test_offset_scale_defaults():
    m = make(creator.mapping.Offset, offsetee=np.array([1.0]))
    assert m.offset() == 0.0
    m = make(creator.mapping.Scale, scalee=np.array([1.0]))
    assert m.scaling() == 1.0
    with pytest.raises(KeyError):
        build(creator.mapping.Scale)


# Origin: plan FT5 (A15)
def test_gaussian_mapping(lam):
    m = build(creator.mapping.Gaussian, pressure=lam["pressure"])
    assert isinstance(m, rf.StateMappingGaussian)


# Origin: plan FT5 (A15)
def test_not_retrieved_mapping():
    m = build(creator.mapping.NotRetrieved)
    assert isinstance(m, rf.StateMappingAtIndexes)
    assert len(m.retrieval_indexes) == 0


# Origin: plan FT5 (A15)
def test_composite_mapping():
    m = build(creator.mapping.Composite,
              mappings=[rf.StateMappingLog(), rf.StateMappingLinear()])
    assert isinstance(m, rf.StateMappingComposite)
    with pytest.raises(param.ParamError):
        build(creator.mapping.Composite, mappings=[1, 2])


# Origin: plan FT5 (A15). bug 20: mapping.py:57,65,73,81 call
# rf.StateMappingInerpolate*, which is misspelled, so the four
# interpolate mapping creators raise AttributeError.
@pytest.mark.parametrize("cls", [creator.mapping.InterpolateLinearLinear,
                                 creator.mapping.InterpolateLogLinear,
                                 creator.mapping.InterpolateLogLog,
                                 creator.mapping.InterpolateLinearLog])
@pytest.mark.xfail(strict=True, raises=AttributeError,
                   reason="bug 20: the creator calls rf.StateMappingInerpolate*")
def test_interpolate_mappings(lam, cls):
    m = build(cls, pressure_to=lam["pressure"], pressure_from=lam["pressure"])
    assert isinstance(m, rf.StateMapping)
