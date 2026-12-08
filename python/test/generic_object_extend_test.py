from refractor.framework import *
from test_support import *

def test_subobj(sample_forward_model):
    #print(list(sample_forward_model.subobject()))
    assert len(list(sample_forward_model.find_all_subobject_of_type(IlsInstrument))) == 1
    print(sample_forward_model.find_subobject_of_type(IlsInstrument))
    
    


# Origin: plan FT5 (A17): subobject() walks into the subobjects of the
# subobjects unless told not to
def test_subobject_recursive_and_not(sample_forward_model):
    everything = list(sample_forward_model.subobject())
    direct = list(sample_forward_model.subobject(recursive=False))
    assert 0 < len(direct) < len(everything)
    # each is the most specific class, not the base the C++ list holds
    assert all(type(x).__name__ != "GenericObject" for x in everything)
    assert any(isinstance(x, rf.Absorber) for x in everything)
    assert not any(isinstance(x, rf.Absorber) for x in direct)


# Origin: plan FT5 (A17): an object without subobjects gives none, and the
# first of a type that is not there is None
def test_subobject_of_a_leaf_and_missing_type(sample_pressure):
    assert list(sample_pressure.subobject()) == []
    assert sample_pressure.find_subobject_of_type(IlsInstrument) is None
    assert list(sample_pressure.find_all_subobject_of_type(IlsInstrument)) == []


# Origin: plan FT5 (A17): find_all_subobject_of_type does not give the same
# C++ object twice, though it is a subobject of several others
def test_find_all_subobject_of_type_removes_duplicates(sample_forward_model):
    found = list(sample_forward_model.find_all_subobject_of_type(Pressure))
    assert len(found) >= 1
    for i, a in enumerate(found):
        for b in found[i + 1:]:
            assert not a.is_same_ptr(b)
    # whereas the walk itself meets the pressure more than once
    walk = [x for x in sample_forward_model.subobject()
            if isinstance(x, Pressure)]
    assert len(walk) > len(found)
    assert sample_forward_model.find_subobject_of_type(Pressure).is_same_ptr(
        found[0])


# Origin: plan FT5 (A17): the subobjects are real, usable objects
def test_subobjects_are_usable(sample_forward_model):
    ils = sample_forward_model.find_subobject_of_type(IlsInstrument)
    assert isinstance(ils, IlsInstrument)
    assert ils.number_spectrometer() == 3
    solar = sample_forward_model.find_subobject_of_type(SolarModel)
    assert isinstance(solar, SolarModel)
