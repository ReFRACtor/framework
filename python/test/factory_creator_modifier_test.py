from test_support import *
from test_support.creator_support import *
from refractor.framework.factory.creator import modifier


class Counted(creator.Creator):
    '''Counts how many times it was made.'''
    x = param.Scalar()
    made = 0

    def create(self, **kwargs):
        type(self).made += 1
        return {"value": self.x() * 2}


@pytest.fixture(autouse=True)
def clear_singletons():
    modifier.clear_singleton_objects()
    Counted.made = 0
    yield
    modifier.clear_singleton_objects()


# Origin: plan FT5 (A15): the wrapped creator is made once, later calls
# return the same object
def test_singleton_creates_once():
    S = creator.modifier.singleton(Counted)
    assert issubclass(S, creator.base.ParamIterateCreator)
    a = S({"x": 3})()
    b = S({"x": 99})()
    assert a is b
    assert a == {"value": 6}
    assert Counted.made == 1


# Origin: plan FT5 (A15): the objects made inside are replayed to the
# creators listening for them when the second call uses the stored value
def test_singleton_replays_captured_objects():
    class Inner(creator.Creator):
        def create(self, **kwargs):
            return [rf.DoubleWithUnit(1.0, "m")]

    class Maker(creator.Creator):
        def create(self, **kwargs):
            # an object made by a creator inside this one
            return Inner({}, common_store=self.common_store)()

    class Listener(creator.Creator):
        def __init__(self, *a, **kw):
            super().__init__(*a, **kw)
            self.got = []
            self.register_to_receive(rf.DoubleWithUnit, False)

        def receive(self, obj):
            self.got.append(obj)

    S = creator.modifier.singleton(Maker)
    listener = Listener({})
    first = S({})()
    n_first = len(listener.got)
    assert n_first >= 1
    second = S({})()
    assert second is first
    # the listener was sent what the first call made, again
    assert len(listener.got) > n_first


# Origin: plan FT5 (A15): a key keeps singletons apart, and the storage can
# be given
def test_singleton_key_and_storage():
    S1 = creator.modifier.singleton(Counted, key="one")
    S2 = creator.modifier.singleton(Counted, key="two")
    assert S1({"x": 1})() is not S2({"x": 1})()
    assert Counted.made == 2
    store, objs = {}, {}
    S3 = creator.modifier.singleton(Counted, instances=store,
                                    captured_objects=objs)
    S3({"x": 1})()
    assert list(store) == ["Counted"]
    # clear_singleton_objects empties the given storage too
    modifier.clear_singleton_objects()
    assert store == {}
    S3({"x": 1})()
    assert Counted.made == 4


# Origin: plan FT5 (A15): the singleton takes the parameters of the creator
# it wraps, and checks them
def test_singleton_parameters():
    S = creator.modifier.singleton(Counted)
    assert isinstance(S.x, param.Scalar)
    with pytest.raises(param.ParamError):
        S({"x": [1, 2]})()


# Origin: plan FT5 (A16): clear_singleton_objects refuses a store that is
# not a dict
def test_clear_singleton_objects_bad_store():
    modifier.object_stores.append([1])
    try:
        with pytest.raises(ValueError, match="Unknown object store"):
            modifier.clear_singleton_objects()
    finally:
        modifier.object_stores.remove([1])
