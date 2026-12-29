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
    # by default the key is the module and the name of the creator
    assert list(store) == [f"{__name__}.Counted"]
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


# Origin: review pass 1 of 2026-12, P3: the wrapped creator's parameters took
# no keyword arguments, which AbsorberVmrLevel and others pass to theirs
def test_singleton_passes_keyword_arguments():
    class NeedsName(creator.Creator):
        x = param.Scalar()

        def create(self, gas_name=None, **kwargs):
            return self.x(gas_name=gas_name)

    S = creator.modifier.singleton(NeedsName)
    assert S({"x": lambda gas_name=None: gas_name + " value"})(gas_name="O3") == "O3 value"


# Origin: review pass 1 of 2026-12, P3: after a create that raised, the
# singleton went on capturing the objects of every other creator
def test_singleton_that_fails_stops_capturing():
    fail = [True]

    class Fails(creator.Creator):
        def create(self, **kwargs):
            Counted({"x": 1}, common_store=self.common_store)()
            if fail[0]:
                raise RuntimeError("on purpose")
            return 5

    captured = {}
    S = creator.modifier.singleton(Fails, instances={}, captured_objects=captured)
    with pytest.raises(RuntimeError, match="on purpose"):
        S({})()
    assert len(creator_base.subscribed_observers) == 0
    # nor is what the failed one made kept
    assert captured == {}
    Counted({"x": 1})()
    assert captured == {}
    # and it can be tried again
    fail[0] = False
    assert S({})() == 5
    assert len(captured) == 1


# Origin: review pass 1 of 2026-12, P3: a creator that returns None was made
# each time
def test_singleton_of_none():
    made = []

    class MakesNone(creator.Creator):
        def create(self, **kwargs):
            made.append(1)

    S = creator.modifier.singleton(MakesNone)
    assert S({})() is None
    assert S({})() is None
    assert len(made) == 1


# Origin: review pass 1 of 2026-12, P3: two creators with the same name in
# different places shared one object
def test_singleton_same_name():
    def other():
        class Counted(creator.Creator):
            def create(self, **kwargs):
                return "other"
        return Counted

    assert creator.modifier.singleton(Counted)({"x": 3})() == {"value": 6}
    assert creator.modifier.singleton(other())({})() == "other"


# Origin: review pass 1 of 2026-12, found with P3: an empty store equals any
# other empty store, so the second one wasn't kept for clear_singleton_objects
def test_clear_singleton_objects_empty_stores():
    store, captured = {}, {}
    creator.modifier.singleton(Counted, instances=store, captured_objects=captured)
    assert any(s is store for s in modifier.object_stores)
    assert any(s is captured for s in modifier.object_stores)
    assert any(s is modifier.singleton_captured_objects for s in modifier.object_stores)


# Origin: review pass 1 of 2026-12, DP3: the keys are those of the wrapped creator
def test_singleton_unknown_key():
    with pytest.raises(param.ParamError, match=r"singleton\(Counted\) has no parameter named y"):
        creator.modifier.singleton(Counted)({"x": 3, "y": 4})
