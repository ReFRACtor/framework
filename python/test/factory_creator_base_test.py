from test_support import *
from test_support.creator_support import *
from refractor.framework.factory import process_config


class Marker(object):
    pass


class Sum(creator.Creator):
    x = param.Scalar()
    y = param.Scalar(default=10)

    def create(self, **kwargs):
        return self.x() + self.y()


# Origin: plan FT5 (A15, A16): ConfigDict is a dict with attribute access
def test_config_dict():
    d = creator.base.ConfigDict(a=1)
    assert d.a == 1
    d.b = 2
    assert d["b"] == 2
    with pytest.raises(AttributeError, match="c not found"):
        d.c
    assert isinstance(d, dict)


# Origin: plan FT5 (A16): the arguments of the constructor
def test_creator_constructor_checks():
    with pytest.raises(TypeError, match="config definition"):
        Sum([1, 2])
    with pytest.raises(TypeError, match="common store"):
        Sum({}, common_store=[1])
    # The common store is shared, not copied
    store = {"x": 1}
    assert Sum({}, common_store=store).common_store is store
    # Without one, a creator has its own
    assert Sum({}).common_store == {}


# Origin: plan FT5 (A16): names the class uses itself are no parameters
def test_reserved_parameter_names():
    class Bad(creator.Creator):
        parameters = param.Scalar()
    with pytest.raises(param.ParamError, match="reserved"):
        Bad({})
    with pytest.raises(param.ParamError, match="reserved"):
        class Bad2(creator.Creator):
            common_store = param.Scalar()
        Bad2({})


# Origin: plan FT5 (A16). bug 51: base.py Creator.register_parameter
# builds its error message with "attr_name", which is not defined there
# (it is param_name), so registering a reserved name raises NameError
# instead of the ParamError.
@pytest.mark.xfail(strict=True, raises=NameError,
                   reason="bug 51: register_parameter's reserved "
                   "name error uses an undefined name")
def test_register_reserved_parameter_name():
    with pytest.raises(param.ParamError, match="reserved"):
        Sum({}).register_parameter("create", param.Scalar())


# Origin: plan FT5 (A15, A16): where a parameter's value comes from: the
# config first, then the common store, then the default; a required one
# that is nowhere is a KeyError, a wrong one a ParamError that names the
# creator and the parameter
def test_parameter_value_sources():
    assert Sum({"x": 1, "y": 2}).create() == 3
    assert Sum({"x": 1}).create() == 11
    assert Sum({}, common_store={"x": 5, "y": 6}).create() == 11
    # the config wins over the common store
    assert Sum({"x": 1}, common_store={"x": 5, "y": 6}).create() == 7
    with pytest.raises(KeyError, match="x.*Sum"):
        Sum({}).create()
    with pytest.raises(param.ParamError, match="parameter named x.*Sum"):
        Sum({"x": [1, 2]}).create()
    # an unknown parameter name
    with pytest.raises(KeyError, match="Unregistered parameter z"):
        Sum({}).param("z")
    # param() is the same as the call
    assert Sum({"x": 3}).param("x") == Sum({"x": 3}).x() == 3


# Origin: plan FT5 (A15): a callable is called with the keyword arguments
# of the request
def test_parameter_callable_receives_kwargs():
    got = {}

    def f(**kw):
        got.update(kw)
        return 4
    assert Sum({"x": f}).param("x", gas_name="O2") == 4
    assert got == {"gas_name": "O2"}


# Origin: plan FT5 (A15): nested creators, by block and by class
def test_nested_creators():
    c = Sum({"x": {"creator": Sum, "x": 1, "y": 1},
             "y": {"creator": Sum, "x": 2, "y": 2}})
    assert c.create() == 6
    # a creator class alone is made with no config of its own: it takes
    # its values from the common store
    class Fixed(creator.Creator):
        def create(self, **kwargs):
            return 7
    assert Sum({"x": Fixed, "y": 1}).create() == 8
    # A class given as the value of "creator" itself is not nested
    assert not isinstance(Sum({"creator": Sum, "x": 1}).config_def["creator"],
                          creator.Creator)
    # the nested ones share the common store
    store = {}
    c = Sum({"x": {"creator": Sum, "x": 1}}, common_store=store)
    assert c.config_def["x"].common_store is store


# Origin: plan FT5 (A15)
def test_create_direct_and_not_implemented():
    assert Sum.create_direct(x=1, y=2) == 3
    with pytest.raises(NotImplementedError):
        creator.Creator({}).create()


# Origin: plan FT5 (A15): the creators registered for a type are sent the
# objects other creators make; one that is called leaves the registry
# unless it asked to stay
def test_dispatch_to_registered_creators():
    class Receiver(creator.Creator):
        def __init__(self, *a, **kw):
            super().__init__(*a, **kw)
            self.got = []
            self.register_to_receive(Marker)

        def receive(self, obj):
            self.got.append(obj)

        def create(self, **kwargs):
            return "done"

    class Maker(creator.Creator):
        def create(self, **kwargs):
            return Marker()

    class ListMaker(creator.Creator):
        def create(self, **kwargs):
            return [Marker(), Marker()]

    r = Receiver({})
    m = Maker({})()
    assert r.got == [m]
    # a list is sent item by item (and the list, which is no Marker)
    ListMaker({})()
    assert len(r.got) == 3
    # the receiver leaves the registry when its own create has run
    assert r() == "done"
    assert Marker not in creator_base.subscribed_observers
    Maker({})()
    assert len(r.got) == 3
    # unless it is told to stay
    r2 = Receiver({})
    r2.deregister_after_create = False
    assert r2() == "done"
    Maker({})()
    Maker({})()
    assert len(r2.got) == 2
    r2.deregister_to_receive(Marker)
    assert Marker not in creator_base.subscribed_observers


# Origin: plan FT5 (A15): deregistering from one type, from all types
def test_deregister_to_receive():
    c = Sum({})
    c.register_to_receive(int)
    c.register_to_receive(str)
    assert set(creator_base.subscribed_observers) == {int, str}
    c.deregister_to_receive(int)
    assert set(creator_base.subscribed_observers) == {str}
    c.register_to_receive(int)
    c.deregister_to_receive()
    assert len(creator_base.subscribed_observers) == 0
    # not registered: nothing happens
    c.deregister_to_receive(float)


# Origin: plan FT5 (A15): the creators that pass their parameters through
def test_param_pass_thru_and_order():
    r = build(creator.base.ParamPassThru, a=1, b=lambda **kw: 2)
    assert r == {"a": 1, "b": 2}
    assert isinstance(r, creator.base.ConfigDict)
    # "order" lists the parameters, in order, and drops the others
    r = build(creator.base.ParamPassThru, a=1, b=2, c=3, order=["c", "a"])
    assert list(r.keys()) == ["c", "a"]
    # an order that names a missing parameter
    with pytest.raises(KeyError):
        build(creator.base.ParamPassThru, a=1, order=["z"])
    # a block's own "creator" is not a parameter
    r = build(creator.base.ParamPassThru, a=1, creator=creator.base.ParamPassThru)
    assert list(r.keys()) == ["a"]


# Origin: plan FT5 (A15, A16): order must be iterable
def test_param_iterate_creator_order_type():
    with pytest.raises(param.ParamError):
        creator.base.ParamIterateCreator({"order": 5, "a": 1})


# Origin: plan FT5 (A15)
def test_save_to_common():
    c = make(creator.base.SaveToCommon, a=1, b={"creator": Sum, "x": 2})
    r = c.create()
    assert c.common_store == {"a": 1, "b": 12}
    assert r == {"a": 1, "b": 12}


# Origin: plan FT5 (A15)
def test_pick_child():
    r = build(creator.base.PickChild, child="two",
              one={"creator": Sum, "x": 1}, two={"creator": Sum, "x": 2})
    assert r == 12
    with pytest.raises(param.ParamError):
        build(creator.base.PickChild, child=2, two=1)
    with pytest.raises(KeyError):
        build(creator.base.PickChild)


# Origin: plan FT5 (A15, A16): process_config makes the creator of the
# "creator" key, or SaveToCommon of a dict without one
def test_process_config():
    assert process_config({"creator": Sum, "x": 1}) == 11
    r = process_config({"a": 1, "b": {"creator": Sum, "x": 1}})
    assert r == {"a": 1, "b": 11}
    with pytest.raises(TypeError, match="expected to be a dict"):
        process_config([1])
    with pytest.raises(TypeError):
        process_config(Sum)
    # Without the keyword the names that follow the order of the dict
    r = process_config({"a": {"creator": Sum, "x": 1},
                        "b": {"creator": Sum, "x": 2}})
    assert list(r.keys()) == ["a", "b"]
