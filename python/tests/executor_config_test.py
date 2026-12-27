import sys

from test_support import *
from refractor.framework.executor import (load_config_module, find_config_function,
                                 find_strategy_function)
from refractor.framework.executor.config import (NoConfigFoundError,
                                                 MultipleConfigFoundError,
                                                 find_marked_uniq_function)
from refractor.framework.config import (refractor_config, strategy_list,
                                        CONFIG_MARKER, STRATEGY_MARKER)

one_config = """
from refractor.framework.config import refractor_config, strategy_list

@refractor_config
def config(**kwargs):
    return {"kwargs": kwargs}

@strategy_list
def strategy():
    return [{}, {"step": 2}]

def helper():
    return 1
"""


# Origin: plan FT5 (A16): the decorators only set a marker and return the
# function itself
def test_decorators_mark_and_return_the_function():
    def f():
        return 3
    assert refractor_config(f) is f
    assert getattr(f, CONFIG_MARKER) is True
    assert not hasattr(f, STRATEGY_MARKER)

    def g():
        return 4
    assert strategy_list(g) is g
    assert getattr(g, STRATEGY_MARKER) is True
    assert f() == 3 and g() == 4


# Origin: plan FT5 (A16)
def test_load_config_module_from_a_file(tmp_path):
    f = tmp_path / "one_config.py"
    f.write_text(one_config)
    m = load_config_module(str(f))
    func = find_config_function(m)
    assert func.__name__ == "config"
    assert func(a=1) == {"kwargs": {"a": 1}}
    s = find_strategy_function(m)
    assert s() == [{}, {"step": 2}]
    # the module name is made unique for each load and the module is
    # registered under it
    m2 = load_config_module(str(f))
    assert m2.__name__ != m.__name__
    assert sys.modules[m.__name__] is m
    assert m.__name__.startswith("config_")


# Origin: plan FT5 (A16): a relative path is made absolute first
def test_load_config_module_relative_path(tmp_path, monkeypatch):
    (tmp_path / "rel.py").write_text(one_config)
    monkeypatch.chdir(tmp_path)
    m = load_config_module("rel.py")
    assert find_config_function(m).__name__ == "config"


# Origin: plan FT5 (A16): a directory with an __init__.py is loaded as that
# module
def test_load_config_module_from_a_directory(tmp_path):
    d = tmp_path / "cfgdir"
    d.mkdir()
    (d / "__init__.py").write_text(one_config)
    m = load_config_module(str(d))
    assert find_config_function(m).__name__ == "config"


# Origin: plan FT5 (A16): a file that sits in a directory with an
# __init__.py is loaded as part of that package, so it can import
# its neighbors relatively
def test_load_config_module_relative_import_of_a_neighbor(tmp_path):
    d = tmp_path / "pkg"
    d.mkdir()
    (d / "__init__.py").write_text("")
    (d / "base_config.py").write_text("def base():\n    return {'x': 1}\n")
    (d / "top_config.py").write_text(
        "from refractor.framework.config import refractor_config\n"
        "from .base_config import base\n"
        "@refractor_config\n"
        "def config():\n"
        "    return base()\n")
    m = load_config_module(str(d / "top_config.py"))
    assert find_config_function(m)() == {"x": 1}


# Origin: plan FT5 (A16)
def test_find_config_function_errors(tmp_path):
    none = tmp_path / "none.py"
    none.write_text("def config():\n    return 1\n")
    with pytest.raises(NoConfigFoundError, match="No ReFRACtor configuration"):
        find_config_function(load_config_module(str(none)))
    two = tmp_path / "two.py"
    two.write_text(
        "from refractor.framework.config import refractor_config\n"
        "@refractor_config\n"
        "def a():\n    return 1\n"
        "@refractor_config\n"
        "def b():\n    return 2\n")
    with pytest.raises(MultipleConfigFoundError, match="Only one"):
        find_config_function(load_config_module(str(two)))
    # no strategy in a file that has none
    with pytest.raises(NoConfigFoundError):
        find_strategy_function(load_config_module(str(none)))


# Origin: plan FT5 (A16): a marked function that the module only imported
# is not the module's configuration
def test_imported_config_function_is_not_counted(tmp_path):
    base = tmp_path / "pkg2"
    base.mkdir()
    (base / "__init__.py").write_text("")
    (base / "shared.py").write_text(
        "from refractor.framework.config import refractor_config\n"
        "@refractor_config\n"
        "def shared():\n    return 1\n")
    (base / "mine.py").write_text(
        "from refractor.framework.config import refractor_config\n"
        "from .shared import shared\n"
        "@refractor_config\n"
        "def mine():\n    return 2\n")
    f = find_config_function(load_config_module(str(base / "mine.py")))
    assert f.__name__ == "mine"


# Origin: plan FT5 (A16): a configuration can be a class too, and any marker
# works with find_marked_uniq_function
def test_config_class_and_marker(tmp_path):
    f = tmp_path / "cls.py"
    f.write_text(
        "from refractor.framework.config import refractor_config\n"
        "@refractor_config\n"
        "class Config(object):\n"
        "    def __init__(self, **kw):\n        self.kw = kw\n")
    m = load_config_module(str(f))
    c = find_config_function(m)
    assert isinstance(c, type)
    assert c(a=2).kw == {"a": 2}
    with pytest.raises(NoConfigFoundError):
        find_marked_uniq_function(m, "__no_such_marker")


# Origin: plan FT5 (A16): the example configurations are found by the
# same path
def test_example_config_files_load():
    pytest.importorskip("h5py")    # the example configurations read with it
    d = os.path.join(os.path.dirname(__file__), "../../test/unit/config")
    for name in ("lambertian", "coxmunk", "fluorescence"):
        m = load_config_module(os.path.join(d, f"{name}_example_config.py"))
        assert callable(find_config_function(m))
