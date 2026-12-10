# The Python side of LuaCallbackWrap (lib/Lua/lua_callback.i), which wraps a
# Python callable for Lua. Only a Lua build compiles that module, so this
# runs the %pythoncode block on its own, with stand-ins for the wrapped
# classes, and checks it calls the function with as many arguments as it
# takes (lua_test.py::test_callback is the test through Lua).

import inspect
import re
from pathlib import Path

import pytest

SRC = Path(__file__).resolve().parents[2] / "lib" / "Lua" / "lua_callback.i"


class _LuaCallback:
    def __init__(self, ls):
        pass


class _Obj:
    def __init__(self, v):
        self.v = v

    def cast_type(self):
        return self.v


class _LuabindObject:
    def __init__(self, ls, v):
        self.v = v

    @staticmethod
    def nil(ls):
        return _LuabindObject(ls, None)


def _wrap_class():
    text = SRC.read_text()
    code = re.search(r"%pythoncode %\{\n(.*?)%\}", text, re.DOTALL).group(1)
    # luabind_object.i, which includes this file, imports inspect
    ns = {"LuaCallback": _LuaCallback, "LuabindObject": _LuabindObject, "inspect": inspect}
    exec(compile(code, str(SRC), "exec"), ns)  # noqa: S102 (the code under test)
    return ns["LuaCallbackWrap"]


class _Ret:
    """A return value the wrapper passes on as it is"""

    def __init__(self, v):
        self.v = v


# A callable of 0 to 10 arguments (a function, a method) gets its own
# arguments. inspect.getargspec, which the wrapper used, is gone since
# Python 3.11, so every Lua callback failed.
# Origin: F0 step 9, bug 175
@pytest.mark.parametrize("n", range(11))
def test_lua_callback_wrap_calls_with_its_arguments(n):
    w = _wrap_class()
    names = ", ".join(f"a{i}" for i in range(n))
    ns = {"R": _Ret}
    exec(f"def f({names}):\n    return R([{names}])\n"  # noqa: S102 (the code under test)
         f"class C:\n    def m(self{', ' if n else ''}{names}):\n        return R([{names}])\n", ns)
    args = [_Obj(i + 1) for i in range(10)]
    for f in (ns["f"], ns["C"]().m):
        r = w(None, f).call(*args)
        assert r.v.v == list(range(1, n + 1))


# Origin: F0 step 9, bug 175
def test_lua_callback_wrap_refuses_more_than_10_arguments():
    w = _wrap_class()
    ns = {}
    exec("def f(" + ", ".join(f"a{i}" for i in range(11)) + "):\n    pass\n", ns)  # noqa: S102 (the code under test)
    with pytest.raises(ValueError, match="10"):
        w(None, ns["f"])
