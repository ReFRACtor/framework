import base64
import gzip
import os
import platform
from pathlib import Path
import re
import sys
import time
from test_support import *
import pickle
from refractor.framework import *

def test_sqlite_shelf(isolated_dir):
    d = SQLiteShelf("sqlite_shelf.db")
    d["value1"] = 1
    time.sleep(0.1)
    d["value2"] = [1, 2, 3, "blah"]
    d["value3"] = 3
    d["value3"] = 4
    d["value4"] = 5
    del d["value4"]
    d.close()
    d = SQLiteShelf("sqlite_shelf.db", "r")
    assert d["value1"] == 1
    assert d["value2"] == [1, 2, 3, "blah"]
    assert d["value3"] == 4
    with pytest.raises(KeyError) as e_info:
        d["value4"]
    with pytest.raises(RuntimeError) as e_info:
        d["value4"] = 1
    # This should be close to 0.1 seconds. But don't depend on that for
    # a test, instead just say we are ordered
    #print d.update_time_unix("value2") - d.update_time_unix("value1")
    assert d.update_time_julian("value2") > d.update_time_julian("value1")
    assert shelve_time_after("sqlite_shelf.db:value2",
                             "sqlite_shelf.db:value1")
    time.sleep(0.1)
    d.close()
    d = SQLiteShelf("sqlite_shelf.db", "r+")
    d.touch("value1")
    d.close()
    d = SQLiteShelf("sqlite_shelf.db", "r")
    assert d.update_time_julian("value1") > d.update_time_julian("value2")

def test_read_write_shelf(isolated_dir):
    write_shelve("sqlite_shelf.db:value1", 1)
    write_shelve("sqlite_shelf.db:value1", 3)
    write_shelve("sqlite_shelf.db:value2", [1, 2, 3, "blah"])
    assert read_shelve("sqlite_shelf.db:value1") == 3
    assert read_shelve("sqlite_shelf.db:value2") == [1, 2, 3, "blah"]

@require_serialize    
def test_read_write_xml(isolated_dir):
    psigma = rf.PressureSigma([0,0,0],[0.3,0.6,1.0], 10)
    write_shelve("sqlite_shelf_test.xml", psigma)
    psigma2 = read_shelve("sqlite_shelf_test.xml")
    assert psigma.a == approx(psigma2.a)
    assert psigma.b == approx(psigma2.b)

@require_serialize
def test_all_formats(isolated_dir):
    psigma = rf.PressureSigma([0,0,0],[0.3,0.6,1.0], 10)
    write_shelve("psigma.xml", psigma)
    write_shelve("psigma.bin", psigma)
    # Only used in this test, so skip if we don't have the library available
    if(have_jsonpickle):        
        write_shelve("psigma.json", psigma)
    write_shelve("data.db:psigma", psigma)
    pickle.dump(psigma, open( "psigma.pkl", "wb" ))

    psigma1 = read_shelve("psigma.xml")
    psigma2 = read_shelve("psigma.bin")
    if(have_jsonpickle):        
        psigma3 = read_shelve("psigma.json")
    psigma4 = read_shelve("data.db:psigma")
    psigma5 = pickle.load(open("psigma.pkl", "rb"))
    assert psigma.a == approx(psigma1.a)
    assert psigma.b == approx(psigma1.b)
    if(have_jsonpickle):        
        assert psigma.a == approx(psigma3.a)
        assert psigma.b == approx(psigma3.b)
    assert psigma.a == approx(psigma4.a)
    assert psigma.b == approx(psigma4.b)
    assert psigma.a == approx(psigma5.a)
    assert psigma.b == approx(psigma5.b)

@require_serialize
def test_generic_object_map(isolated_dir, sample_aerosol):
    a = sample_aerosol
    p = a.pressure
    write_shelve("a.xml", a)
    write_shelve("p.xml", p)
    a2 = read_shelve("a.xml")
    p2 = read_shelve("p.xml")
    assert a2.pressure.surface_pressure == approx(p2.surface_pressure)
    # Updating p2 won't change pressure in a2
    p2.surface_pressure = AutoDerivativeDouble(100)
    assert p2.surface_pressure.value == approx(100)
    assert a2.pressure.surface_pressure != approx(p2.surface_pressure)
    # Repeat, using GenericObjectMap
    m = GenericObjectMap()
    m["a"] = a
    m["p"] = p
    write_shelve("m.xml", m)
    m3 = read_shelve("m.xml")
    a3 = m3.a
    p3 = m3.p
    assert a3.pressure.surface_pressure == approx(p3.surface_pressure)
    # Updating p3 will change pressure in a3
    p3.surface_pressure = AutoDerivativeDouble(100)
    assert p3.surface_pressure.value == approx(100)
    assert a3.pressure.surface_pressure == approx(p3.surface_pressure)


# Origin: F0 step 9, bug 182: a .json shelf keeps dictionary keys that
# aren't strings (they came back as strings), and is still json text.
def test_json_shelve_non_string_keys(isolated_dir):
    if not have_jsonpickle:
        pytest.skip("jsonpickle isn't installed")
    val = {"a": [1, 2], 3: "int key", (1, 2): "tuple key", 2.5: "float key"}
    write_shelve("t.json", val)
    assert read_shelve("t.json") == val
    with open("t.json") as fh:
        assert '"a": [' in fh.read()
    # A shelf written before (keys stored as plain strings) still reads
    with open("old.json", "w") as fh:
        fh.write('{"3": "int key", "a": [1, 2]}')
    assert read_shelve("old.json") == {"3": "int key", "a": [1, 2]}



# Origin: plan FT9 step 5. The "extra_python_init.py" file next to a .xml,
# .bin or .json file is run before the file is read, from that directory
# (read_shelve changes to it for the read and back afterwards).
@require_serialize
@pytest.mark.parametrize("ext", ["xml", "bin", "json"])
def test_read_shelve_runs_extra_python_init(isolated_dir, ext):
    if ext == "json" and not have_jsonpickle:
        pytest.skip("jsonpickle isn't installed")
    import os
    psigma = rf.PressureSigma([0, 0, 0], [0.3, 0.6, 1.0], 10)
    os.mkdir("sub")
    write_shelve("sub/psigma." + ext, psigma)
    with open("sub/extra_python_init.py", "w") as f:
        f.write("open('init_ran.txt', 'a').write('x')\n")
    cwd = os.getcwd()
    p2 = read_shelve("sub/psigma." + ext, run_init=True)
    assert os.getcwd() == cwd
    assert open("sub/init_ran.txt").read() == "x"
    # Once in a process, until the file changes
    read_shelve("sub/psigma." + ext, run_init=True)
    ran = Path("sub/init_ran.txt")
    assert ran.read_text() == "x"
    # Its functions see its other names (they didn't: it ran inside read_shelve)
    with open("sub/extra_python_init.py", "w") as f:
        f.write("import os\ndef f(): return os.getcwd()\nopen('init_ran.txt', 'w').write(f())\n")
    read_shelve("sub/psigma." + ext, run_init=True)
    assert ran.read_text() == os.path.realpath("sub")
    assert p2.b == approx(psigma.b)


# Origin: plan FT9 step 5. A sqlite shelf can hold the code to run first
# under the key _extra_python_init; the update time of a key comes back as
# text, and as unix time.
def test_read_shelve_runs_extra_python_init_key(isolated_dir):
    import os
    write_shelve("data.db:_extra_python_init",
                 "open('init_ran.txt', 'a').write('y')\n")
    write_shelve("data.db:value", [1, 2])
    assert read_shelve("data.db:value") == [1, 2]
    assert not os.path.exists("init_ran.txt")
    assert read_shelve("data.db:value", run_init=True) == [1, 2]
    assert open("init_ran.txt").read() == "y"
    d = SQLiteShelf("data.db", "r")
    assert sorted(d.keys()) == ["_extra_python_init", "value"]
    assert re.match(r"\d{4}-\d\d-\d\d \d\d:\d\d:\d\d\.\d{3}$",
                    d.update_time("value"))
    assert abs(d.update_time_unix("value") - time.time()) < 3600 * 24 * 1.01
    with pytest.raises(KeyError):
        d.update_time("missing")
    with pytest.raises(KeyError):
        d.update_time_julian("missing")
    d.close()


# Origin: plan FT9 step 5. shelve_time_after against files, keys, and one
# that doesn't exist yet.
def test_shelve_time_after_files_and_keys(isolated_dir):
    import os
    write_shelve("data.db:old", 1)
    time.sleep(0.05)
    with open("plain.txt", "w") as f:
        f.write("x")
    time.sleep(0.05)
    write_shelve("data.db:new", 2)
    assert not shelve_time_after("missing.txt", "plain.txt")
    assert not shelve_time_after("data.db:missing", "plain.txt")
    assert shelve_time_after("plain.txt", "data.db:old")
    assert not shelve_time_after("plain.txt", "data.db:new")
    assert shelve_time_after("data.db:new", "plain.txt")
    assert not shelve_time_after("data.db:old", "plain.txt")
    assert shelve_time_after("data.db:new", "data.db:old")
    os.utime("plain.txt", (1.0, 1.0))
    assert shelve_time_after("data.db:old", "plain.txt")


# Origin: plan F0 step 9a (bug 95, the maintainer's ruling 2026-12-10):
# read_shelve and write_shelve take a path, but shelve_time_after raised a
# TypeError for one (it looked for ":" in it).
def test_shelve_time_after_paths(isolated_dir):
    from pathlib import Path
    write_shelve("data.db:old", 1)
    time.sleep(0.05)
    with open("plain.txt", "w") as f:
        f.write("x")
    assert shelve_time_after(Path("plain.txt"), Path("data.db:old"))
    assert not shelve_time_after(Path("data.db:old"), Path("plain.txt"))
    assert not shelve_time_after(Path("missing.txt"), Path("plain.txt"))
    time.sleep(0.05)
    write_shelve(Path("data.db:new"), 2)
    assert shelve_time_after(Path("data.db:new"), Path("data.db:old"))
    assert shelve_time_after(Path("data.db:new"), "plain.txt")


# The golden shelves (test/unit/data/expected/golden_archive/python, written
# by test/unit/serialization/write_golden_shelves.py; the C++ side of the
# golden archives is lib/Implementation/golden_archive.h): a shelf written
# now is the committed one byte for byte (on Linux x86_64 only, where they
# are written: the archives are binary), and a committed one read and
# written again gives the same bytes. A .gz file is compared uncompressed, and
# the version of Boost's archive library in an archive's header is left out.
# A difference isn't an error by itself (nothing has to stay loadable), but
# look at why; regenerate the files in the same commit if the change is
# intended.
golden_shelve_dir = unit_test_data + "expected/golden_archive/python/"
golden_shelve_names = ["director_example_user.bin.gz", "pressure_sigma.json"]
# The shelves holding a pickle of a Python object, whose bytes depend on the
# Python version (the director shelf differs between 3.13 and 3.14): compared
# byte for byte only under the version they were written with, recorded in
# PYTHON_VERSION. test_golden_shelve_director_values reads them under any.
golden_shelve_python_dependent = ["director_example_user.bin.gz"]


def _golden_shelve(name):
    f = golden_shelve_dir + name
    if not os.path.exists(f):
        pytest.fail(f"{f} is missing: run "
                    "test/unit/serialization/write_golden_shelves.py")
    if name.endswith(".json") and not have_jsonpickle:
        pytest.skip("jsonpickle isn't installed")
    return f


def _skip_unless_reference_python(name):
    if name not in golden_shelve_python_dependent:
        return
    with open(golden_shelve_dir + "PYTHON_VERSION") as fh:
        ref = fh.read().strip()
    now = f"{sys.version_info.major}.{sys.version_info.minor}"
    if now != ref:
        pytest.skip(f"{name} holds a pickle, compared byte for byte only "
                    f"under python {ref} (this is {now})")


def _content(f):
    with open(f, "rb") as fh:
        d = fh.read()
    d = gzip.decompress(d) if f.endswith(".gz") else d
    if f.endswith(".json"):
        # jsonpickle holds bytes as base64 text
        d = re.sub(rb'("py/b64": ")([^"]*)', lambda m: m[1] + repr(
            _without_archive_version(base64.b64decode(m[2]))).encode(), d)
    return _without_archive_version(d)


def _without_archive_version(d):
    """Binary archives with the version of Boost's archive library blanked out in
    their headers (an archive can be inside a pickle in another one): a new Boost
    release may raise it. The C++ tests' is lib/Support/archive_test_support.h."""
    return re.sub(rb"(\x16\0{7}serialization::archive)..", rb"\1**", d, flags=re.DOTALL)


# Origin: plan F3, 2026-12-31
@pytest.mark.parametrize("ext", ["bin", "json"])
def test_golden_shelve_ignores_only_archive_version(isolated_dir, ext):
    def content(version, data):
        d = b"\x16" + bytes(7) + b"serialization::archive" + bytes([version, 0]) + data
        if ext == "json":
            d = b'{"py/b64": "' + base64.b64encode(d) + b'"}'
        Path("a." + ext).write_bytes(d)
        return _content("a." + ext)
    assert content(20, b"a") == content(21, b"a")
    assert content(10, b"a") == content(21, b"a")
    assert content(20, b"a") != content(20, b"b")


# Origin: plan F0 step 6
@require_serialize
@pytest.mark.skipif(not (sys.platform.startswith("linux") and
                         platform.machine() == "x86_64"),
                    reason="binary golden shelves are compared on Linux "
                    "x86_64 only")
@pytest.mark.parametrize("name", golden_shelve_names)
def test_golden_shelve_fresh_write(isolated_dir, name):
    from test_support.golden_director import golden_shelve_objects
    f = _golden_shelve(name)
    _skip_unless_reference_python(name)
    write_shelve(name, golden_shelve_objects()[name])
    assert _content(name) == _content(f)


# Origin: plan F0 step 6
@require_serialize
@pytest.mark.parametrize("name", golden_shelve_names)
def test_golden_shelve_rewrite_identical(isolated_dir, name):
    f = _golden_shelve(name)
    _skip_unless_reference_python(name)
    write_shelve(name, read_shelve(f))
    assert _content(name) == _content(f)


# Origin: plan F0 step 6. The Python subclass objects come back as
# themselves, with their Python state.
@require_serialize
def test_golden_shelve_director_values():
    from test_support.golden_director import GoldenDirectorExample
    u = read_shelve(_golden_shelve("director_example_user.bin.gz"))
    assert isinstance(u.value(), GoldenDirectorExample)
    assert u.apply_func(10) == 5 + 10 + 2 * 6
    assert u.apply_func(10, 0) == 5 + 10
    assert u.apply_func(10, 1) == 10 + 10 + 2 * 7
