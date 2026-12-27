import gzip
import os
import subprocess
import sys

from test_support import *
from test_support.crash_support import PREAMBLE, running_under_asan
from refractor.framework import read_shelve, write_shelve, GenericObjectMap

pytestmark = require_serialize


def psigma():
    return rf.PressureSigma([0, 0, 0], [0.3, 0.6, 1.0], 10)


def same(a, b):
    assert a.a == approx(b.a)
    assert a.b == approx(b.b)
    assert a.surface_pressure_value == approx(b.surface_pressure_value)


# Origin: plan FT5 (A17): the xml and binary forms, plain and gzipped
@pytest.mark.parametrize("name", ["p.xml", "p.xml.gz", "p.bin", "p.bin.gz"])
def test_round_trip(tmp_path, name):
    f = str(tmp_path / name)
    write_shelve(f, psigma())
    assert os.path.getsize(f) > 0
    same(read_shelve(f), psigma())
    # the extension decides whether the file is compressed
    with open(f, "rb") as fh:
        magic = fh.read(2)
    assert (magic == b"\x1f\x8b") == name.endswith(".gz")
    # and whether it is text
    if name.endswith(".xml"):
        text = open(f).read()
        assert "<?xml" in text and "PressureSigma" in text


# Origin: plan FT5 (A17): a gzipped xml file is a gzip of what the plain
# one holds
def test_xml_gz_is_the_gzip_of_the_xml(tmp_path):
    write_shelve(str(tmp_path / "p.xml"), psigma())
    write_shelve(str(tmp_path / "p.xml.gz"), psigma())
    plain = open(tmp_path / "p.xml", "rb").read()
    with gzip.open(tmp_path / "p.xml.gz", "rb") as fh:
        assert fh.read() == plain


# Origin: plan FT5 (A17): the binary form is smaller than the xml one
def test_bin_is_smaller_than_xml(tmp_path):
    write_shelve(str(tmp_path / "p.xml"), psigma())
    write_shelve(str(tmp_path / "p.bin"), psigma())
    assert os.path.getsize(tmp_path / "p.bin") < os.path.getsize(
        tmp_path / "p.xml")


# Origin: plan FT5 (A17): a relative name is read from its own directory
# and the working directory is put back, also after an error
def test_read_changes_directory_and_restores_it(tmp_path, monkeypatch):
    d = tmp_path / "sub"
    d.mkdir()
    write_shelve(str(d / "p.bin"), psigma())
    monkeypatch.chdir(tmp_path)
    same(read_shelve("sub/p.bin"), psigma())
    assert os.getcwd() == str(tmp_path)
    with pytest.raises(Exception):
        read_shelve("sub/missing.bin")
    assert os.getcwd() == str(tmp_path)
    with pytest.raises(Exception):
        read_shelve("sub/missing.xml")
    assert os.getcwd() == str(tmp_path)
    # a file in the working directory
    write_shelve("q.xml.gz", psigma())
    same(read_shelve("q.xml.gz"), psigma())


# Origin: plan FT5 (A17): the python code of "extra_python_init.py" in the
# directory of an xml or bin file is run before the file is read, in the
# file's directory (for modules a class in the file needs)
@pytest.mark.parametrize("name", ["p.xml", "p.bin", "p.bin.gz"])
def test_extra_python_init(tmp_path, name, monkeypatch):
    write_shelve(str(tmp_path / name), psigma())
    (tmp_path / "extra_python_init.py").write_text(
        "import os\n"
        "os.environ['FT5_EXTRA_INIT_CWD'] = os.getcwd()\n")
    monkeypatch.delenv("FT5_EXTRA_INIT_CWD", raising=False)
    # Only if it is asked for (plan F1 step 14, DR36)
    read_shelve(str(tmp_path / name))
    assert "FT5_EXTRA_INIT_CWD" not in os.environ
    read_shelve(str(tmp_path / name), run_init=True)
    assert os.environ["FT5_EXTRA_INIT_CWD"] == os.path.realpath(tmp_path)


# Origin: plan FT5 (A17): no extra init file, nothing run
def test_no_extra_python_init(tmp_path, monkeypatch):
    write_shelve(str(tmp_path / "p.bin"), psigma())
    monkeypatch.delenv("FT5_EXTRA_INIT_CWD", raising=False)
    read_shelve(str(tmp_path / "p.bin"), run_init=True)
    assert "FT5_EXTRA_INIT_CWD" not in os.environ


# Origin: plan FT5 (A17): a mapping of objects, and an object that
# holds others
def test_generic_object_map_all_forms(tmp_path, sample_aerosol):
    m = GenericObjectMap()
    m["p"] = sample_aerosol.pressure
    m["a"] = sample_aerosol
    for name in ("m.xml", "m.bin", "m.bin.gz"):
        write_shelve(str(tmp_path / name), m)
        m2 = read_shelve(str(tmp_path / name))
        assert m2.a.pressure.surface_pressure == approx(
            m2.p.surface_pressure)
        assert m2.p.surface_pressure.value == approx(
            sample_aerosol.pressure.surface_pressure.value)
        # the pressure is shared between the two as it was
        m2.p.surface_pressure = rf.AutoDerivativeDouble(100)
        assert m2.a.pressure.surface_pressure.value == approx(100)


# Origin: plan FT5 (A17): an object that was read has the same behavior
def test_forward_model_round_trip(tmp_path, sample_forward_model):
    write_shelve(str(tmp_path / "fm.bin.gz"), sample_forward_model)
    fm = read_shelve(str(tmp_path / "fm.bin.gz"))
    assert isinstance(fm, rf.StandardForwardModel)
    assert fm.num_channels == sample_forward_model.num_channels
    assert len(list(fm.subobject())) == len(
        list(sample_forward_model.subobject()))


# Origin: plan FT5 (A17): the framework's own fixtures are read with the
# same function
def test_read_a_fixture():
    f = os.path.join(unit_test_data, "in/configuration_fixture/"
                     "lambertian_example_config.bin.gz")
    objs = read_shelve(f)
    assert isinstance(objs.forward_model, rf.ForwardModel)


# ---------------------------------------------------------------------------
# Failure paths (plan FT7): files that can't be opened or written, truncated
# and corrupt archives, names that are not shelve names.

FIXTURE = serialized_test_data_dir + "lambertian_example_config.bin.gz"


# Origin: plan FT7: reading a file that isn't there is an exception for every
# format
@pytest.mark.parametrize("name,exc", [("nofile.xml", RuntimeError),
                                      ("nofile.bin", RuntimeError),
                                      ("nofile.bin.gz", RuntimeError),
                                      ("nofile.xml.gz", RuntimeError),
                                      ("nodir/nofile.xml", FileNotFoundError),
                                      ("nofile.db:key", KeyError)])
def test_read_missing_file(tmp_path, name, exc):
    with pytest.raises(exc):
        read_shelve(str(tmp_path / name))


# Origin: plan FT7: a key that isn't in the shelf is a KeyError naming it
def test_read_missing_key(tmp_path):
    write_shelve(str(tmp_path / "a.db") + ":k", 1)
    with pytest.raises(KeyError, match="k2"):
        read_shelve(str(tmp_path / "a.db") + ":k2")


# Origin: plan FT7: an empty file, a file that is not gzip, a file of the
# wrong format: all are exceptions
@pytest.mark.parametrize("name", ["e.bin", "e.xml", "e.bin.gz", "e.xml.gz"])
def test_read_empty_file(tmp_path, name):
    (tmp_path / name).write_bytes(b"")
    with pytest.raises(RuntimeError):
        read_shelve(str(tmp_path / name))


# Origin: plan FT7
@pytest.mark.parametrize("name,content", [("g.bin.gz", b"this is not gzip at all" * 10),
                                          ("g.xml.gz", b"this is not gzip at all" * 10),
                                          ("g.xml", b"hello world"),
                                          ("g.bin", b"hello world" * 10)])
def test_read_corrupt_file(tmp_path, name, content):
    # A garbage .bin makes Boost ask for a string of an absurd length (bug
    # 94): std::bad_alloc normally, but under AddressSanitizer the throwing
    # operator new reports out-of-memory and ends the process.
    if name == "g.bin" and running_under_asan():
        pytest.skip("under AddressSanitizer an impossible allocation ends the "
                    "process instead of throwing std::bad_alloc (bug 94)")
    (tmp_path / name).write_bytes(content)
    with pytest.raises(RuntimeError):
        read_shelve(str(tmp_path / name))


# Origin: the review of maintain_1.12 (V1), bug 223: a file that isn't there
# was reported as "input stream error (the file isn't an archive ...)"
@pytest.mark.parametrize("name", ["nofile.xml", "nofile.bin", "nofile.xml.gz", "nofile.bin.gz"])
def test_read_missing_file_message(tmp_path, name):
    f = str(tmp_path / name)
    for read in (rf.serialize_read_generic, rf.serialize_read_binary_generic):
        with pytest.raises(RuntimeError) as e:
            read(f)
        assert f"Trouble opening file {f} for reading: No such file or directory" in str(e.value)
        assert "damaged" not in str(e.value)


# Origin: the review of maintain_1.12 (V3), bug 224: the LIDORT and VLIDORT
# master classes are written and read through a temporary Fortran file. It
# was made in the current directory (for a read, the archive's), and when
# that isn't writable the Fortran open ended the process. In a process of
# its own for that.
_READ_ONLY_DIR_SCRIPT = """
import os
import pickle
import sys
d = sys.argv[1]
drv = (rf.LidortRtDriver(4, 6, False, 1, np.array([30.0]), False),
       rf.VLidortRtDriver(4, 6, False, 1, np.array([30.0]), False, 1))[int(sys.argv[2])]
os.chdir(d)
os.chmod(d, 0o700)
rf.serialize_write_binary(d + "/a.bin", drv)
os.chmod(d, 0o500)
assert type(pickle.loads(pickle.dumps(drv))) is type(drv)
assert type(rf.serialize_read_binary_generic(d + "/a.bin")) is type(drv)
assert os.listdir(d) == ["a.bin"]
print("done")
"""


@pytest.mark.skipif(os.geteuid() == 0, reason="root ignores directory permissions")
@pytest.mark.parametrize("which", [0, 1], ids=["lidort", "vlidort"])
def test_rt_masters_with_read_only_directory(tmp_path, which):
    d = tmp_path / "ro"
    d.mkdir()
    try:
        r = subprocess.run([sys.executable, "-c", PREAMBLE + _READ_ONLY_DIR_SCRIPT, str(d), str(which)],
                           capture_output=True, text=True, timeout=300, check=False)
    finally:
        d.chmod(0o700)
    assert r.returncode == 0, r.stdout + r.stderr[-2000:]
    assert "done" in r.stdout


# Origin: plan FT7, bug 94: a corrupt xml file that is there was reported
# as "input stream error-No such file or directory" (the text of a stale
# errno), a garbage .bin as "std::bad_alloc": neither named the file
# Origin of h.bin: the review of maintain_1.12 (V12), bug 227: a length that
# std::string refuses is a std::length_error, "basic_string::_M_replace_aux"
@pytest.mark.parametrize("name,content", [("g.xml", b"hello world"),
                                          ("g.bin", b"hello world" * 10),
                                          ("h.bin", b"\xff" * 100)])
def test_read_corrupt_file_message(tmp_path, name, content):
    if name == "g.bin" and running_under_asan():
        pytest.skip("under AddressSanitizer an impossible allocation ends the "
                    "process instead of throwing std::bad_alloc")
    f = tmp_path / name
    f.write_bytes(content)
    with pytest.raises(RuntimeError) as e:
        read_shelve(str(f))
    assert "No such file" not in str(e.value)
    assert f"Trouble reading file {name}" in str(e.value)
    assert "damaged or incomplete" in str(e.value)


# Origin: plan FT7: a copy of the fixture archive cut short. Cut anywhere
# before the last bytes (the gzip trailer) it is an exception, and the
# truncated binary form too
@pytest.mark.parametrize("fraction", [0.0001, 0.3, 0.9])
def test_truncated_bin_gz(tmp_path, fraction):
    data = open(FIXTURE, "rb").read()
    f = tmp_path / "l.bin.gz"
    f.write_bytes(data[:max(10, int(len(data) * fraction))])
    with pytest.raises(RuntimeError, match="gzip"):
        read_shelve(str(f))


# Origin: plan FT7: the same archive unzipped and cut
@pytest.mark.parametrize("fraction", [0.01, 0.5, 0.9])
def test_truncated_bin(tmp_path, fraction):
    data = gzip.open(FIXTURE).read()
    f = tmp_path / "l.bin"
    f.write_bytes(data[:int(len(data) * fraction)])
    with pytest.raises(RuntimeError):
        read_shelve(str(f))


# Origin: plan FT7: xml, plain and gzipped, cut in half
@pytest.mark.parametrize("name", ["p.xml", "p.xml.gz", "p.bin"])
def test_truncated_small_archives(tmp_path, name):
    write_shelve(str(tmp_path / name), psigma())
    data = open(tmp_path / name, "rb").read()
    (tmp_path / ("cut_" + name)).write_bytes(data[:len(data) // 2])
    with pytest.raises(RuntimeError):
        read_shelve(str(tmp_path / ("cut_" + name)))


# Origin: plan FT7: an archive that names a class that isn't registered
def test_unregistered_class(tmp_path):
    write_shelve(str(tmp_path / "p.xml"), psigma())
    text = open(tmp_path / "p.xml").read().replace("PressureSigma", "NoSuchThing")
    (tmp_path / "q.xml").write_text(text)
    with pytest.raises(RuntimeError, match="unregistered class"):
        read_shelve(str(tmp_path / "q.xml"))


# Origin: plan FT7, bug 93: write_shelve to a directory that isn't
# there, can't be written or is a directory returned without an error and
# wrote nothing (the file opened for the archive was never checked)
@pytest.mark.parametrize("name", ["nodir/p.xml", "nodir/p.bin", "nodir/p.bin.gz", "nodir/p.xml.gz"])
def test_write_to_missing_directory_is_an_error(tmp_path, name):
    f = str(tmp_path / name)
    with pytest.raises(RuntimeError) as e:
        write_shelve(f, psigma())
    assert f"Trouble opening file {f} for writing: No such file or directory" in str(e.value)
    assert not (tmp_path / "nodir").exists()


# Origin: plan FT7, bug 93: the same for a directory without
# permission and for a directory in the place of the file
@pytest.mark.skipif(os.geteuid() == 0, reason="root ignores directory permissions")
def test_write_to_unwritable_directory_is_an_error(tmp_path):
    d = tmp_path / "ro"
    d.mkdir()
    d.chmod(0o500)
    try:
        with pytest.raises(RuntimeError, match="Trouble opening file .* for writing: Permission denied"):
            write_shelve(str(d / "p.xml"), psigma())
    finally:
        d.chmod(0o700)


# Origin: plan FT7, bug 93
def test_write_over_a_directory_is_an_error(tmp_path):
    (tmp_path / "d.xml").mkdir()
    with pytest.raises(RuntimeError, match="Trouble opening file .* for writing: Is a directory"):
        write_shelve(str(tmp_path / "d.xml"), psigma())


# Origin: F0 step 9, bug 93: a write that fails (here /dev/full, which takes
# the open and fails every write with "No space left on device") raises an
# error naming the file. A small archive is written only when the file is
# closed, and "succeeded"; a large .gz one hung at 100% CPU (the gzip filter
# retried the write forever), so each case runs in its own process with a
# timeout. The name is a symlink to /dev/full, so it can end in ".gz".
_FULL_DISK_SCRIPT = """
import sys
fname, size, fmt = sys.argv[1], sys.argv[2], sys.argv[3]
if size == "small":
    obj = rf.PressureSigma([0, 0, 0], [0.3, 0.6, 1.0], 10)
else:
    obj = rf.GenericObjectMap()
    for i in range(5000 if size == "large" else 300):
        obj[f"a{i}"] = rf.PressureSigma([0, 0, 0], [0.3, 0.6, 1.0], i)
write = rf.serialize_write if fmt == "xml" else rf.serialize_write_binary
try:
    write(fname, obj)
except RuntimeError as e:
    print("RuntimeError:", e)
    sys.exit(3)
sys.exit(0)
"""


@pytest.mark.skipif(not os.path.exists("/dev/full"), reason="needs /dev/full")
# Origin of "medium": the review of maintain_1.12 (V11), bug 227: a .gz of a
# few hundred objects failed while the filters were closed, without the name.
@pytest.mark.parametrize("size", ["small", "medium", "large"])
@pytest.mark.parametrize("fmt", ["xml", "bin"])
@pytest.mark.parametrize("ext", ["", ".gz"])
def test_write_full_disk_is_an_error(tmp_path, size, fmt, ext):
    fname = tmp_path / f"full.{fmt}{ext}"
    fname.symlink_to("/dev/full")
    try:
        r = subprocess.run([sys.executable, "-c", PREAMBLE + _FULL_DISK_SCRIPT,
                            str(fname), size, fmt],
                           capture_output=True, text=True, timeout=300, check=False)
    except subprocess.TimeoutExpired:
        pytest.fail("the write hung")
    assert r.returncode == 3, r.stdout + r.stderr[-2000:]
    assert f"Trouble writing file {fname}: No space left on device" in r.stdout


# Origin: plan FT7: a shelf (sqlite) file in a directory without permission
# is an exception. (SQLiteShelf.__del__ then calls close() on an object whose
# constructor failed: "no attribute _database", ignored by Python and shown by
# pytest as a warning, bug 104, swig_shelve.py:249)
@pytest.mark.filterwarnings("ignore::pytest.PytestUnraisableExceptionWarning")
@pytest.mark.skipif(os.geteuid() == 0, reason="root ignores directory permissions")
def test_write_shelf_to_unwritable_directory(tmp_path):
    import sqlite3
    d = tmp_path / "ro"
    d.mkdir()
    d.chmod(0o500)
    try:
        with pytest.raises(sqlite3.OperationalError):
            write_shelve(str(d / "p.db") + ":k", 1)
    finally:
        d.chmod(0o700)


# Origin: plan FT7: something that isn't a GenericObject can't go to xml or
# bin: the typemap refuses it; None is written and read back as None
def test_write_unserializable_and_none(tmp_path):
    with pytest.raises(TypeError):
        write_shelve(str(tmp_path / "n.xml"), 5)
    write_shelve(str(tmp_path / "n.xml"), None)
    assert read_shelve(str(tmp_path / "n.xml")) is None


# Origin: plan FT7, bug 95: names that aren't shelve names failed with
# the wrong kind of error or a message about something else:
# write_shelve("p") (no extension, no ":key") was "not enough values to
# unpack", read_shelve(None) an AttributeError on split, read_shelve("dir/")
# an IndexError
@pytest.mark.parametrize("call", ["write_noext", "read_none", "read_dir", "write_none"])
def test_bad_shelve_names(tmp_path, call):
    with pytest.raises(TypeError if call.endswith("none") else ValueError) as e:
        if call == "write_noext":
            write_shelve(str(tmp_path / "p"), psigma())
        elif call == "read_none":
            read_shelve(None)
        elif call == "write_none":
            write_shelve(None, psigma())
        else:
            read_shelve(str(tmp_path) + "/")
    if call.endswith("none"):
        assert "shelve name must be a str" in str(e.value)
    else:
        assert "is not a shelve name" in str(e.value)
    assert not (tmp_path / "p").exists()


# Origin: F0 step 9, bug 95: a pathlib.Path is a shelve name too
def test_path_shelve_names(tmp_path):
    write_shelve(tmp_path / "p.xml", psigma())
    same(read_shelve(tmp_path / "p.xml"), psigma())
