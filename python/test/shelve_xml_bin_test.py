# write_shelve and read_shelve with .xml and .bin files: errors and names.
import os
import subprocess
import sys

import numpy as np
import pytest
from refractor.framework import read_shelve, write_shelve
from test_support import *
from test_support.crash_support import PREAMBLE


def psigma():
    return rf.PressureSigma([0, 0, 0], [0.3, 0.6, 1.0], 10)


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
                           capture_output=True, text=True, timeout=60, check=False)
    except subprocess.TimeoutExpired:
        pytest.fail("the write hung")
    assert r.returncode == 3, r.stdout + r.stderr[-2000:]
    assert f"Trouble writing file {fname}: No space left on device" in r.stdout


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
    f = tmp_path / name
    f.write_bytes(content)
    with pytest.raises(RuntimeError) as e:
        read_shelve(str(f))
    assert "No such file" not in str(e.value)
    assert f"Trouble reading file {name}" in str(e.value)
    assert "damaged or incomplete" in str(e.value)


def same(a, b):
    assert a.a == approx(b.a)
    assert a.b == approx(b.b)
    assert a.surface_pressure_value == approx(b.surface_pressure_value)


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
