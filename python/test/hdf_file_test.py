# Files that can't be opened or written, and bad names and datasets, through
# HdfFile.

import os
import shutil

import pytest
import refractor.framework as rf

from test_support import *

L1B = unit_test_data + "in/common/l1b_example_data.h5"

# a permission test means nothing for root, who can write anywhere
not_root = pytest.mark.skipif(os.geteuid() == 0, reason="root ignores directory permissions")


# Origin: plan FT7: a file that isn't there, isn't HDF5, or is a directory
def test_open_missing_file(tmp_path):
    with pytest.raises(RuntimeError, match="H5Fopen failed") as e:
        rf.HdfFile(str(tmp_path / "missing.h5"))
    assert "missing.h5" in str(e.value)


# Origin: plan FT7
def test_open_text_file_and_directory_and_empty_file(tmp_path):
    (tmp_path / "x.txt").write_text("hello")
    (tmp_path / "zero.h5").write_bytes(b"")
    for name in ("x.txt", "zero.h5", ""):
        with pytest.raises(RuntimeError, match="H5Fopen failed"):
            rf.HdfFile(str(tmp_path / name))


# Origin: plan FT7: a truncated HDF5 file is refused when opened
@pytest.mark.parametrize("keep", [100, None])
def test_open_truncated_file(tmp_path, keep):
    data = open(L1B, "rb").read()
    f = tmp_path / "tr.h5"
    f.write_bytes(data[:100] if keep else data[:len(data) // 2])
    with pytest.raises(RuntimeError, match="H5Fopen failed"):
        rf.HdfFile(str(f))


# Origin: plan FT7, bug 92: HdfFile("") says "basic_string:
# construction from null is not valid" (std::string made from a null
# pointer) instead of saying the name is empty or can't be opened
@pytest.mark.xfail(strict=True, reason="bug 92: HdfFile('') raises a message about a null string, not about the file name")
def test_open_empty_name_message():
    with pytest.raises(RuntimeError) as e:
        rf.HdfFile("")
    assert "null" not in str(e.value)


# Origin: plan FT7
def test_open_wrong_argument_types():
    with pytest.raises(TypeError):
        rf.HdfFile(None)
    with pytest.raises(TypeError):
        rf.HdfFile(5)


# Origin: plan FT7: a dataset that isn't in the file is named in the message
def test_read_missing_dataset():
    h = rf.HdfFile(L1B)
    with pytest.raises(RuntimeError, match="While reading field /nope"):
        h.read_double_1d("/nope")
    assert not h.has_object("/nope")


# Origin: plan FT7: create in a directory that isn't there, or can't be
# written, or over a directory; read-write of a file that isn't there
def test_create_in_missing_directory_or_over_a_directory(tmp_path):
    with pytest.raises(RuntimeError, match="H5Fcreate failed"):
        rf.HdfFile(str(tmp_path / "nodir" / "x.h5"), rf.HdfFile.CREATE)
    with pytest.raises(RuntimeError, match="H5Fcreate failed"):
        rf.HdfFile(str(tmp_path), rf.HdfFile.CREATE)
    with pytest.raises(RuntimeError, match="H5Fopen failed"):
        rf.HdfFile(str(tmp_path / "nofile.h5"), rf.HdfFile.READ_WRITE)


# Origin: plan FT7
@not_root
def test_create_in_unwritable_directory(tmp_path):
    d = tmp_path / "ro"
    d.mkdir()
    d.chmod(0o500)
    try:
        with pytest.raises(RuntimeError, match="H5Fcreate failed"):
            rf.HdfFile(str(d / "x.h5"), rf.HdfFile.CREATE)
    finally:
        d.chmod(0o700)
