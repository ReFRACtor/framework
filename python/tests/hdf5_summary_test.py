# script/hdf5_summary.py, git's textconv driver for HDF5 files.
# Origin: plan F1 step 12a
import pytest

pytest.importorskip("h5py")

import os
import subprocess
import sys

import h5py
import numpy as np
import pytest

script = os.path.join(os.path.dirname(__file__), "../../script/hdf5_summary.py")


def run(fname):
    r = subprocess.run([sys.executable, script, str(fname)],
                       capture_output=True, text=True, check=True)
    return r.stdout.splitlines()


@pytest.fixture
def h5_file(tmp_path):
    fname = tmp_path / "a.h5"
    with h5py.File(fname, "w") as f:
        f["g/x"] = np.array([1.0, 2.0, np.nan, 6.0])
        f["g/x"].attrs["units"] = "nm"
        f["g/name"] = ["a", "b"]
        f["g/empty"] = np.zeros((0, 3))
        f["link"] = h5py.SoftLink("/g/x")
    return fname


def test_summary(h5_file):
    out = run(h5_file)
    assert [line.split()[0] for line in out] == \
        ["/g/", "/g/empty", "/g/name", "/g/x", "/g/x@units", "/link"]
    assert "(4,) float64 min 1 max 6 mean 3 not finite 1 sha256" in out[3]


def test_only_the_changed_line_differs(h5_file):
    before = run(h5_file)
    with h5py.File(h5_file, "a") as f:
        f["g/x"][3] = 5.0
    after = run(h5_file)
    assert [b.split()[0] for b, a in zip(before, after, strict=True) if a != b] == ["/g/x"]


def test_other_files(tmp_path):
    '''An LFS pointer or another text is passed through, a binary file is named'''
    text = tmp_path / "pointer"
    text.write_text("version 1\nsize 3\n")
    assert run(text) == ["version 1", "size 3"]
    binary = tmp_path / "a.gz"
    binary.write_bytes(b"\x1f\x00\x01")
    assert run(binary)[0].startswith("binary, 3 bytes, sha256 ")
