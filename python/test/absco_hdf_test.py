# AbscoHdf and AbscoCoeff given files that are missing or aren't ABSCO tables.

import pytest
import refractor.framework as rf

from test_support import *


# Origin: plan FT7
def test_absco_hdf_missing_and_not_hdf(tmp_path):
    (tmp_path / "x.txt").write_text("hello")
    for name in ("missing.h5", "x.txt"):
        with pytest.raises(RuntimeError, match="H5Fopen failed"):
            rf.AbscoHdf(str(tmp_path / name))
    # the cache size is not looked at before the file is
    with pytest.raises(RuntimeError, match="H5Fopen failed"):
        rf.AbscoHdf(str(tmp_path / "missing.h5"), 1.0, -1)


# Origin: plan FT7: an HDF5 file that is not an ABSCO table names the field
# it needed
def test_absco_hdf_wrong_hdf_file():
    with pytest.raises(RuntimeError, match="While reading field"):
        rf.AbscoHdf(unit_test_data + "in/common/l1b_example_data.h5")


# Origin: plan FT7
def test_absco_coeff_missing_and_not_hdf(tmp_path):
    (tmp_path / "x.txt").write_text("hello")
    for name in ("missing.nc", "x.txt"):
        with pytest.raises(RuntimeError, match="H5Fopen failed"):
            rf.AbscoCoeff(str(tmp_path / name))
