import datetime as dt

import pytest
import refractor.framework as rf


# Origin: F0 step 9a, a new bug row (batch 1's ruff F821): the error for a
# missing covariance directory named `cbase_dir`, which isn't defined, so it
# raised NameError instead of the message. The climatology error dropped the
# species from its message (two arguments, one placeholder).
def test_missing_osp_directories_are_reported(tmp_path):
    osp = rf.SpeciesOSP("O3", str(tmp_path), 0.0, 0.0, dt.datetime(2020, 1, 1))
    with pytest.raises(Exception, match=r"Covariance/Covariance base directory does not exist: .* for species: O3") as e:
        _ = osp.covariance_filename
    assert type(e.value) is Exception
    with pytest.raises(Exception, match=r"No climatology species directory found: .*Climatology/O3 for species: O3"):
        _ = osp.climatology_base_dir
