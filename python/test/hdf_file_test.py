# Files that can't be opened or written, and bad names and datasets, through
# HdfFile.

import os
import shutil

import pytest
import refractor.framework as rf

from test_support import *


# Origin: plan FT7, bug 92 (fixed in plan FT9 step 4f): HdfFile("")
# said "basic_string: construction from null is not valid" (std::string
# made from a null pointer) instead of saying the file can't be opened
def test_open_empty_name_message():
    with pytest.raises(RuntimeError) as e:
        rf.HdfFile("")
    assert "null" not in str(e.value)
    assert "While trying to open file ''" in str(e.value)
