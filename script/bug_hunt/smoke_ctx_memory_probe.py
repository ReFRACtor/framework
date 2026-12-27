"""Where does swig_smoke_table.shared_ctx()'s memory go? (handoff
question 69, 2026-12-19: collecting swig_smoke_test.py took 4.6 GB, held
for the whole session and paid again by every pytest-xdist worker.)

Run from python/tests inside the environment (setup_fp_env.sh sourced):
  python <this file>
"""
import ctypes
import gc
import glob

from refractor import framework as rf
from test_support import sample_data, swig_class_table
from test_support import swig_smoke_table as sst


def rss():
    for line in open("/proc/self/status"):
        if line.startswith("VmRSS:"):
            return int(line.split()[1]) / 1024.0


files = sorted(glob.glob(sample_data.serialized_test_data_dir + "*.bin.gz"))
print(f"start                        {rss():8.1f} MB, {len(files)} fixtures")
maps = [rf.read_shelve(f) for f in files]
print(f"fixtures read (kept)         {rss():8.1f} MB")
del maps
gc.collect()
print(f"fixtures dropped             {rss():8.1f} MB")
for f in files:
    found = sst.walk_fixture_instances(swig_class_table.swig_classes(), [f])
    print(f"walk {f.split('/')[-1]:38s} {rss():8.1f} MB, {len(found)} objects")
    del found
    gc.collect()
    print(f"  dropped                    {rss():8.1f} MB")
ctypes.CDLL("libc.so.6").malloc_trim(0)
print(f"after malloc_trim            {rss():8.1f} MB")
found = sst.walk_fixture_instances(swig_class_table.swig_classes(), files)
print(f"walk of all, kept            {rss():8.1f} MB, {len(found)} objects")
