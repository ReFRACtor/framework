"""Does an AbscoAer give its memory back when it is deleted? (handoff
question 69, 2026-12-19: a serial pytest run grew by 4.85 GB in
absco_aer_valid_range_test.py and never shrank.)

Run inside the environment with setup_fp_env.sh sourced:
  python absco_aer_memory_probe.py <absco aer file>
Prints the resident memory after each step; malloc_trim(0) at the end
tells memory glibc keeps for reuse from memory still in use.
"""
import ctypes
import gc
import sys

from refractor import framework as rf


def rss():
    for line in open("/proc/self/status"):
        if line.startswith("VmRSS:"):
            return int(line.split()[1]) / 1024.0


fname = sys.argv[1]
print(f"start              {rss():8.1f} MB")
for i in range(3):
    f = rf.AbscoAer(fname)
    print(f"[{i}] constructed    {rss():8.1f} MB")
    nobroad = rf.ArrayWithUnit_double_1([0], "dimensionless")
    f.absorption_cross_section(6200.5, rf.DoubleWithUnit(50000.0, "Pa"),
                               rf.DoubleWithUnit(250.0, "K"), nobroad)
    print(f"[{i}] after a query  {rss():8.1f} MB")
    del f
    gc.collect()
    print(f"[{i}] deleted        {rss():8.1f} MB")
ctypes.CDLL("libc.so.6").malloc_trim(0)
print(f"after malloc_trim  {rss():8.1f} MB")
