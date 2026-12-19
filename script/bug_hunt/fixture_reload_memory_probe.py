"""Read the same configuration fixture several times, deleting it each
time: does the memory stay flat (glibc reuses what was freed) or climb (the
objects aren't freed)? (handoff question 69, 2026-12-19)

Run inside the environment (setup_fp_env.sh sourced, abs_top_srcdir set):
  python <this file> <fixture .bin.gz>
"""
import gc
import sys

from refractor import framework as rf


def rss():
    for line in open("/proc/self/status"):
        if line.startswith("VmRSS:"):
            return int(line.split()[1]) / 1024.0


print(f"start         {rss():8.1f} MB")
for i in range(5):
    m = rf.read_shelve(sys.argv[1])
    fm = m["forward_model"]
    print(f"[{i}] read     {rss():8.1f} MB")
    del m, fm
    gc.collect()
    print(f"[{i}] deleted  {rss():8.1f} MB")
