"""Why does reading one configuration fixture (5 MB gzipped) take about
570 MB? (handoff question 69, 2026-12-19). Reads the lambertian fixture
and reports the memory before and after, and the absorber's tables.

Run inside the environment (setup_fp_env.sh sourced, abs_top_srcdir set):
  python <this file> <fixture .bin.gz>
"""
import sys

from refractor import framework as rf


def rss():
    for line in open("/proc/self/status"):
        if line.startswith("VmRSS:"):
            return int(line.split()[1]) / 1024.0


print(f"start            {rss():8.1f} MB")
m = rf.read_shelve(sys.argv[1])
print(f"fixture read     {rss():8.1f} MB")
absorber = m["absorber"]
for i in range(absorber.number_species):
    g = absorber.gas_absorption_ptr(absorber.gas_name(i))
    print(f"  {absorber.gas_name(i):5s} {type(g).__name__:10s} {g.file_name if hasattr(g, 'file_name') else ''}")
