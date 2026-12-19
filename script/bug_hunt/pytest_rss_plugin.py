"""pytest plugin: record the process's resident memory after each test.

Use: PYTHONPATH=<this dir> pytest -p pytest_rss_plugin ...; writes
"<nodeid>\t<rss MB>\t<python heap objects>" lines to $RSS_LOG (default
rss_log.txt). Made for the memory growth of a serial pytest run (handoff
question 69, 2026-12-19).
"""
import gc
import os

_log = None


def _rss_mb():
    with open("/proc/self/status") as f:
        for line in f:
            if line.startswith("VmRSS:"):
                return int(line.split()[1]) / 1024.0
    return -1.0


def pytest_sessionstart(session):
    global _log
    _log = open(os.environ.get("RSS_LOG", "rss_log.txt"), "w")
    _log.write(f"START\t{_rss_mb():.1f}\t{len(gc.get_objects())}\n")


def pytest_collectreport(report):
    if report.nodeid.endswith(".py"):
        _log.write(f"COLLECT {report.nodeid}\t{_rss_mb():.1f}\t{len(gc.get_objects())}\n")
        _log.flush()


def pytest_collection_finish(session):
    _log.write(f"COLLECTED\t{_rss_mb():.1f}\t{len(gc.get_objects())}\n")
    _log.flush()


def pytest_runtest_logfinish(nodeid, location):
    # RSS_TRIM=1: give glibc's free blocks back first, so what is left after
    # each test is memory still in use
    if os.environ.get("RSS_TRIM"):
        import ctypes
        gc.collect()
        ctypes.CDLL("libc.so.6").malloc_trim(0)
    _log.write(f"{nodeid}\t{_rss_mb():.1f}\t{len(gc.get_objects())}\n")
    _log.flush()


def pytest_sessionfinish(session, exitstatus):
    """The memory at the end, and after giving glibc's free blocks back: what
    is left then is still in use"""
    import ctypes
    _log.write(f"END\t{_rss_mb():.1f}\t{len(gc.get_objects())}\n")
    gc.collect()
    ctypes.CDLL("libc.so.6").malloc_trim(0)
    _log.write(f"END_TRIMMED\t{_rss_mb():.1f}\t{len(gc.get_objects())}\n")
    _log.close()

