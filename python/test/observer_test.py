# Tests of the observer machinery.
import subprocess
import sys
import textwrap

from test_support import *


# Origin: plan FT3(f); F0 step 9, bug 111. An observer that removes itself
# from the observable in its notify_update: the observable walked its list
# while remove_observer erased the element it was on (SIGSEGV). A subprocess,
# so a regression shows as a crash, not as a dead test run.
def test_observer_removes_itself_during_notification():
    code = textwrap.dedent("""
        import numpy as np
        from refractor import framework as rf
        class SelfRemoving(rf.ObserverStateVector):
            def __init__(self):
                super().__init__()
                self.n = 0
            def notify_update(self, sv):
                self.n += 1
                sv.remove_observer(self)
        sv = rf.StateVector()
        a, b = SelfRemoving(), SelfRemoving()
        sv.add_observer(a)
        sv.add_observer(b)
        sv.update_state(np.array([]))
        sv.update_state(np.array([]))
        print("survived", a.n, b.n)
    """)
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "survived 1 1" in r.stdout
