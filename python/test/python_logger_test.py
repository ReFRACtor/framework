import subprocess
import sys


# Origin: review pass 1 of 2026-12: each message leaked its text, the
# method's name and what the method returned
def test_messages_are_released():
    r = subprocess.run([sys.executable, "-c", """
import sys
import refractor.framework as rf

class Log:
    last = None
    def info(self, m):
        self.last = m

log = Log()
out = rf.PythonFpLogger(log)
out.write(rf.LogImp.INFO, "a message\\n")
print(sys.getrefcount(log.last))
"""], check=False, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    # The attribute and getrefcount's argument
    assert int(r.stdout) == 2
