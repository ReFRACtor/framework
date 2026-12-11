# Bug 189, ruling 8 (F0 step 9a): with an Observable dropping null
# entries of its observer list on loading, what happens to archives
# written again after reading? Writes some objects of the lambertian
# configuration fixture, reads them back and writes again, three times,
# and prints the archive sizes. Run with the installed refractor and
# abs_top_srcdir set to the source tree (the fixture names its files so).
import os
import sys

import refractor.framework as rf

src = os.path.dirname(os.path.abspath(__file__)) + "/../.."
objs = rf.read_shelve(src + "/test/unit/data/in/configuration_fixture/lambertian_example_config.bin.gz")
for name in ("atmosphere", "forward_model"):
    o = getattr(objs, name)
    a = rf.serialize_write_binary(o)
    archives = [a]
    for i in range(3):
        o = rf.serialize_read_binary(a)
        a = rf.serialize_write_binary(o)
        archives.append(a)
    sizes = [len(x) for x in archives]
    same = [archives[i] == archives[i + 1] for i in range(len(archives) - 1)]
    print(f"{name}: sizes {sizes}, each write equal to the one before: {same}")
sys.stdout.flush()
