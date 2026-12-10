"""The objects of the golden shelves (test/unit/data/expected/golden_archive/python,
binary archives like the rest of the golden archives, and one .json shelf),
written by test/unit/serialization/write_golden_shelves.py and checked by
swig_shelve_test.py.

GoldenDirectorExample is a Python subclass of a C++ class: an archive of it
holds the pickle of the Python object, which names this module
(test_support.golden_director) and the class. Renaming either makes the
committed shelf unreadable, so regenerate it in the same commit."""

from refractor import framework as rf


class GoldenDirectorExample(rf.DirectorExample):
    def __init__(self, v1, v2, name):
        super().__init__(v1, name)
        self.v2 = v2

    def func(self, v):
        return super().func(v) + 2 * self.v2


def golden_shelve_objects():
    """The objects of the golden shelves, by file name. The .json one needs
    jsonpickle."""
    u = rf.DirectorExampleUser()
    u.set_value(GoldenDirectorExample(5, 6, "e2"))
    u.set_vec([rf.DirectorExample(5, "v1"),
               GoldenDirectorExample(10, 7, "vp4")])
    return {
        # Python subclass objects, held by a C++ object (director
        # serialization)
        "director_example_user.bin.gz": u,
        # A C++ object as a jsonpickle shelf
        "pressure_sigma.json": rf.PressureSigma([0, 0, 0], [0.3, 0.6, 1.0],
                                                10),
    }
