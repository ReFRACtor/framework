import gzip
import os

from test_support import *
from refractor.framework import read_shelve, write_shelve, GenericObjectMap

pytestmark = require_serialize


def psigma():
    return rf.PressureSigma([0, 0, 0], [0.3, 0.6, 1.0], 10)


def same(a, b):
    assert a.a == approx(b.a)
    assert a.b == approx(b.b)
    assert a.surface_pressure_value == approx(b.surface_pressure_value)


# Origin: plan FT5 (A17): the xml and binary forms, plain and gzipped
@pytest.mark.parametrize("name", ["p.xml", "p.xml.gz", "p.bin", "p.bin.gz"])
def test_round_trip(tmp_path, name):
    f = str(tmp_path / name)
    write_shelve(f, psigma())
    assert os.path.getsize(f) > 0
    same(read_shelve(f), psigma())
    # the extension decides whether the file is compressed
    with open(f, "rb") as fh:
        magic = fh.read(2)
    assert (magic == b"\x1f\x8b") == name.endswith(".gz")
    # and whether it is text
    if name.endswith(".xml"):
        text = open(f).read()
        assert "<?xml" in text and "PressureSigma" in text


# Origin: plan FT5 (A17): a gzipped xml file is a gzip of what the plain
# one holds
def test_xml_gz_is_the_gzip_of_the_xml(tmp_path):
    write_shelve(str(tmp_path / "p.xml"), psigma())
    write_shelve(str(tmp_path / "p.xml.gz"), psigma())
    plain = open(tmp_path / "p.xml", "rb").read()
    with gzip.open(tmp_path / "p.xml.gz", "rb") as fh:
        assert fh.read() == plain


# Origin: plan FT5 (A17): the binary form is smaller than the xml one
def test_bin_is_smaller_than_xml(tmp_path):
    write_shelve(str(tmp_path / "p.xml"), psigma())
    write_shelve(str(tmp_path / "p.bin"), psigma())
    assert os.path.getsize(tmp_path / "p.bin") < os.path.getsize(
        tmp_path / "p.xml")


# Origin: plan FT5 (A17): a relative name is read from its own directory
# and the working directory is put back, also after an error
def test_read_changes_directory_and_restores_it(tmp_path, monkeypatch):
    d = tmp_path / "sub"
    d.mkdir()
    write_shelve(str(d / "p.bin"), psigma())
    monkeypatch.chdir(tmp_path)
    same(read_shelve("sub/p.bin"), psigma())
    assert os.getcwd() == str(tmp_path)
    with pytest.raises(Exception):
        read_shelve("sub/missing.bin")
    assert os.getcwd() == str(tmp_path)
    with pytest.raises(Exception):
        read_shelve("sub/missing.xml")
    assert os.getcwd() == str(tmp_path)
    # a file in the working directory
    write_shelve("q.xml.gz", psigma())
    same(read_shelve("q.xml.gz"), psigma())


# Origin: plan FT5 (A17): the python code of "extra_python_init.py" in the
# directory of an xml or bin file is run before the file is read, in the
# file's directory (for modules a class in the file needs)
@pytest.mark.parametrize("name", ["p.xml", "p.bin", "p.bin.gz"])
def test_extra_python_init(tmp_path, name, monkeypatch):
    write_shelve(str(tmp_path / name), psigma())
    (tmp_path / "extra_python_init.py").write_text(
        "import os\n"
        "os.environ['FT5_EXTRA_INIT_CWD'] = os.getcwd()\n")
    monkeypatch.delenv("FT5_EXTRA_INIT_CWD", raising=False)
    read_shelve(str(tmp_path / name))
    assert os.environ["FT5_EXTRA_INIT_CWD"] == os.path.realpath(tmp_path)


# Origin: plan FT5 (A17): no extra init file, nothing run
def test_no_extra_python_init(tmp_path, monkeypatch):
    write_shelve(str(tmp_path / "p.bin"), psigma())
    monkeypatch.delenv("FT5_EXTRA_INIT_CWD", raising=False)
    read_shelve(str(tmp_path / "p.bin"))
    assert "FT5_EXTRA_INIT_CWD" not in os.environ


# Origin: plan FT5 (A17): a mapping of objects, and an object that
# holds others
def test_generic_object_map_all_forms(tmp_path, sample_aerosol):
    m = GenericObjectMap()
    m["p"] = sample_aerosol.pressure
    m["a"] = sample_aerosol
    for name in ("m.xml", "m.bin", "m.bin.gz"):
        write_shelve(str(tmp_path / name), m)
        m2 = read_shelve(str(tmp_path / name))
        assert m2.a.pressure.surface_pressure == approx(
            m2.p.surface_pressure)
        assert m2.p.surface_pressure.value == approx(
            sample_aerosol.pressure.surface_pressure.value)
        # the pressure is shared between the two as it was
        m2.p.surface_pressure = rf.AutoDerivativeDouble(100)
        assert m2.a.pressure.surface_pressure.value == approx(100)


# Origin: plan FT5 (A17): an object that was read has the same behavior
def test_forward_model_round_trip(tmp_path, sample_forward_model):
    write_shelve(str(tmp_path / "fm.bin.gz"), sample_forward_model)
    fm = read_shelve(str(tmp_path / "fm.bin.gz"))
    assert isinstance(fm, rf.StandardForwardModel)
    assert fm.num_channels == sample_forward_model.num_channels
    assert len(list(fm.subobject())) == len(
        list(sample_forward_model.subobject()))


# Origin: plan FT5 (A17): the framework's own fixtures are read with the
# same function
def test_read_a_fixture():
    f = os.path.join(unit_test_data, "in/configuration_fixture/"
                     "lambertian_example_config.bin.gz")
    objs = read_shelve(f)
    assert isinstance(objs.forward_model, rf.ForwardModel)
