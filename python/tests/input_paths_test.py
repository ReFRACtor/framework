import json
import os
import subprocess
import sys

from test_support import *


def paths_in_subprocess(env_value):
    '''Import refractor.framework.input.paths in a python of its own, with
    REFRACTOR_INPUT_PATH set (or removed), and give back what it has.'''
    env = dict(os.environ)
    if env_value is None:
        env.pop("REFRACTOR_INPUT_PATH", None)
    else:
        env["REFRACTOR_INPUT_PATH"] = env_value
    code = ("import json, refractor.framework.input.paths as p\n"
            "print(json.dumps({'path': p.refractor_input_path,"
            " 'aer': p.aerosol_properties_filename,"
            " 'ref': p.reference_atmosphere_filename,"
            " 'xs_base': p.cross_section_base_path,"
            " 'xs': p.cross_section_filenames,"
            " 'conv': p.cross_section_file_conversion_factors}))\n")
    out = subprocess.run([sys.executable, "-c", code], env=env, check=True,
                         capture_output=True, text=True).stdout
    return json.loads(out.strip().splitlines()[-1])


# Origin: plan FT5 (A17): every path is under REFRACTOR_INPUT_PATH
def test_paths_from_the_environment():
    p = paths_in_subprocess("/some/input")
    assert p["path"] == "/some/input"
    assert p["aer"] == "/some/input/l2_aerosol_combined.h5"
    assert p["ref"] == "/some/input/reference_atmosphere.h5"
    assert p["xs_base"] == "/some/input/cross_sections"
    assert set(p["xs"]) == {"O3", "H2O", "NO2", "SO2", "HCHO", "BrO", "CHOCHO"}
    for gas, fname in p["xs"].items():
        assert os.path.dirname(fname) == "/some/input/cross_sections"
    assert p["xs"]["O3"].endswith("o3abs_brion_195_660_vacfinal.dat")
    assert p["conv"] == {"O3": 1e20, "CHOCHO": 5e18}


# Origin: plan F1 step 13: without the variable, the data in the package
@pytest.mark.parametrize("value", [None, ""])
def test_paths_without_the_environment_variable(value):
    p = paths_in_subprocess(value)
    assert p["path"] == os.path.join(os.path.dirname(rf.__file__), "data")
    for fname in (p["aer"], p["ref"], *p["xs"].values()):
        assert os.path.isfile(fname), fname


# Origin: plan F1 step 13: a creator finds the reference atmosphere
def test_creator_without_the_environment_variable():
    env = {k: v for k, v in os.environ.items() if k != "REFRACTOR_INPUT_PATH"}
    code = ("import refractor.framework.factory.creator.absorber as a, refractor.framework as rf\n"
            "class Mixin(a.ReferenceAtmFileMixin):\n"
            "    def reference_atm_file(self): return None\n"
            "f = Mixin().ref_atm_data()\n"
            "print(f.file_name)\n")
    out = subprocess.run([sys.executable, "-c", code], env=env, check=True,
                         capture_output=True, text=True).stdout
    assert out.strip() == os.path.join(os.path.dirname(rf.__file__), "data/reference_atmosphere.h5")


# Origin: plan FT5 (A17): the names are in the package namespace the way
# refractor-muses reaches them (DR34 lists cross_section_filenames and
# cross_section_file_conversion_factors)
def test_names_are_exported():
    assert isinstance(rf.cross_section_filenames, dict)
    assert isinstance(rf.cross_section_file_conversion_factors, dict)
    assert rf.cross_section_filenames["O3"].endswith(".dat")
