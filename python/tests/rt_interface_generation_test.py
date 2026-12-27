"""The generator of the RT interface files, script/rt_interface_generation.

script/check_rt_interface.sh compares its output with the files in the tree. This tests the model of the
Fortran source (fortran_model.py) with a small module, for the forms the RT sources have."""

import os
import re
import sys
from pathlib import Path

import pytest

GENERATOR = Path(__file__).resolve().parents[2] / "script" / "rt_interface_generation"

SOURCE = """
      MODULE Small_m
      USE Other_Pars_m, Only : fpk
      IMPLICIT NONE
      PRIVATE
      PUBLIC :: Outer_Type, Run_It
! a comment with a quote's end
      INTEGER, PARAMETER :: MAXLAYERS = @SMALL_MAXLAYER@
      INTEGER, PARAMETER :: MAXBOTH   = 2*MAXLAYERS + 1
      CHARACTER (LEN=5), PARAMETER :: VERSION = 'V 3.8'
      TYPE Inner_Type
        REAL(fpk) :: TS_B
        INTEGER   :: TS_A
      END TYPE Inner_Type
      TYPE Outer_Type
        LOGICAL, DIMENSION (MAXLAYERS, 0:MAXBOTH) :: TS_FLAGS
        TYPE(Inner_Type) :: Inner
      END TYPE Outer_Type
      CONTAINS
      SUBROUTINE Run_It ( Outer, Message, X, N )
        USE Third_m
        TYPE(Outer_Type), INTENT(INOUT) :: Outer
        CHARACTER (LEN=*), INTENT(OUT)  :: Message(0:N)
        DOUBLE PRECISION, INTENT(IN)    :: X
        INTEGER, INTENT(IN)             :: N
        X = 1 ; Message = ' '
      END SUBROUTINE Run_It
      SUBROUTINE Hidden ( N )
        INTEGER :: N
      END SUBROUTINE Hidden
      END MODULE Small_m
"""


@pytest.fixture
def small_module(tmp_path, monkeypatch):
    pytest.importorskip("fparser")
    monkeypatch.syspath_prepend(str(GENERATOR))
    import fortran_model

    fname = tmp_path / "small.f90"
    fname.write_text(SOURCE)
    yield fortran_model.parse_file(str(fname))["small_m"]
    sys.modules.pop("fortran_model", None)


def test_module(small_module):
    assert small_module.uses == ["other_pars_m"]
    assert list(small_module.types) == ["inner_type", "outer_type"]
    assert [t.is_public() for t in small_module.types.values()] == [False, True]
    assert {n: r.is_public() for n, r in small_module.routines.items()} == {"run_it": True, "hidden": False}


def test_initial_values(small_module):
    """The CMake placeholder is put back, and the source's spaces and the case in a string are kept"""
    init = {n: v.init for n, v in small_module.variables.items()}
    assert init == {"maxlayers": "@small_maxlayer@", "maxboth": "2*maxlayers + 1", "version": "'V 3.8'"}


def test_derived_type(small_module):
    outer = small_module.types["outer_type"].variables
    assert outer["ts_flags"].get_array_spec() == [("maxlayers",), ("0", "maxboth")]
    assert not outer["inner"].is_array()
    # Declaration order of the components, not the alphabet's
    assert outer["inner"].typedecl.get_zero_value() == "inner_type(0_fpk, 0)"


def test_routine_arguments(small_module):
    routine = small_module.routines["run_it"]
    assert routine.uses == ["third_m"]
    assert routine.args == ["outer", "message", "x", "n"]
    var = routine.variables
    assert [var[a].intent for a in routine.args] == ["inout", "out", "in", "in"]
    assert [type(var[a].typedecl).__name__ for a in routine.args] == ["Type", "Character", "DoublePrecision", "Integer"]
    assert var["message"].typedecl.get_length() == "*"
    assert var["message"].get_array_spec() == [("0", "n")]


def test_old_parser_not_used():
    """fparser.one is not developed any more (plan F1 step 2a)"""
    sources = sorted(GENERATOR.glob("*.py"))
    assert sources
    bad = re.compile(r"^\s*(from|import)\s+fparser(\.one|\.api|\s+import)", re.MULTILINE)
    assert [os.path.basename(f) for f in sources if bad.search(f.read_text())] == []


# Origin: F1 step 3 (-Wsuggest-override)
def test_mark_overrides(monkeypatch):
    """A method that overrides one of a base class says so, whatever its parameter is called."""
    monkeypatch.syspath_prepend(str(GENERATOR))
    from mark_overrides import mark_overrides

    base = """class Base : public Printable<Base> {
  virtual void print(std::ostream &os) const = 0;
};
class Middle : public Base {
  virtual const int& nbeams() const = 0;
  virtual void nbeams(const int& nbeams_in) = 0;
  virtual void print(std::ostream &os) const = 0;
};"""
    concrete = """class Concrete : public virtual Middle {
  const int& nbeams() const {
    return x;
  }
  void nbeams(const int& n_szangles_in) {
  }
  void nbeams(const double& nbeams_in) {
  }
  void own() {
  }
  virtual void print(std::ostream &os) const {
  }
};"""
    new_base, new_concrete = mark_overrides([base, concrete])
    assert new_base == base.replace(
        "nbeams_in) = 0;\n  virtual void print(std::ostream &os) const = 0;",
        "nbeams_in) = 0;\n  void print(std::ostream &os) const override = 0;",
    )
    expected = concrete.replace("nbeams() const {", "nbeams() const override {")
    expected = expected.replace("n_szangles_in) {", "n_szangles_in) override {")
    expected = expected.replace("virtual void print(std::ostream &os) const {", "void print(std::ostream &os) const override {")
    assert new_concrete == expected
