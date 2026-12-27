#!/bin/bash
# Check that framework's Python package installs in editable mode
# (-DPIP_DEVELOP_MODE=ON), with the pip options CMake uses.
#
#   editable_install.sh <python> <work directory> <pyproject.toml>
#
# The pyproject.toml is the one CMake wrote from pyproject.toml.in.
#
# In a virtual environment and from a copy of the source, so neither the
# python's own environment nor the source tree is touched. The virtual
# environment sees the packages of the python's own except framework's
# installed Python package, which would be found before the editable one.
set -u -o pipefail
if [ $# -ne 3 ]; then
  sed -n '2,/^set -u/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//' >&2
  exit 2
fi
top=$(cd "$(dirname "$0")/.." && pwd)
python=$1
work=$2
pyproject=$3
fail() { echo "editable_install: FAILED: $*"; exit 1; }

rm -rf "$work"
mkdir -p "$work/src" || fail "can't make $work"
/bin/cp -r "$pyproject" "$top/LICENSE.txt" "$top/python" "$work/src" || fail "copy"
unset PYTHONPATH
site=$("$python" -c 'import refractor.framework_swig as s; print(s.__file__.rsplit("/", 3)[0])') || fail "no SWIG package"
mkdir -p "$work/site/refractor" || fail "can't make $work/site"
find "$site" -mindepth 1 -maxdepth 1 ! -name refractor ! -name 'refractor_framework-*' -exec ln -s -t "$work/site" {} +
ln -s "$site/refractor/framework_swig" "$work/site/refractor/" || fail "links"
export PYTHONPATH=$work/site PYTHONDONTWRITEBYTECODE=1
"$python" -m venv --without-pip "$work/venv" || fail "venv"
"$work/venv/bin/python" -m pip install --no-deps --no-build-isolation \
  --editable "$work/src" || fail "pip install --editable"

# What makes it editable: a change of the source is seen without an install
echo "editable_install_marker = 1" >> "$work/src/python/refractor/framework/__init__.py"
"$work/venv/bin/python" - "$work/src" <<'P' || fail "import"
import os
import sys

import refractor.framework as rf

assert os.path.realpath(rf.__file__).startswith(os.path.realpath(sys.argv[1])), rf.__file__
assert rf.editable_install_marker == 1
rf.DoubleWithUnit(1.0, "km")
P
echo "editable_install: ok"
