#!/bin/bash
# Build the program with the planted bugs, $BH_WORK/planted/planted_test.
. "$(dirname "${BASH_SOURCE[0]}")/../env.sh"
mkdir -p "$BH_WORK/planted"
bh_run bash -c '$CXX -std=c++23 -O1 -g -I"$CONDA_PREFIX/include" -o "$BH_WORK/planted/planted_test" \
  "$BH_DIR/planted/planted_test.cc" -L"$CONDA_PREFIX/lib" -Wl,-rpath,"$CONDA_PREFIX/lib" -lboost_serialization'
# and the python module with the typed probe's bugs, $BH_WORK/planted/bh_planted.py
bh_run bash -c 'cd "$BH_WORK/planted" && swig -c++ -python -outdir . -o bh_planted_wrap.cc "$BH_DIR/planted/bh_planted.i" &&
  $CXX -O1 -g -shared -fPIC $(python-config --includes 2>/dev/null || python3-config --includes) -o _bh_planted.so bh_planted_wrap.cc'
