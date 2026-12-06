#!/bin/bash
# Checks that a program or module loads the librefractor.so just built:
#
#   check_build_id.sh <program or module> <build directory>/lib/librefractor.so
#
# test_all (by its DT_RPATH, the environment's lib/ first) and the SWIG
# module (by LD_LIBRARY_PATH) load the *installed* librefractor.so, so tests
# run after "ninja test_all" without "ninja install" test the old library.
# This finds the librefractor.so that ldd resolves for the program and
# compares its GNU Build ID (readelf -n; the library is linked with
# -Wl,--build-id) with the build directory's. Fails on a mismatch or a
# missing ID. It is the ctest test unit_installed_library (a fixture every
# unit/ test requires) and runs at the start of test/pytest_wrap.sh.
#
# READELF may name the readelf to use (default: readelf on the PATH).

prog=$1
built=$2
readelf=${READELF:-readelf}

build_id() {
    "$readelf" -n "$1" 2>/dev/null | sed -n 's/^ *Build ID: *\([0-9a-f]*\).*/\1/p' | head -1
}

if [ ! -e "$prog" ]; then
    echo "check_build_id.sh: $prog not found (not built or not installed)"
    exit 1
fi
loaded=$(ldd "$prog" | sed -n 's/^[[:space:]]*librefractor\.so[^ ]* => \([^ ]*\) .*/\1/p' | head -1)
if [ -z "$loaded" ] || [ "$loaded" = "not" ]; then
    echo "check_build_id.sh: ldd finds no librefractor.so for $prog"
    ldd "$prog" | grep librefractor
    exit 1
fi
want=$(build_id "$built")
have=$(build_id "$loaded")
echo "built:  $built  Build ID ${want:-(none)}"
echo "loaded: $loaded  Build ID ${have:-(none)}"
if [ -z "$want" ] || [ -z "$have" ]; then
    echo "check_build_id.sh: missing Build ID (linked without -Wl,--build-id?)"
    exit 1
fi
if [ "$want" != "$have" ]; then
    echo "check_build_id.sh: $prog loads a different librefractor.so than the build directory's: run 'ninja install'"
    exit 1
fi
echo "check_build_id.sh: $prog loads the librefractor.so just built"
exit 0
