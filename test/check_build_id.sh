#!/bin/bash
# Checks that what the tests load is the build just made, by GNU Build ID
# (readelf -n; the build links with -Wl,--build-id). Two forms:
#
#   check_build_id.sh <program or module> <build directory>/lib/librefractor.so
#       finds the librefractor.so that ldd resolves for the program and
#       compares its Build ID with the build directory's.
#   check_build_id.sh --same <installed file> <build directory's file>
#       compares the two files' Build IDs (the installed _swig_wrap.so with
#       the build's).
#
# Fails on a mismatch or a missing ID. test_all loads the build directory's
# librefractor.so (its DT_RPATH has the build's lib/ first, the environment's
# lib/ after); the ctest test unit_library_build_id (a fixture every unit/
# test requires) checks that it does. The SWIG module is loaded from the
# environment's site-packages, with the installed librefractor.so (by
# LD_LIBRARY_PATH), so Python tests run after "ninja all" without "ninja
# install" test the old code: test/pytest_wrap.sh runs both forms on the
# module. The installed .py files (refractor/framework/ and the generated
# ones) have no Build ID, so a stale one is not caught this way.
#
# READELF may name the readelf to use (default: readelf on the PATH).

readelf=${READELF:-readelf}

build_id() {
    "$readelf" -n "$1" 2>/dev/null | sed -n 's/^ *Build ID: *\([0-9a-f]*\).*/\1/p' | head -1
}

if [ "$1" = "--same" ]; then
    installed=$2
    built=$3
    for f in "$installed" "$built"; do
        if [ ! -e "$f" ]; then
            echo "check_build_id.sh: $f not found (not built or not installed)"
            exit 1
        fi
    done
    want=$(build_id "$built")
    have=$(build_id "$installed")
    echo "built:     $built  Build ID ${want:-(none)}"
    echo "installed: $installed  Build ID ${have:-(none)}"
    if [ -z "$want" ] || [ -z "$have" ]; then
        echo "check_build_id.sh: missing Build ID (linked without -Wl,--build-id?)"
        exit 1
    fi
    if [ "$want" != "$have" ]; then
        echo "check_build_id.sh: $installed is not the build directory's $(basename "$built"): run 'ninja install'"
        exit 1
    fi
    echo "check_build_id.sh: $installed is the one just built"
    exit 0
fi

prog=$1
built=$2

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
