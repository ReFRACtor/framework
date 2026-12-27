#!/bin/bash
# Build and run the project in this directory against an installed framework,
# the test of the C++ SDK.
#
#   run.sh <Refractor_DIR> <work directory> [<C++ compiler> [<compiler flags>]]
#
# Refractor_DIR is the directory of RefractorConfig.cmake: all that is assumed
# about where the SDK is. The work directory is made again each time. The flags
# are for a library built with sanitizers, whose users need them too. Run in
# the environment framework was built in (script/check_all.sh does).
set -u -o pipefail
if [ $# -lt 2 ]; then
  sed -n '2,/^set -u/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//' >&2
  exit 2
fi
here=$(cd "$(dirname "$0")" && pwd)
package=$1
work=$2
cxx=${3:-c++}
flags=${4:-}
fail() { echo "sdk_consumer: FAILED: $*"; exit 1; }

[ -f "$package/RefractorConfig.cmake" ] || fail "no RefractorConfig.cmake in $package"

# The package has to work wherever it is, so it names no absolute path
if grep -nE '(^|[ ";:=])/[A-Za-z0-9_]' "$package"/Refractor*.cmake | grep -vE '^[^:]*:[0-9]+: *#'; then
  fail "an absolute path in the CMake package (above)"
fi

# The compilers' environment has flags (-isystem <environment>/include,
# -pthread) that would hide what the package forgets
unset CFLAGS CXXFLAGS CPPFLAGS DEBUG_CXXFLAGS LDFLAGS CMAKE_ARGS CMAKE_PREFIX_PATH
rm -rf "$work"
cmake -S "$here" -B "$work" -G Ninja -DRefractor_DIR="$package" \
  -DCMAKE_CXX_COMPILER="$cxx" -DCMAKE_CXX_FLAGS="$flags" || fail "configure"
cmake --build "$work" -j 2 || fail "build"
ASAN_OPTIONS=detect_leaks=0 "$work/consumer" || fail "the program"
echo "sdk_consumer: ok"
