#! /bin/bash
# Build, install and test one framework build directory made by env/Makefile
# (plan FT9 step 1: the multiview build is tested routinely, not only once).
#
# Usage: script/test_build.sh <build name> [log dir]
#   <build name> is the part after "build-", e.g. debug, debug-multiview,
#   release: ../framework-build/build-<name> with ../framework-build/pixi-env-<name>.
#   (script/build_area.sh has how to put them somewhere else.)
#   Logs go to <log dir> (default ../framework-build/logs/test_build-<name>).
#
# Runs, in a clean environment: ninja all, ninja install, ninja unit_test (the
# C++ tests and the expected-skips check for the build's variant), then the
# python tests (ctest's python_pytest). Prints one line per step and exits
# non-zero if any failed. The usual pair before a phase ends:
#   script/test_build.sh debug && script/test_build.sh debug-multiview
# One heavy job at a time: run them one after the other, not together.
set -u
name=${1:?usage: test_build.sh <build name> [log dir]}
src=$(cd "$(dirname "$0")/.." && pwd)
top=$("$src/script/build_area.sh") || exit 2
build=$top/build-$name
envdir=$top/pixi-env-$name
out=${2:-$top/logs/test_build-$name}
[ -d "$build" ] || { echo "no build directory $build (make -C env configure ...)"; exit 2; }
mkdir -p "$out"
pixi_dir=$(dirname "$(command -v pixi)")
status=0
run() {
  local label=$1; shift
  if env -i HOME="$HOME" USER="${USER:-$(id -un)}" TERM=dumb PATH="$pixi_dir:/usr/bin:/bin" \
       ${REFRACTOR_TEST_TIMEOUT:+REFRACTOR_TEST_TIMEOUT=$REFRACTOR_TEST_TIMEOUT} \
       pixi run --manifest-path "$envdir" bash -c "cd '$build' && $*" > "$out/$label.log" 2>&1; then
    echo "$name $label: ok"
  else
    echo "$name $label: FAILED (see $out/$label.log)"; status=1
  fi
}
# 11 compiles or test suites at a time, for a load near 12 (the maintainer,
# 2026-12-09: on the 12-core machine much above 14 or 15 is sluggish, and
# ninja's default of cores + 2 put it at 34); NINJA_JOBS and
# CTEST_PARALLEL_LEVEL override.
jobs=${NINJA_JOBS:-11}
run build "ninja -j $jobs all && ninja -j $jobs install && ninja -j $jobs test_all" || true
[ $status -eq 0 ] || exit $status
run unit_test "CTEST_PARALLEL_LEVEL=${CTEST_PARALLEL_LEVEL:-11} ninja unit_test"
if grep -q '^BUILD_PYTHON_BINDING:BOOL=ON' "$build/CMakeCache.txt"; then
  run python "cd test && bash ctest_wrap.sh -R python_pytest --output-on-failure"
else
  echo "$name python: skipped (built without the python bindings)"
fi
exit $status
