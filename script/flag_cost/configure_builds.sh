#! /bin/bash
# F0 step 4a (claude_notes/modernization_plan.md): configure the four Release
# builds whose run time is compared, each with its own environment
# (../framework-build/{build,pixi-env}-release-<name>), then build, install and
# test each with script/test_build.sh, one after the other.
#
#   base      the environment's flags (CMake's Release: -O3 -DNDEBUG after conda's CXXFLAGS)
#   assert    base + -D_GLIBCXX_ASSERTIONS
#   hardened  base + -fhardened (conda's _FORTIFY_SOURCE is in CPPFLAGS, which
#             CMake doesn't read, so there is none to remove)
#   hardrest  base + -fhardened's options the environment lacks, without the
#             assertions and fortify: -ftrivial-auto-var-init=zero
#             -fstack-clash-protection -fcf-protection=full
#
# The flags go to C and C++ only (CMAKE_<LANG>_FLAGS_RELEASE). The Fortran here
# (lib/'s interface files and the LIDORT, VLIDORT and 2stream libraries built
# from thirdparty/) keeps its flags in all four.
#
# Usage: script/flag_cost/configure_builds.sh [name ...]   (default: all four)
set -u
src=$(cd "$(dirname "$0")/../.." && pwd)
rel="-O3 -DNDEBUG"
declare -A extra=(
  [base]=""
  [assert]="-D_GLIBCXX_ASSERTIONS"
  [hardened]="-fhardened"
  [hardrest]="-ftrivial-auto-var-init=zero -fstack-clash-protection -fcf-protection=full"
)
names=("$@")
[ ${#names[@]} -eq 0 ] && names=(base assert hardened hardrest)
status=0
for n in "${names[@]}"; do
  flags="$rel ${extra[$n]}"
  log=$src/../framework-build/logs/flag_cost-configure-$n.log
  area=$src/../framework-build
  if ! make -C "$src/env" configure BUILD_TYPE=Release \
       BUILD_DIR="$area/build-release-$n" ENV_DIR="$area/pixi-env-release-$n" \
       CMAKE_EXTRA="-DCMAKE_CXX_FLAGS_RELEASE=\"$flags\" -DCMAKE_C_FLAGS_RELEASE=\"$flags\"" > "$log" 2>&1; then
    echo "$n: configure FAILED (see $log)"
    status=1
    continue
  fi
  "$src/script/test_build.sh" "release-$n" "$src/../framework-build/logs/test_build-release-$n" || status=1
done
exit $status
