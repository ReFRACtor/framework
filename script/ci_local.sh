#!/bin/bash
# Local CI: run script/check_all.sh over framework's configurations, one
# after the other, and print a pass/fail table (plan F0 step 5). Run by hand
# when a run is wanted.
#
#   script/ci_local.sh [options] [config ...]
#
# Options:
#   --clean            passed to check_all.sh: clean rebuilds (after a change
#                      to a CMakeLists.txt, a .cmake file, env/ or the
#                      scripts, at the end of a phase step, before a handoff)
#   --update-baseline  passed to check_all.sh (with --clean for warnings)
#   -j N               passed to check_all.sh (default 11, and 6 for asan:
#                      an ASan suite takes 2 to 3.3 GB, and 11 at once used
#                      30 of frenchpeas' 31 GB and swapped, 2026-12-10)
#   --update-canary    solve the canary's environment again first ("make -C
#                      env recreate-env ENV_NAME=newest", which deletes
#                      build-debug-newest too, so it is a full build)
#   --list             list the configurations and exit
#
# With no config names, every configuration in ALL_CONFIGS runs. Each works
# on a build directory made by env/Makefile, in place on this checkout
# (../framework-build/build-NAME with pixi-env-NAME): a missing one is
# configured ("make -C env configure ..."), an existing one has its
# environment checked against the committed manifest and lock ("make -C env
# check-env ..."; a difference fails the configuration, and says to run
# update-env or recreate-env). Unlike the skeleton's and geocal's
# ci_local.sh there is no clean checkout: framework's builds take long
# enough that each keeps its directory, and check_all.sh --clean is the
# clean rebuild.
#
# The configurations run one at a time (one heavy job at a time on the
# machine; AGENTS.md). Logs go to ../framework-build/logs/ci_local-<time>/,
# one per configuration, and check_all.sh's own logs to each build
# directory. The exit status is 0 only if every blocking configuration
# passed: "newest" is the canary, reported but not blocking (a failure there
# is a finding to look at and record: compiler or library news).
#
# The sanitizer, coverage, clang and no-Python builds (asan, coverage, clang16,
# nobindings) run only when named: the plan has them run by hand at the end of each phase and
# before a review pass (geocal's sanitizer test run took 24 minutes against
# 20 seconds).
# In asan a suite's time limit is four hours (one elsewhere; the top
# CMakeLists.txt), and the golden archive suites run with ASan's fast
# unwinder (test/run_suite.sh.in): with the full one unit/golden_archive
# passed the hour.
# Options with no configuration here: BUILD_THIRDPARTY_RT=no (env/Makefile)
# until the conda RT packages are rebuilt from this source (they are older
# than thirdparty/); THIRDPARTY_DEBUG, a debugging aid for the RT code; the
# LIDORT_MAX* and VLIDORT_MAX* dimensions beyond multiview's, which are sized
# to a user's problem.
# A -Werror build is not here yet (plan F1 step 3).
set -u

#=======================================================================
# Configuration
#=======================================================================

SRC=$(cd "$(dirname "$0")/.." && pwd)
AREA=$("$SRC/script/build_area.sh") || exit 2

ALL_CONFIGS="default release multiview minimums lua oss style newest"
OPTIONAL_CONFIGS="asan coverage clang16 nobindings"
CANARY_CONFIGS="newest"

# Where env/Makefile (and Makefile.local) says the OSS data files are; the
# oss configuration is skipped, and reported so, without them.
OSS_DATA=$(make -s --no-print-directory -C "$SRC/env" \
  --eval 'print-oss-data: ; @echo $(OSS_DATA_DIR)' print-oss-data)

# config -> the env/Makefile arguments that name its build
config_make_args() {
  case $1 in
    default | style) echo "BUILD_TYPE=Debug" ;;
    release) echo "BUILD_TYPE=Release" ;;
    multiview) echo "BUILD_TYPE=Debug VARIANT=multiview" ;;
    minimums) echo "BUILD_TYPE=Debug ENV_NAME=minimums" ;;
    newest) echo "BUILD_TYPE=Debug ENV_NAME=newest" ;;
    lua) echo "BUILD_TYPE=Debug VARIANT=lua" ;;
    asan) echo "BUILD_TYPE=Debug VARIANT=asan" ;;
    coverage) echo "BUILD_TYPE=Debug VARIANT=coverage" ;;
    clang16) echo "BUILD_TYPE=Debug VARIANT=clang16" ;;
    oss) echo "BUILD_TYPE=Debug VARIANT=oss" ;;
    nobindings) echo "BUILD_TYPE=Debug VARIANT=nobindings" ;;
  esac
}

# config -> build name (as env/Makefile's BUILD_NAME: type, variant, env name)
config_build() {
  case $1 in
    default | style) echo debug ;;
    release) echo release ;;
    multiview) echo debug-multiview ;;
    minimums) echo debug-minimums ;;
    newest) echo debug-newest ;;
    lua) echo debug-lua ;;
    asan) echo debug-asan ;;
    coverage) echo debug-coverage ;;
    clang16) echo debug-clang16 ;;
    oss) echo debug-oss ;;
    nobindings) echo debug-nobindings ;;
  esac
}

# config -> check_all.sh's options. The style checks run once, in their own
# configuration.
config_check_args() {
  case $1 in
    style) echo "--style-only --lint" ;;
    # The Lua compile check (plan section 15.6): compiling is what is
    # required; the C++ tests run too, the python ones don't (three Lua
    # from python failures, env/README.md).
    lua) echo "--no-style --no-python" ;;
    *) echo "--no-style" ;;
  esac
}

# config -> its -j when none is given (empty: check_all.sh's default). Memory
# sets the sanitizer build's: each ASan suite takes 2 to 3.3 GB.
config_default_jobs() {
  case $1 in
    asan) echo 6 ;;
  esac
}

# config -> one line of description, for --list
config_doc() {
  case $1 in
    default) echo "Debug, env/linux (locked): build, install, warnings, C++ and python tests" ;;
    release) echo "Release, env/linux: build, install, warnings, C++ and python tests" ;;
    multiview) echo "Debug, VLIDORT with 5 views (VLIDORT_MAX_USER_VZANGLES/RELAZMS=5): the multi-view tests run" ;;
    minimums) echo "Debug, env/minimums (python 3.13, gcc 16, Boost 1.92): build and tests" ;;
    newest) echo "canary: Debug, env/newest (no lock, newest conda-forge): build and tests" ;;
    lua) echo "Lua compile check: Debug, env/lua (lua, luabind; HAVE_LUA): build, C++ tests" ;;
    style) echo "format, heritage, RT interface files, ruff against its baseline; clang-tidy against its baseline; in debug's environment and build directory" ;;
    asan) echo "by hand: Debug, REFRACTOR_SANITIZERS=address,undefined: build and tests" ;;
    coverage) echo "by hand: Debug, REFRACTOR_COVERAGE: build and tests (script/coverage.sh for the report)" ;;
    clang16) echo "by hand: Debug, env/clang16: C and C++ with clang 22 on gcc 16's libstdc++: build, warnings, tests" ;;
    nobindings) echo "by hand: Debug, BUILD_PYTHON_BINDING=OFF: build, C++ tests, the installed library alone" ;;
    oss) echo "Debug, env/oss (muses-oss; REFRACTOR_OSS): the AER OSS classes built, C++ and python tests against refractor_test_data/OSP/OSS_FM" ;;
  esac
}

#=======================================================================
# The rest
#=======================================================================

check_args=()
jobs_given=
update_canary=
configs=()
usage() { sed -n '2,/^set -u/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; }
while [ $# -gt 0 ]; do
  case $1 in
    --clean | --update-baseline) check_args+=("$1"); shift ;;
    -j) check_args+=(-j "$2"); jobs_given=1; shift 2 ;;
    --update-canary) update_canary=1; shift ;;
    --list)
      for c in $ALL_CONFIGS $OPTIONAL_CONFIGS; do
        printf '%-10s build-%-16s %s\n' "$c" "$(config_build "$c")" "$(config_doc "$c")"
      done
      exit 0 ;;
    -h | --help) usage; exit 0 ;;
    -*) echo "ci_local.sh: unknown option $1" >&2; usage >&2; exit 2 ;;
    *) configs+=("$1"); shift ;;
  esac
done
[ ${#configs[@]} -eq 0 ] && read -r -a configs <<< "$ALL_CONFIGS"
for c in "${configs[@]}"; do
  case " $ALL_CONFIGS $OPTIONAL_CONFIGS " in
    *" $c "*) ;;
    *) echo "ci_local.sh: unknown configuration $c (see --list)" >&2; exit 2 ;;
  esac
done
is_canary() { case " $CANARY_CONFIGS " in *" $1 "*) return 0 ;; esac; return 1; }

run=$AREA/logs/ci_local-$(date +%Y%m%d-%H%M%S)
mkdir -p "$run" || exit 2
echo "ci_local: $(git -C "$SRC" rev-parse --short HEAD)$(git -C "$SRC" diff --quiet HEAD || echo ' (with uncommitted changes)'), logs in $run"

# prepare CONFIG LOG: make sure the build directory exists and its
# environment is the committed one.
prepare() {
  local c=$1 log=$2 b
  # shellcheck disable=SC2046
  set -- $(config_make_args "$c") BUILD_AREA="$AREA"
  b=$AREA/build-$(config_build "$c")
  if [ "$c" = newest ] && [ -n "$update_canary" ]; then
    make -C "$SRC/env" recreate-env "$@" >> "$log" 2>&1 || return 1
  fi
  if [ -d "$b" ]; then
    make -C "$SRC/env" check-env "$@" >> "$log" 2>&1
  else
    make -C "$SRC/env" configure "$@" >> "$log" 2>&1
  fi
}

status=0
table=$(printf '%-10s %-18s %-16s %-8s %s' configuration build result time log)
for c in "${configs[@]}"; do
  log=$run/$c.log
  start=$(date +%s)
  echo "ci_local: $c ($(config_doc "$c"))"
  if [ "$c" = oss ] && [ ! -d "$OSS_DATA" ]; then
    echo "ci_local: oss skipped: no OSS data files ($OSS_DATA; set OSS_DATA_DIR)"
    table+=$'\n'$(printf '%-10s %-18s %-16s %-8s %s' "$c" "build-$(config_build "$c")" skipped 0s "no OSS data files")
    continue
  fi
  if prepare "$c" "$log"; then
    jobs_args=()
    dj=$(config_default_jobs "$c")
    [ -z "$jobs_given" ] && [ -n "$dj" ] && jobs_args=(-j "$dj")
    # shellcheck disable=SC2046
    bash "$SRC/script/check_all.sh" "${check_args[@]}" "${jobs_args[@]}" $(config_check_args "$c") \
      "$(config_build "$c")" 2>&1 | tee -a "$log"
    rc=${PIPESTATUS[0]}
  else
    echo "ci_local: $c: setting up the build directory failed (see $log)"
    rc=1
  fi
  secs=$(($(date +%s) - start))
  if [ "$rc" = 0 ]; then
    res=ok
  elif is_canary "$c"; then
    res="FAILED (canary)"
  else
    res=FAILED
    status=1
  fi
  table+=$'\n'$(printf '%-10s %-18s %-16s %-8s %s' "$c" "build-$(config_build "$c")" "$res" "${secs}s" \
    "$([ "$rc" != 0 ] && echo "$log")")
done

{
  echo
  echo "ci_local: $(date)"
  echo "$table"
} | tee "$run/summary.txt"
if [ $status = 0 ]; then
  echo "ci_local: all blocking configurations passed"
else
  echo "ci_local: FAILED"
fi
exit $status
