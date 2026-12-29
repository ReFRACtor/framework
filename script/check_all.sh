#!/bin/bash
# Run the whole check list over one or more framework builds made by
# env/Makefile (plan F0 step 5):
#
#   script/check_all.sh [-j N] [--clean] [--update-baseline] [--no-python]
#                       [--no-lint] [--no-style | --style-only [--lint]] NAME ...
#
# NAME is a build name, the part after "build-": debug, release,
# debug-multiview, debug-minimums, debug-newest, debug-lua, ... Each is
# ../framework-build/build-NAME with its own environment
# ../framework-build/pixi-env-NAME (env/README.md; script/build_area.sh
# has how to put them somewhere else). Configure a missing one with
# "make -C env configure ..." (script/ci_local.sh does that).
#
# For each NAME, in a clean environment (env -i, as env/Makefile and
# script/test_build.sh do, so an active environment can't leak its flags):
#   build     ninja all, then ninja test_all (test_all is EXCLUDE_FROM_ALL,
#             and a test program not relinked after a header change runs
#             the old layout)
#   install   ninja install (the tests load the installed library)
#   warnings  the compiler warnings of build and install against
#             script/check_all_baseline/NAME_warnings.txt; only new ones
#             fail (script/compare_findings.py: line numbers are left out,
#             so moving code doesn't fail it)
#   sdk       a project outside the build uses the installed library through
#             find_package(Refractor) (test/sdk_consumer), with this build's
#             compiler
#   headers   the code of every installed header is in the library
#             (script/check_installed_headers.py)
#   directors  the virtual functions of the classes Python can derive from
#             are the ones SWIG routes to Python
#             (script/director_virtual_check.py)
#   unit_test ninja unit_test (the C++ suites and the expected-skips check)
#   python    the python tests (ctest's python_pytest), with a junit file,
#             check_all_pytest.xml in the build directory, for
#             script/compare_pytest.py. Left out with --no-python, and in a
#             build without BUILD_PYTHON_BINDING.
#   editable  the python package installs in editable mode
#             (test/editable_install.sh); only for the build "debug"
#   no-optional  the python tests again with the optional packages made
#             unimportable (script/no_optional_packages): each passes or
#             skips; only for the build "debug"
#   golden    the golden archive suites (unit/golden_archive and
#             unit/golden_archive_fixture) are C++ suites, so unit_test runs
#             them; this row says whether both ran and passed (they need
#             the C++ suites, so a unit_test filtered by RUN_TESTS can miss
#             them)
# Then once, in the environment of the first NAME (left out with
# --no-style; --style-only runs only the quick ones, with no build):
#   format    the C++ of lib/ and test/ is formatted (script/format.sh
#             --check); ruff format of the python waits for F7
#   rt-files  the RT interface files are the output of
#             script/rt_interface_generation (script/check_rt_interface.sh)
#   heritage  active code uses nothing of lib/Heritage or the Python heritage
#             subpackage (script/check_heritage_includes.py)
#   engine-names  class code names Boost.Serialization only through the FP_
#             macros (script/check_engine_names.py)
#   init      the generated imports of the python package's __init__.py files
#             are up to date (script/update_init.sh --check)
#   ruff      ruff check of every tracked python file outside thirdparty/,
#             the programs without a .py suffix included, against
#             script/check_all_baseline/ruff_findings.txt
#   clang-tidy  no findings of the checks of .clang-tidy in lib/
#             (script/lint.sh); as heavy as a build, so left out with
#             --no-lint and with --style-only
# Prints one line per step as it goes, a summary table at the end, and exits non-zero if anything failed. Logs are
# in each build directory, check_all_<step>.log.
#
# Options:
#   -j N               ninja -j N and CTEST_PARALLEL_LEVEL=N (default 11:
#                      a load near 12 on frenchpeas; AGENTS.md)
#   --clean            "ninja clean" first. The one switch for clean against
#                      incremental: never edit this script to change it (bash
#                      reads a script as it runs).
#   --update-baseline  write the baselines from this run instead of comparing
#                      (the warnings baseline only with --clean)
#   --no-python        skip the python tests (the Lua compile check)
#   --no-lint          skip clang-tidy
#   --lint             after --style-only: clang-tidy too, still with no build
#
# The warning check only sees the files compiled in this run: an incremental
# check after a separate build reports nothing for files built then. The
# summary says how many files this run compiled. Use --clean after a change
# to a CMakeLists.txt, a .cmake file, env/ or these scripts, at the end of a
# phase step and before a handoff; incremental after each commit group.
#
# One heavy job at a time on the machine, and one user per build directory
# (a lock file in the build directory stops a second check_all.sh). Keep
# script/watch_jobs.py running in the background while this runs.
# debug-newest is the canary (env/newest, no lock): a failure there is a
# finding to look at and record, not a broken tree.
set -u
jobs=11
clean=no
update=no
python=yes
style=yes
lint=yes
build_steps=yes
usage() { sed -n '2,/^set -u/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; }
while [ $# -gt 0 ]; do
  case "$1" in
    -j) jobs=$2; shift 2 ;;
    --clean) clean=yes; shift ;;
    --update-baseline) update=yes; shift ;;
    --no-python) python=no; shift ;;
    --no-lint) lint=no; shift ;;
    --lint) lint=yes; shift ;;
    --no-style) style=no; shift ;;
    --style-only) build_steps=no; lint=no; shift ;;
    -h | --help) usage; exit 0 ;;
    -*) echo "check_all.sh: unknown option $1" >&2; usage >&2; exit 2 ;;
    *) break ;;
  esac
done
if [ $# -eq 0 ]; then
  usage >&2
  exit 2
fi

srcdir=$(cd "$(dirname "$0")/.." && pwd)
area=$("$srcdir/script/build_area.sh") || exit 2
basedir=$srcdir/script/check_all_baseline
compare=(python3 "$srcdir/script/compare_findings.py")
pixi_dir=$(dirname "$(command -v pixi)")
mkdir -p "$basedir"
status=0
summary=()

# add_summary NAME STEP SECONDS RESULT: one row of the table, also printed
# as it happens.
add_summary() {
  local row
  row=$(printf '%-18s %-10s %6s  %s' "$1" "$2" "${3:+${3}s}" "$4")
  summary+=("$row")
  echo "$row"
}

# run_env NAME LOG command: run a bash command in the build directory of NAME,
# inside its pixi environment, from a clean environment. Only what the tests
# need is passed on (the timeout of a test, the ABSCO location the build was
# configured with is in its CMake cache).
run_env() {
  local name=$1 log=$2
  shift 2
  env -i HOME="$HOME" USER="${USER:-$(id -un)}" TERM=dumb PATH="$pixi_dir:/usr/bin:/bin" \
    ${REFRACTOR_TEST_TIMEOUT:+REFRACTOR_TEST_TIMEOUT=$REFRACTOR_TEST_TIMEOUT} \
    pixi run --manifest-path "$area/pixi-env-$name" bash -c "cd '$area/build-$name' && $*" \
    > "$log" 2>&1
}

# step NAME STEP command: run one step, log it in check_all_STEP.log, record
# ok or FAILED and the time. Returns the command's status.
step() {
  local name=$1 st=$2 t0 rc
  shift 2
  local log=$area/build-$name/check_all_$st.log
  t0=$(date +%s)
  run_env "$name" "$log" "$@"
  rc=$?
  last_secs=$(($(date +%s) - t0))
  if [ $rc -eq 0 ]; then
    add_summary "$name" "$st" "$last_secs" ok
  else
    add_summary "$name" "$st" "$last_secs" "FAILED (see $log)"
    status=1
  fi
  return $rc
}

# check_findings NAME STEP BASELINE LOG...: compare with (or write) a baseline.
check_findings() {
  local name=$1 st=$2 base=$3 note=$4
  shift 4
  local out
  if [ "$update" = yes ]; then
    "${compare[@]}" extract "$@" > "$base"
    add_summary "$name" "$st" "" "baseline written: $(wc -l < "$base") kinds, $(awk -F'\t' '{s+=$1} END {print s+0}' "$base") places${note:+; $note}"
  elif [ ! -f "$base" ]; then
    add_summary "$name" "$st" "" "FAILED: no baseline $base (run with --update-baseline, and --clean for warnings)"
    status=1
  elif out=$("${compare[@]}" compare "$base" "$@"); then
    add_summary "$name" "$st" "" "ok ($(echo "$out" | tail -1))${note:+; $note}"
  else
    local new=${1%/*}/check_all_${st}_new.txt
    echo "$out" > "$new"
    add_summary "$name" "$st" "" "FAILED: $(echo "$out" | tail -1) (see $new)${note:+; $note}"
    status=1
  fi
}

# The python tests' counts from the junit file.
junit_counts() {
  python3 - "$1" << 'EOF'
import sys, xml.etree.ElementTree as ET
try:
    root = ET.parse(sys.argv[1]).getroot()
except (OSError, ET.ParseError) as e:
    print(f"no junit file: {e}")
    sys.exit(0)
n = {"passed": 0, "failed": 0, "error": 0, "skipped": 0}
for tc in root.iter("testcase"):
    if tc.find("failure") is not None:
        n["failed"] += 1
    elif tc.find("error") is not None:
        n["error"] += 1
    elif tc.find("skipped") is not None:
        n["skipped"] += 1
    else:
        n["passed"] += 1
print(", ".join(f"{v} {k}" for k, v in n.items() if v or k == "passed"))
EOF
}

first=
for name in "$@"; do
  build=$area/build-$name
  envdir=$area/pixi-env-$name
  if [ ! -d "$build" ] || [ ! -d "$envdir" ]; then
    add_summary "$name" setup "" "FAILED: no $build or $envdir (make -C env configure ...)"
    status=1
    continue
  fi
  [ -z "$first" ] && first=$name
  [ "$build_steps" = yes ] || continue
  # One user per build directory: two ninjas in one directory race and look
  # like a compile failure. The lock is released when the subshell ends.
  rows=$build/check_all_rows.tmp
  (
    flock -n 9 || { add_summary "$name" setup "" "FAILED: another check_all.sh is using $build"; exit 1; }
    if [ "$clean" = yes ]; then
      # ninja clean leaves a coverage build's counters (*.gcda): against
      # the rebuilt objects libgcov reports a checksum mismatch on stderr
      # at every run, which breaks unit/test_all_list's parsing of
      # test_all --list_content, so no C++ suite is registered. It also
      # leaves the notes (*.gcno) of objects no target builds any more (an
      # old layout's), which gcovr reads with their old line numbers. The
      # rebuild writes the notes of every object it compiles again.
      step "$name" clean "ninja clean && find . \\( -name '*.gcda' -o -name '*.gcno' \\) -delete" || exit "$status"
    fi
    if ! step "$name" build "ninja -j $jobs all && ninja -j $jobs test_all"; then
      # The new warnings may say why; never a baseline from a failed build.
      if [ "$update" = no ]; then
        check_findings "$name" warnings "$basedir/${name}_warnings.txt" "the build failed: incomplete" \
          "$build/check_all_build.log"
      fi
      exit "$status"
    fi
    # How much this run compiled: the warning check sees only that.
    ncomp=$(grep -c -E '^\[[0-9]+/[0-9]+\] Building (CXX|C|Fortran) object' "$build/check_all_build.log")
    ntotal=$(python3 -c 'import json,sys; print(len(json.load(open(sys.argv[1]))))' \
      "$build/compile_commands.json" 2> /dev/null || echo "?")
    step "$name" install "ninja -j $jobs install"
    if [ "$clean" = yes ]; then
      note="clean build, $ncomp files compiled"
    else
      note="INCREMENTAL: only the $ncomp files compiled in this run (of $ntotal) were checked"
    fi
    if [ "$update" = yes ] && [ "$clean" != yes ]; then
      add_summary "$name" warnings "" "FAILED: not written, an incremental build ($ncomp of $ntotal files) would give an incomplete baseline; use --clean"
      status=1
    else
      check_findings "$name" warnings "$basedir/${name}_warnings.txt" "$note" \
        "$build/check_all_build.log" "$build/check_all_install.log"
    fi
    if ! grep -q '^REFRACTOR_INSTALL_SDK:BOOL=OFF' "$build/CMakeCache.txt"; then
      # A library built with sanitizers needs its users to have them too
      cxx=$(sed -n 's/^CMAKE_CXX_COMPILER:[A-Z]*=//p' "$build/CMakeCache.txt")
      san=$(sed -n 's/^REFRACTOR_SANITIZERS:[A-Z]*=//p' "$build/CMakeCache.txt")
      step "$name" sdk "'$srcdir/test/sdk_consumer/run.sh' \"\$CONDA_PREFIX/lib/cmake/Refractor\" \
        '$build/sdk_consumer' '$cxx' '${san:+-fsanitize=$san}'" || true
      step "$name" headers "python '$srcdir/script/check_installed_headers.py' '$build'" || true
    fi
    # Not with sanitizers: python would need their runtime preloaded, and the
    # wrappers are the same as in the other builds
    if grep -q '^BUILD_PYTHON_BINDING:BOOL=ON' "$build/CMakeCache.txt" &&
       ! grep -q '^REFRACTOR_SANITIZERS:[A-Z]*=.' "$build/CMakeCache.txt"; then
      step "$name" directors "source \$CONDA_PREFIX/setup_fp_env.sh; python '$srcdir/script/director_virtual_check.py' --build '$build' '$srcdir'" || true
    fi
    step "$name" unit_test "CTEST_PARALLEL_LEVEL=$jobs ninja unit_test" || true
    if [ "$python" = yes ] && grep -q '^BUILD_PYTHON_BINDING:BOOL=ON' "$build/CMakeCache.txt"; then
      xml=$build/check_all_pytest.xml
      rm -f "$xml"
      step "$name" python \
        "cd test && PYTEST_ADDOPTS='--junitxml=$xml' bash ctest_wrap.sh -R python_pytest --output-on-failure"
      # The counts, on a line of their own (the step's row is already out).
      add_summary "$name" pytests "" "$(junit_counts "$xml")"
      if [ "$name" = debug ]; then
        step "$name" editable "'$srcdir/test/editable_install.sh' \"\$CONDA_PREFIX/bin/python\" '$build/editable_install' '$build/bindings/python/framework_pyproject/pyproject.toml'" || true
        # First that the blocking works: a run that blocked nothing can't pass
        nolog=$build/check_all_no-optional.log
        step "$name" no-optional "export PYTHONPATH='$srcdir/script/no_optional_packages'
          python -c 'import importlib.util as u, sys; sys.exit(u.find_spec(\"netCDF4\") is not None)' ||
            { echo 'netCDF4 can still be imported'; exit 1; }
          cd test && bash ctest_wrap.sh -R python_pytest -V" &&
          add_summary "$name" no-opt-n "" "$(grep -oE '[0-9]+ passed.*' "$nolog" | tail -n 1)"
      fi
    elif [ "$python" = yes ]; then
      add_summary "$name" python "" "skipped: BUILD_PYTHON_BINDING is off in this build"
    fi
    ulog=$build/check_all_unit_test.log
    if grep -Eq 'unit/golden_archive \.+ +Passed' "$ulog" &&
       grep -Eq 'unit/golden_archive_fixture \.+ +Passed' "$ulog"; then
      add_summary "$name" golden "" "ok (in unit_test)"
    else
      add_summary "$name" golden "" "FAILED: unit/golden_archive and unit/golden_archive_fixture didn't both pass in unit_test (see $ulog)"
      status=1
    fi
    exit "$status"
  ) 9> "$build/check_all.lock" | tee "$rows"
  [ "${PIPESTATUS[0]}" -ne 0 ] && status=1
  # The subshell's rows (printed as they came by tee) for the table.
  while IFS= read -r row; do summary+=("$row"); done < "$rows"
  rm -f "$rows"
done

if [ "$style" = yes ] && [ -n "$first" ]; then
  name=$first
  t0=$(date +%s)
  if res=$(env -i HOME="$HOME" USER="${USER:-$(id -un)}" TERM=dumb PATH="$pixi_dir:/usr/bin:/bin" \
    pixi run --manifest-path "$area/pixi-env-$name" "$srcdir/script/format.sh" --check "$srcdir" 2>&1); then
    add_summary "$name" format "$(($(date +%s) - t0))" "$(tail -n 1 <<< "$res")"
  else
    echo "$res"
    add_summary "$name" format "$(($(date +%s) - t0))" "$(tail -n 1 <<< "$res")"
    status=1
  fi
  t0=$(date +%s)
  if res=$("$srcdir/script/check_heritage_includes.py" "$srcdir" 2>&1); then
    add_summary "$name" heritage "$(($(date +%s) - t0))" "$res"
  else
    echo "$res"
    add_summary "$name" heritage "$(($(date +%s) - t0))" "FAILED: active code uses heritage code (script/check_heritage_includes.py)"
    status=1
  fi
  t0=$(date +%s)
  if res=$(python3 "$srcdir/script/check_engine_names.py" 2>&1); then
    add_summary "$name" engine-names "$(($(date +%s) - t0))" "$res"
  else
    echo "$res"
    add_summary "$name" engine-names "$(($(date +%s) - t0))" "FAILED: class code names Boost.Serialization (script/check_engine_names.py)"
    status=1
  fi
  t0=$(date +%s)
  log=$area/build-$name/check_all_rt_interface.log
  if env -i HOME="$HOME" USER="${USER:-$(id -un)}" TERM=dumb PATH="$pixi_dir:/usr/bin:/bin" \
    pixi run --manifest-path "$area/pixi-env-$name" "$srcdir/script/check_rt_interface.sh" "$srcdir" > "$log" 2>&1; then
    add_summary "$name" rt-files "$(($(date +%s) - t0))" "$(tail -n 1 "$log")"
  else
    add_summary "$name" rt-files "$(($(date +%s) - t0))" "$(tail -n 1 "$log") (see $log)"
    status=1
  fi
  t0=$(date +%s)
  log=$area/build-$name/check_all_init.log
  if env -i HOME="$HOME" USER="${USER:-$(id -un)}" TERM=dumb PATH="$pixi_dir:/usr/bin:/bin" \
    pixi run --manifest-path "$area/pixi-env-$name" bash "$srcdir/script/update_init.sh" --check > "$log" 2>&1; then
    add_summary "$name" init "$(($(date +%s) - t0))" ok
  else
    add_summary "$name" init "$(($(date +%s) - t0))" "$(tail -n 1 "$log") (see $log)"
    status=1
  fi
  # Every tracked python file outside thirdparty/, and the programs without
  # a .py suffix (geocal's lint missed 46 of them): tracked files whose
  # first line runs python.
  list=$area/build-$name/check_all_ruff_files.txt
  (
    cd "$srcdir" || exit 1
    git ls-files -- '*.py' ':!:thirdparty/*'
    git ls-files -- ':!:*.py' ':!:thirdparty/*' | while IFS= read -r f; do
      [ -f "$f" ] && head -n 1 "$f" 2> /dev/null | grep -q '^#!.*python' && echo "$f"
    done
  ) | sort -u > "$list"
  log=$area/build-$name/check_all_ruff.log
  t0=$(date +%s)
  # ruff exits 1 when it finds something (compared with the baseline
  # below) and 2 when it couldn't run.
  env -i HOME="$HOME" USER="${USER:-$(id -un)}" TERM=dumb PATH="$pixi_dir:/usr/bin:/bin" \
    pixi run --manifest-path "$area/pixi-env-$name" bash -c \
    "cd '$srcdir' && mapfile -t files < '$list' && ruff check --no-cache --output-format=concise \"\${files[@]}\"" > "$log" 2>&1
  rc=$?
  if [ $rc -gt 1 ]; then
    add_summary "$name" ruff "$(($(date +%s) - t0))" "FAILED: ruff didn't run (see $log)"
    status=1
  else
    check_findings "$name" ruff "$basedir/ruff_findings.txt" "$(wc -l < "$list") files" "$log"
  fi
  if [ "$lint" = yes ]; then
    t0=$(date +%s)
    log=$area/build-$name/check_all_lint.log
    if env -i HOME="$HOME" USER="${USER:-$(id -un)}" TERM=dumb PATH="$pixi_dir:/usr/bin:/bin" \
      pixi run --manifest-path "$area/pixi-env-$name" bash -c "cd '$area/build-$name' && '$srcdir/script/lint.sh' -j $jobs" > "$log" 2>&1; then
      add_summary "$name" clang-tidy "$(($(date +%s) - t0))" "$(tail -n 1 "$log")"
    else
      add_summary "$name" clang-tidy "$(($(date +%s) - t0))" "$(tail -n 1 "$log") (see $log)"
      status=1
    fi
  fi
fi

echo
printf '%-18s %-10s %6s  %s\n' "build" "step" "time" "result"
printf '%s\n' "${summary[@]}"
exit $status
