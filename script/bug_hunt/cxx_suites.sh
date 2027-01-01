#!/bin/bash
# Run the C++ test suites under a harder condition, each top-level suite in
# its own process and directory, outside the build directory (from
# cxx-python-skeleton's kit).
#
#   cxx_suites.sh MODE [suite ...]
#
# MODE: plain     nothing changed (shows that this script itself works)
#       valgrind  memcheck: uninitialized values, invalid reads and writes
#       origins   the same and where each uninitialized value came from
#                 (twice as slow: for the suites "valgrind" reports)
#       comma     the C locale has a decimal comma (setlocale, which is what
#                 python's locale.setlocale and most programs do)
#       comma_cxx the same and C++'s global locale, which new streams take
#       random    the test cases in random order (BH_SEED, default 1)
# The build is build-$BH_NAME (default release), with test_all up to date.
# BH_JOBS: processes (default 6). BH_CPUS: the cores to keep to (3-8).
# BH_MEM: the limit of a process in GB (default 10; not under valgrind): a
# misread size once allocated until the machine swapped. BH_PROGRAM: another test program (the
# planted bugs'). Each suite's output is in $BH_WORK/cxx_MODE[_BH_TAG]/<suite>.log;
# a line per suite goes to stdout, ok or FAIL with the status and seconds.
# valgrind rounds long double to double and has no floating point traps, so
# a numerical failure there needs a look before it is called a bug.
. "$(dirname "${BASH_SOURCE[0]}")/env.sh"
mode=$1; shift
: "${BH_PROGRAM:=$BH_BUILD/test/test_all}"
export BH_PROGRAM BH_OUT=$BH_WORK/cxx_$mode${BH_TAG:+_$BH_TAG}
mkdir -p "$BH_OUT"
vg="valgrind -q --num-callers=40 --error-exitcode=99 --error-limit=no --max-stackframe=20000000 --main-stacksize=67108864 --suppressions=$BH_DIR/valgrind.supp"
BH_PRE=; BH_ARGS=; BH_LOC=
case $mode in
  plain) ;;
  valgrind) BH_PRE=$vg; BH_ARGS="--detect_fp_exceptions=no" ;;
  origins) BH_PRE="$vg --track-origins=yes"; BH_ARGS="--detect_fp_exceptions=no" ;;
  random) BH_ARGS="--random=${BH_SEED:-1}" ;;
  comma | comma_cxx)
    bh_locale || exit 1
    bh_run bash -c '$CXX -std=c++23 -shared -fPIC -O1 -o "$BH_WORK/locale_all.so" "$BH_DIR/locale_all.cc"' || exit 1
    BH_LOC="LOCPATH=$BH_WORK/locale LC_ALL=de_DE.UTF-8 LD_PRELOAD=$BH_WORK/locale_all.so"
    [ $mode = comma_cxx ] && BH_LOC="$BH_LOC BH_CXX_LOCALE=1" ;;
  *) echo "unknown mode $mode"; exit 1 ;;
esac
export BH_PRE BH_ARGS BH_LOC
bh_run "$BH_PROGRAM" --list_content > "$BH_OUT/content.txt" 2>&1
# Naming a suite also runs its disabled cases (no "*" in the list): left out.
awk '/^[A-Za-z_]/ { s = $1; sub(/\*$/, "", s) } /^ +[A-Za-z_]/ && !/\*$/ { print s, "--run_test=!" s "/" $1 }' \
  "$BH_OUT/content.txt" > "$BH_OUT/disabled.txt"
case $mode in valgrind | origins) BH_MEM=0 ;; *) : "${BH_MEM:=10}" ;; esac
export BH_MEM
if [ $# -gt 0 ]; then
  suites=$*
else
  suites=$(sed -n 's/^\([A-Za-z_][A-Za-z0-9_]*\)\*\{0,1\}$/\1/p' "$BH_OUT/content.txt")
fi
[ -n "$suites" ] || { echo "no suites"; exit 1; }
one='s=$1; d=$BH_OUT/run/$s; rm -rf "$d"; mkdir -p "$d" && cd "$d" || exit 1
t0=$SECONDS
[ "$BH_MEM" -gt 0 ] && ulimit -v $((BH_MEM * 1048576))
dis=$(sed -n "s/^$s //p" "$BH_OUT/disabled.txt")
env $BH_LOC $BH_PRE "$BH_PROGRAM" --run_test="$s" $dis $BH_ARGS --color_output=no --log_level=test_suite > "$BH_OUT/$s.log" 2>&1
rc=$?
if [ $rc -eq 77 ]; then echo "skip $s"
elif [ $rc -eq 0 ] && grep -q "No errors detected" "$BH_OUT/$s.log"; then echo "ok $s $((SECONDS - t0))s"
else echo "FAIL $s status $rc $((SECONDS - t0))s"; fi'
export BH_ONE=$one
bh_run bash -c '
  export srcdir=$BH_REPO abscodir=${BH_ABSCO:-/data2/smythdata/Absco} OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
  export LUA_PATH="$srcdir/input/common/config/?.lua;$srcdir/test/unit/data/lua/?.lua" REFRACTOR_TEST_ALL_SKIPPED_STATUS=77
  printf "%s\n" "$@" | /usr/bin/taskset -c "${BH_CPUS:-3-8}" /usr/bin/xargs -P "${BH_JOBS:-6}" -n 1 bash -c "$BH_ONE" _' _ $suites | tee "$BH_OUT/summary.txt"
