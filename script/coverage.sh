#! /bin/bash
# Measure test coverage of framework (FT1, claude_notes/modernization_plan.md).
#
# Usage: script/coverage.sh [options] <coverage build directory>
#
# The build directory is an existing one configured with -DREFRACTOR_COVERAGE=ON
# (-O0 --coverage) and built and installed into its own environment (nothing
# is configured, built or installed here). Run it inside that environment, from
# a clean shell, e.g.
#   env -i HOME="$HOME" USER="$USER" TERM=dumb PATH="<dir of pixi>:/usr/bin:/bin" \
#       pixi run --manifest-path <pixi env dir> script/coverage.sh <build dir>
#
# The counters (*.gcda) are deleted before each run, so the C++ and the
# python numbers never mix. The python tests must load the librefractor.so
# installed from this build directory, or their counts go elsewhere: the
# script checks that.
#
# Options:
#   --cpp-only    Only run the C++ tests (about 30 minutes in a Debug build);
#                 an earlier python result is dropped.
#   --python-only Only run the python tests (about 15 minutes; keeps an
#                 earlier C++ result).
#   -j N          Parallel jobs for ctest and gcovr (default: number of CPUs).
#   -n N          pytest workers (default 10).
#
# Output, in <build dir>/coverage:
#   cpp_only.json     gcovr JSON, the C++ library (lib/) run by the C++ tests
#   py_cpp.json       gcovr JSON, the C++ library run by the python tests
#   combined.json     the two together
#   bindings.json     gcovr JSON for the SWIG wrapper (build dir bindings/),
#                     python tests
#   py.json           coverage.py JSON for the refractor.framework package
#   html/index.html   HTML report of combined.json
#   summary.md        the tables
#   uncovered/        per file uncovered line ranges (C++ tests alone)
#
# Not counted: thirdparty/, test files (*_test.cc, *_fixture.*, test/),
# and the SWIG wrapper in the C++ tables (one line of its own). The generated RT
# interface files and lib's Fortran are separate lines in summary.md.
set -e

do_cpp=yes
do_python=yes
jobs=$(nproc)
pytest_workers=10
while [ $# -gt 1 ]; do
    case "$1" in
        --cpp-only) do_python=no ;;
        --python-only) do_cpp=no ;;
        -j) shift; jobs=$1 ;;
        -n) shift; pytest_workers=$1 ;;
        *) echo "Unknown option $1" >&2; exit 1 ;;
    esac
    shift
done
if [ $# -ne 1 ]; then
    sed -n '2,/^set -e/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'
    exit 1
fi
if [ -z "$CONDA_PREFIX" ]; then
    echo "Run this inside the pixi environment of the coverage build" >&2
    exit 1
fi
# pwd -P: gcov records the physical source path.
srcdir=$(cd "$(dirname "$0")/.." && pwd -P)
builddir=$(cd "$1" && pwd -P)
if ! grep -q '^REFRACTOR_COVERAGE:BOOL=ON' "$builddir/CMakeCache.txt"; then
    echo "$builddir is not configured with -DREFRACTOR_COVERAGE=ON" >&2
    exit 1
fi
outdir=$builddir/coverage
mkdir -p "$outdir"
gcov=$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-gcov
[ -x "$gcov" ] || gcov=gcov

# Options shared by every gcovr call on lib/. gcovr's file names are relative
# to the source tree. Tests and the files only the tests are built from
# aren't counted. The build tree is searched too (the gcda files are there).
# A function gcc places on two lines in different translation units (an
# inline template member, e.g. Printable<T>::desc) is an error in gcovr 8's
# default merge mode; "separate" keeps one entry per line.
merge_opt=(--merge-mode-functions=separate)
gcovr_opts=(-j "$jobs" -r "$srcdir" "$builddir" --gcov-executable "$gcov"
            --gcov-ignore-parse-errors=all "${merge_opt[@]}")
lib_filter=(--filter "$srcdir/lib/"
            --exclude '.*_test\.cc' --exclude '.*_fixture\..*'
            --exclude '.*/test_all\.cc' --exclude '.*/global_fixture.*')

cd "$builddir"
trap 'echo "coverage.sh failed; see the logs in $outdir" >&2' ERR

# ninja leaves the objects of a deleted source, and gcovr would count its
# lines as not covered.
ninja -t targets all | sed -n 's/\.o: .*$/.gcno/p' | sort -u > "$outdir/live_gcno"
find . -path "./coverage" -prune -o -name '*.gcno' -printf '%P\n' | sort |
    comm -23 - "$outdir/live_gcno" | while read -r f; do
        echo "Deleting $f, its source is gone"
        rm -f "$f" "${f%.gcno}.gcda" "${f%.gcno}.o"
    done

run_gcovr() {
    # gcovr finds no .gcda for a source no test ran: that is 0%, as intended
    # (its .gcno has the lines).
    gcovr "${gcovr_opts[@]}" "${lib_filter[@]}" "$@"
}

if [ $do_python = no ]; then
    # An earlier python result can be of older sources, which don't merge
    rm -f "$outdir"/{py_cpp,bindings,py,combined}.json
fi

if [ $do_cpp = yes ]; then
    echo "Running C++ tests (slow at -O0, about 30 minutes)"
    find . -name '*.gcda' -delete
    start=$(date +%s)
    # ctest_wrap.sh sets the environment of the tests (srcdir, abscodir, ...)
    (cd "$builddir/test" &&
     bash ctest_wrap.sh -R '^unit[/_]' -j "$jobs" > "$outdir/cpp_test.log" 2>&1) || \
        echo "Some C++ tests failed, see $outdir/cpp_test.log"
    echo "C++ tests took $(( $(date +%s) - start )) s"
    run_gcovr --json "$outdir/cpp_only.json"
fi

if [ $do_python = yes ]; then
    echo "Running python tests"
    find . -name '*.gcda' -delete
    # The python tests run against the installed package; its
    # librefractor.so must be this build's, or the counts land elsewhere.
    installed=$CONDA_PREFIX/lib/librefractor.so
    # (the install strips and re-links it, so compare by Build ID, not bytes)
    if ! READELF=$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-readelf \
         bash "$srcdir/test/check_build_id.sh" --same "$installed" \
         "$builddir/lib/librefractor.so"; then
        echo "$installed is not from $builddir: ninja install first" >&2
        exit 1
    fi
    cat > "$outdir/coveragerc" <<EOF
[run]
data_file = $outdir/.coverage
source = refractor.framework
patch = subprocess
EOF
    mkdir -p "$builddir/test/pytest"
    start=$(date +%s)
    (cd "$builddir/test/pytest" &&
     bash ../pytest_wrap.sh -n "$pytest_workers" --basetemp="$outdir/pytest_tmp" \
         --cov --cov-config="$outdir/coveragerc" \
         --cov-report=json:"$outdir/py.json" \
         "$srcdir/python/tests" > "$outdir/python_test.log" 2>&1) || \
        echo "Some python tests failed, see $outdir/python_test.log"
    echo "python tests took $(( $(date +%s) - start )) s"
    if grep -q "node down" "$outdir/python_test.log"; then
        echo "WARNING: a pytest worker crashed, so the python numbers are low"
    fi
    if [ -z "$(find . -name '*.gcda' -path './lib/*' | head -1)" ]; then
        echo "WARNING: the python tests wrote no .gcda under lib/: the C++ counts did not land" >&2
    fi
    run_gcovr --json "$outdir/py_cpp.json"
    # The SWIG wrapper (generated, in the build tree), by its own gcovr call.
    gcovr -j "$jobs" -r "$builddir" "$builddir" --gcov-executable "$gcov" \
        --gcov-ignore-parse-errors=all "${merge_opt[@]}" \
        --filter "$builddir/bindings/python/swig/" \
        --json "$outdir/bindings.json"
fi

if [ -e "$outdir/cpp_only.json" ] && [ -e "$outdir/py_cpp.json" ]; then
    gcovr -r "$srcdir" "${lib_filter[@]}" "${merge_opt[@]}" --add-tracefile "$outdir/cpp_only.json" \
        --add-tracefile "$outdir/py_cpp.json" --json "$outdir/combined.json"
    rm -rf "$outdir/html" && mkdir -p "$outdir/html"
    # The HTML leaves out the generated RT interface (it would swamp the list).
    gcovr -r "$srcdir" "${lib_filter[@]}" "${merge_opt[@]}" \
        --exclude '.*/(lidort|vlidort|spurr|twostream|first_order)_interface(_|\.).*' \
        --add-tracefile "$outdir/combined.json" \
        --html-details "$outdir/html/index.html"
fi
python "$srcdir/script/coverage_summary.py" "$srcdir" "$outdir"
echo "Summary in $outdir/summary.md"
