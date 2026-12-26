#!/bin/bash
# clang-tidy with the checks of .clang-tidy on every .cc file of lib/, and so
# on the headers they include.
#
#   script/lint.sh [-j N] [--fixes DIR] [regular expression of paths]
#
# Run it in a build directory, inside the pixi environment ("ninja lint"
# does). Prints each finding once and exits with 1 if there is one, or if a
# file can't be compiled. It is as heavy as a build: about 10 minutes with 6
# processes (the default is 11). --fixes writes clang-tidy's fixes to DIR, one
# file per source, for clang-apply-replacements: apply all of them in one run.
# The real path, as the compile commands have it: the checkout may be reached
# through a symbolic link.
top=$(cd "$(dirname "$0")/.." && pwd -P) || exit 1
jobs=11
fixes=
while :; do
  case $1 in
    -j) jobs=$2; shift 2 ;;
    --fixes) fixes=$2; shift 2 ;;
    *) break ;;
  esac
done
python "$top/script/make_compile_commands.py" > /dev/null || exit 1
mapfile -t files < <(python - "$top" "${1:-.}" <<'P'
import json, os, re, sys
top, pattern = sys.argv[1:]
files = {os.path.realpath(e["file"]) for e in json.load(open("clangd/compile_commands.json"))}
print(*sorted(f for f in files if f.startswith(top + "/lib/") and f.endswith(".cc") and "/lib/swig_rules/" not in f
              and re.search(pattern, f)), sep="\n")
P
)
if [ -z "${files[0]:-}" ]; then
  ls -l compile_commands.json clangd/compile_commands.json
  echo "FAILED: no files of $top/lib match ${1:-.} in $PWD/clangd/compile_commands.json"
  exit 1
fi
out=$(mktemp -d) || exit 1
trap 'rm -rf "$out"' EXIT
[ -z "$fixes" ] || mkdir -p "$fixes" || exit 1
export top out fixes
# shellcheck disable=SC2016
printf '%s\0' "${files[@]}" | xargs -0 -P "$jobs" -I{} bash -c '
  name=$(tr / _ <<< "${1#"$top"/lib/}")
  "$top/script/run_clang_tidy.sh" --quiet ${fixes:+--export-fixes="$fixes/$name.yaml"} "$1" > "$out/$name.txt" 2>&1 ||
    echo "$1" >> "$out/failed"' _ {}
grep -hE ': (warning|error): .*\[[a-z].*\]$|: (fatal )?error: ' "$out"/*.txt | sed "s|^$top/||" | sort -u > "$out/findings"
cat "$out/findings"
n=$(wc -l < "$out/findings")
if [ "$n" -gt 0 ]; then
  echo "FAILED: $n clang-tidy findings in ${#files[@]} files"
  exit 1
elif [ -s "$out/failed" ]; then
  tail -n 3 "$out"/*.txt | head -n 20
  echo "FAILED: clang-tidy didn't run on $(wc -l < "$out/failed") of ${#files[@]} files"
  exit 1
fi
echo "ok: no clang-tidy findings, ${#files[@]} files"
