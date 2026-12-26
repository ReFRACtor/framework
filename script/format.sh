#!/bin/bash
# Format framework's own C++ with clang-format (.clang-format, the options
# shared with cxx-python-skeleton and geocal).
#
#   script/format.sh [--check] [<top of a source tree>]
#
# --check changes nothing and exits with 1 if a file isn't formatted. Needs
# the pinned clang-format of env/linux: another version formats differently,
# so run it inside the environment (ninja format, ninja format-check).
# Only lib/ and test/, without what .clang-format-ignore names. Lua
# registrations are inside "// clang-format off".
check=no
if [ "$1" = --check ]; then
  check=yes
  shift
fi
top=$(cd "${1:-$(dirname "$0")/..}" && pwd) || exit 1
cd "$top" || exit 1
mapfile -t files < <(git ls-files 'lib/*.cc' 'lib/*.h' 'test/*.cc' 'test/*.h' | grep -v '^lib/Support/boost/')
[ "${#files[@]}" -gt 0 ] || { echo "FAILED: no files found in $top"; exit 1; }
if [ "$check" = no ]; then
  printf '%s\0' "${files[@]}" | xargs -0 -P 6 -n 40 clang-format -i || exit 1
  echo "ok: ${#files[@]} files formatted"
  exit 0
fi
bad=$(printf '%s\0' "${files[@]}" | xargs -0 -P 6 -n 40 clang-format --dry-run -Werror 2>&1)
rc=$?
if [ "$rc" -ne 0 ] || [ -n "$bad" ]; then
  names=$(grep -oE '^[^: ]+:[0-9]+:[0-9]+: error' <<< "$bad" | cut -d: -f1 | sort -u)
  [ -n "$names" ] && head -n 20 <<< "$names" || head -n 5 <<< "$bad"
  echo "FAILED: $(grep -c . <<< "$names") of ${#files[@]} files aren't formatted (ninja format)"
  exit 1
fi
echo "ok: ${#files[@]} files are formatted"
