#!/bin/bash
# Write the imports in the __init__.py files of refractor.framework (the block
# between <AUTOGEN_INIT> and </AUTOGEN_INIT>) with mkinit, from each module's
# __all__. Run it in the environment of env/linux, which has mkinit and ruff.
#
#   update_init.sh [--check] [DIR]
#
# --check  write nothing, fail if a file isn't up to date
# DIR      the package (python/refractor/framework of this source tree)
set -u -o pipefail
check=no
if [ "${1:-}" = --check ]; then check=yes; shift; fi
case "${1:-}" in
  -*) sed -n '2,/^set -u/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//' >&2; exit 2 ;;
esac
top=${1:-$(cd "$(dirname "$0")/.." && pwd)/python/refractor/framework}
# The innermost first: an outer one reads the names of its subpackages
packages="input director config executor factory/creator factory heritage/output ."
rc=0
new=$(mktemp) || exit 1
trap 'rm -f "$new"' EXIT
for p in $packages; do
  init=$(realpath "$top/$p")/__init__.py
  if ! mkinit "$(dirname "$init")" --nomods --relative --noall --dry | \
      ruff format --quiet --isolated --line-length 120 --stdin-filename "$init" - > "$new" || [ ! -s "$new" ]; then
    echo "FAILED: mkinit or ruff on $init"
    exit 1
  fi
  if ! cmp -s "$new" "$init"; then
    if [ "$check" = yes ]; then
      diff -u "$init" "$new" | head -40
      rc=1
    else
      cat "$new" > "$init"
      echo "written: $init"
    fi
  fi
done
if [ $rc -ne 0 ]; then
  echo "FAILED: __init__.py files not up to date (script/update_init.sh)"
else
  echo "ok: the __init__.py files are up to date with the modules' __all__"
fi
exit $rc
