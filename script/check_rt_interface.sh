#!/bin/bash
# The RT interface files of lib/RadiativeTransfer are the generator's output
# (plan F1 step 2a).
#
#   script/check_rt_interface.sh [--write] [<top of a source tree>]
#
# Runs script/rt_interface_generation on the Fortran of thirdparty/ into a
# temporary directory and compares with the files in the tree. Exits with 1 if
# any differ. --write puts the new files in the tree instead. Needs python with
# fparser and jinja2, and clang-format (env/linux has them): run it inside the environment.
#
# These files are never edited: change the templates or the scripts, and run
# this with --write (or `ninja rt_interface`).

write=no
if [ "$1" = --write ]; then
  write=yes
  shift
fi
top=$(cd "${1:-$(dirname "$0")/..}" && pwd) || exit 1
gen=$top/script/rt_interface_generation
rt=$top/thirdparty
dest=$top/lib/RadiativeTransfer
out=$(mktemp -d) || exit 1
trap 'rm -rf "$out"' EXIT
mkdir "$out/new"

export PYTHONDONTWRITEBYTECODE=1
pids=()
generate() {
  local script=$1
  shift
  python "$gen/$script" "$@" "$out/new" > "$out/$script.log" 2>&1 || {
    echo "$script failed:"
    tail -n 20 "$out/$script.log"
    return 1
  }
}
generate create_lidort_interface-3.8.py "$rt/lidort-3.8" & pids+=($!)
generate create_vlidort_interface-2.8.py "$rt/vlidort-2.8" & pids+=($!)
generate create_spurr_ms_abstract_interface.py "$rt/lidort-3.8" "$rt/vlidort-2.8" & pids+=($!)
generate create_2stream_interface.py "$rt/2stream" & pids+=($!)
generate create_first_order_interface-1.5.py "$rt/lidort-3.8/lidort_focode" & pids+=($!)
failed=no
for p in "${pids[@]}"; do
  wait "$p" || failed=yes
done
[ "$failed" = no ] || { echo "FAILED: the generator doesn't run"; exit 1; }
# Needs the headers of all of them
python "$gen/mark_overrides.py" "$out/new" || { echo "FAILED: mark_overrides.py"; exit 1; }
# Formatted like the rest of framework (script/format.sh)
clang-format -i "--style=file:$top/.clang-format" "$out"/new/*.h "$out"/new/*.cc || { echo "FAILED: clang-format"; exit 1; }

n=0
bad=0
for f in "$out"/new/*; do
  name=$(basename "$f")
  n=$((n + 1))
  cmp -s "$f" "$dest/$name" && continue
  bad=$((bad + 1))
  if [ "$write" = yes ]; then
    /bin/cp -f "$f" "$dest/$name" || exit 1
    echo "wrote lib/RadiativeTransfer/$name"
  else
    echo "lib/RadiativeTransfer/$name differs from the generator's output:"
    diff "$dest/$name" "$f" | head -n 10
  fi
done
if [ "$write" = yes ]; then
  echo "ok: $n generated files, $bad changed"
elif [ "$bad" -gt 0 ]; then
  echo "FAILED: $bad of $n generated files differ (script/check_rt_interface.sh --write)"
  exit 1
else
  echo "ok: $n generated files are the generator's output"
fi
