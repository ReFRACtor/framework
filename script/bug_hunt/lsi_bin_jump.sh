#!/bin/bash
# lsi_bin_jump.sh <eps>...: build lsi_bin_jump_test.cc against build-release's test objects and run it for each eps
# at the same time. BH_CASE=low_streams BH_ROWS="1146 1152": the low streams calculation alone.
# Results: $BH_WORK/lsi_bin/<eps>.txt and .log
export BH_NAME=release
. "$(dirname "${BASH_SOURCE[0]}")/env.sh"
mkdir -p "$BH_WORK/lsi_bin"
cd "$BH_AREA/build-release" || exit 1
o=$BH_WORK/lsi_bin/extra.o; p=$BH_WORK/lsi_bin/extra_test
if [ ! "$p" -nt "$BH_DIR/lsi_bin_jump_test.cc" ]; then
compile=$(bh_run ninja -t commands test/test_all | grep 'connor_cost_function_test.cc.o -c' | tail -1)
compile=${compile%% -MD *}
link=$(bh_run ninja -t commands test/test_all | tail -1)
link=${link/-o test\/test_all/$o -o $p}
link=${link/-Wl,--dependency-file=test\/CMakeFiles\/test_all.dir\/link.d/}
printf '%s -o %s -c %s\n' "$compile" "$o" "$BH_DIR/lsi_bin_jump_test.cc" > "$BH_WORK/lsi_bin/build.sh"
# only the link itself, not the steps the build puts after it
printf '%s\n' "${link%% && cd *}" >> "$BH_WORK/lsi_bin/build.sh"
bh_run bash -e "$BH_WORK/lsi_bin/build.sh" || exit 1
fi
tag=${BH_CASE:+$BH_CASE.}${BH_TAG:+$BH_TAG.}
for e in "$@"; do
  BH_EPS=$e BH_OUT=$BH_WORK/lsi_bin/$tag$e.txt bh_run bash -c 'srcdir=$BH_REPO abscodir=${abscodir:-/data2/smythdata/Absco} \
    BH_EPS='"$e"' BH_OUT='"$BH_WORK/lsi_bin/$tag$e.txt"' taskset -c ${BH_CPUS:-3-8} '"$p"' --run_test=bug_hunt_lsi_bin_jump/'"${BH_CASE:-run}" \
    > "$BH_WORK/lsi_bin/$tag$e.log" 2>&1 &
done
wait
