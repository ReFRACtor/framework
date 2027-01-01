#!/bin/bash
# Run a python probe with the installed package of build-$BH_NAME and the
# tests' support modules, on the cores BH_CPUS (default 3-8):
#   run_probe.sh PROBE.py [arguments]
. "$(dirname "${BASH_SOURCE[0]}")/env.sh"
probe=$(realpath "$1"); shift
pre=
[ -f "$BH_BUILD/test/pytest_wrap.sh" ] && pre=$(sed -n '/^export \(LD_PRELOAD\|ASAN\|UBSAN\|LSAN\)/p; /^# options, only in/,/^# No __pycache__/p' "$BH_BUILD/test/pytest_wrap.sh")
bh_run bash -c "
  source '$BH_ENV_DIR/.pixi/envs/default/setup_fp_env.sh'
  # the full ABSCO tables, which some builds are not set up with
  export abscodir='${BH_ABSCO:-/data2/smythdata/Absco}'
  export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
  export PYTHONPATH=\$PYTHONPATH:$BH_REPO/python/tests\${BH_EXTRA_PYTHONPATH:+:\$BH_EXTRA_PYTHONPATH}
$pre
  cd '$BH_WORK' && exec taskset -c \${BH_CPUS:-3-8} python '$probe' \"\$@\"" _ "$@"
