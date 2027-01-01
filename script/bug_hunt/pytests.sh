#!/bin/bash
# Run the python tests against the installed package of build-$BH_NAME in a
# changed environment, with their own temporary directory (from
# cxx-python-skeleton's kit).
#
#   pytests.sh NAME [pytest arguments]
#
#   BH_COMMA=1           every python process calls setlocale(LC_ALL) with a
#                        locale that has a decimal comma
#   BH_ENV="A=1 B=2"     extra environment (PYTHONDEVMODE=1 MALLOC_PERTURB_=165)
#   BH_TMP="dir name"    name of the temporary directory (a space in the path)
#   BH_TESTS=PATH        the tests (default python/tests; pytest.ini collects only
#                        that directory, elsewhere name the file)
#   BH_JOBS, BH_CPUS     processes (default 4: the configurations take 2 to
#                        3.6 GB each) and cores (default 3-8)
# Results: $BH_WORK/py_NAME/log.txt; prints the summary line.
. "$(dirname "${BASH_SOURCE[0]}")/env.sh"
export BH_OUT=$BH_WORK/py_$1; shift
rm -rf "$BH_OUT"; mkdir -p "$BH_OUT/site"
if [ -n "${BH_COMMA:-}" ]; then
  bh_locale || exit 1
  printf 'import locale\nlocale.setlocale(locale.LC_ALL, "de_DE.UTF-8")\n' > "$BH_OUT/site/sitecustomize.py"
  BH_ENV="LOCPATH=$BH_WORK/locale ${BH_ENV:-}"
fi
export BH_ENV=${BH_ENV:-} BH_TMP=${BH_TMP:-tmp} BH_TESTS=${BH_TESTS:-$BH_REPO/python/tests}
bh_run bash -c '
  source "$BH_ENV_DIR/.pixi/envs/default/setup_fp_env.sh"
  export PYTHONPATH="$BH_OUT/site:$PYTHONPATH" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 $BH_ENV
  cd "$BH_REPO" && taskset -c "${BH_CPUS:-3-8}" python -m pytest -p no:cacheprovider -n "${BH_JOBS:-4}" --basetemp="$BH_OUT/$BH_TMP" -q "$@" "$BH_TESTS"' _ "$@" > "$BH_OUT/log.txt" 2>&1
tail -1 "$BH_OUT/log.txt"
