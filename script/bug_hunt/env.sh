# Sourced by the scripts here: the build directories, their environments and
# the scratch directory (from cxx-python-skeleton's script/bug_hunt). Each
# value can be set in the environment instead.
BH_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BH_REPO=$(cd "$BH_DIR/../.." && pwd)
: "${BH_AREA:=$("$BH_REPO/script/build_area.sh")}"
: "${BH_NAME:=release}"            # build-<name> in pixi-env-<name>
: "${BH_WORK:=$BH_AREA/bug_hunt}"  # results, never in the source tree
BH_BUILD=$BH_AREA/build-$BH_NAME
BH_ENV_DIR=$BH_AREA/pixi-env-$BH_NAME
export BH_DIR BH_REPO BH_AREA BH_NAME BH_WORK BH_BUILD BH_ENV_DIR
mkdir -p "$BH_WORK"
# A clean environment (the caller's pixi environment doesn't leak in), inside
# the build's own environment; the BH_* variables are passed on.
bh_run() {
  local v keep=()
  for v in $(compgen -v BH_); do keep+=("$v=${!v}"); done
  env -i HOME="$HOME" USER="$USER" TERM=dumb PATH="$HOME/.pixi/bin:/usr/bin:/bin" \
    "${keep[@]}" pixi run --manifest-path "$BH_ENV_DIR" "$@"
}
# A locale with a decimal comma, built in the scratch directory (most
# machines don't have one installed).
bh_locale() {
  mkdir -p "$BH_WORK/locale"
  [ -d "$BH_WORK/locale/de_DE.UTF-8" ] || localedef -i de_DE -f UTF-8 "$BH_WORK/locale/de_DE.UTF-8"
}
