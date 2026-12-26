#!/bin/sh
# Run clang-tidy from a build's pixi environment on files of framework.
#
#   cd ../framework-build/build-debug
#   pixi run --manifest-path ../pixi-env-debug bash -c \
#     'python <srcdir>/script/make_compile_commands.py &&
#      <srcdir>/script/run_clang_tidy.sh <srcdir>/lib/Support/foo.cc ...'
#
# The checks are those of .clang-tidy. Extra arguments are passed to clang-tidy
# (--checks=-*,modernize-use-nullptr for one check). script/lint.sh runs it on
# all of framework's files. It reads the compile
# commands script/make_compile_commands.py writes in clangd/ of the build
# directory: those already have what the conda clang needs to parse code
# built for the conda gcc (--gcc-install-dir and --sysroot of the conda gcc,
# so clang doesn't take a newer gcc of the host, whose headers need a newer
# glibc than the conda sysroot's; and a shim for blitz/llvm/bzconfig.h,
# which conda-forge's blitz doesn't have). Rerun that script after adding
# files or changing flags.
#
# Added here, for compile lines made for gcc:
#  * -Wno-error: don't lint from a -Werror build (REFRACTOR_WERROR) as it is:
#    clang turns gcc-only warning flags and Boost.Test's __COUNTER__ into
#    errors (geocal, plan F0 step 5);
#  * -Wno-unknown-warning-option, for gcc's warning flags;
#  * -Wno-c2y-extensions, which clang 22 needs for the Boost.Test files.
# clang's builtin headers (stddef.h, the intrinsics) come from the "clang-22"
# conda package (in env/linux), not clang-tools. Don't run it over the whole
# tree beside a build: it is as heavy as one. Adapted from geocal's and the
# skeleton's script/run_clang_tidy.sh.
set -e
: "${CONDA_PREFIX:?run inside the pixi environment}"
if ! ls "$CONDA_PREFIX"/lib/clang/*/include/stddef.h > /dev/null 2>&1; then
  echo "run_clang_tidy.sh: clang's builtin headers are missing; add the \"clang-22\" package (same version as clang-tools) to the pixi env" >&2
  exit 1
fi
if [ ! -f clangd/compile_commands.json ]; then
  echo "run_clang_tidy.sh: no clangd/compile_commands.json here: run from a build directory, after script/make_compile_commands.py" >&2
  exit 1
fi
exec clang-tidy -p clangd \
  --extra-arg=-Wno-error \
  --extra-arg=-Wno-unknown-warning-option \
  --extra-arg=-Wno-c2y-extensions "$@"
