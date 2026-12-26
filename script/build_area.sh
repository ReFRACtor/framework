#!/bin/sh
# Print the directory that holds the build directories (build-<name>), their
# pixi environments (pixi-env-<name>) and the logs. Every script takes it from
# here, and this from env/Makefile, so there is one setting:
#   - the environment variable FRAMEWORK_BUILD_AREA (an absolute path), or
#   - BUILD_AREA in env/Makefile.local (not committed), for example
#       BUILD_AREA=$(SRC_DIR)/build
#     for builds inside the checkout (.gitignore has /build*), or
#   - without either, ../framework-build beside the checkout.
# A build directory can't be moved: after a change, configure it again.
top=$(cd "$(dirname "$0")/.." && pwd) || exit 1
unset MAKEFLAGS MFLAGS MAKELEVEL BUILD_AREA
exec make -s --no-print-directory -C "$top/env" print-build-area
