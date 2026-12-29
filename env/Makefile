# The framework development environment (pixi), and the CMake build
# directories that use it. See README.md.
# --------------------------------------
# Things the user can change. Put the changes in Makefile.local (not
# committed), or give them on the make line.

# Install the "pixi.lock" set known to work, or solve pixi.toml again for
# the newest packages it allows.
# ---------------------------------------------------------------------------
PIXI_LOCKED=yes
# pixi reads its own PIXI_LOCKED environment variable (true/false), and make
# exports a variable given on its command line, so "make PIXI_LOCKED=no"
# would make pixi fail. Keep ours out of pixi's environment.
unexport PIXI_LOCKED

mkfile_dir := $(dir $(abspath $(lastword $(MAKEFILE_LIST))))
SRC_DIR := $(abspath $(mkfile_dir)..)

# Which environment: empty for the default development environment (linux/),
# or the name of another directory here.
# ---------------------------------------------------------------------------
ENV_NAME=

# Where the environments and the build directories go: one environment per
# build directory, since a build installs into its environment and its tests
# load the installed RT libraries and, in python, the installed
# librefractor.so (test_all loads the build directory's). Two builds sharing one environment would
# each test whichever was installed last. ENV_DIR and BUILD_DIR are named
# after the build: pixi-env-debug and build-debug, pixi-env-release-minimums
# and build-release-minimums, pixi-env-debug-asan (VARIANT=asan) and so on.
# ---------------------------------------------------------------------------
# The directory of the builds, their environments and logs: beside the
# checkout, or wherever a developer prefers (BUILD_AREA=$(SRC_DIR)/build in
# Makefile.local for builds inside the checkout). The environment variable
# FRAMEWORK_BUILD_AREA goes before both. script/build_area.sh gives it to the
# scripts.
BUILD_AREA=$(abspath $(mkfile_dir)../../framework-build)

# The conda channel with the RT packages (lidort, lidort-twostream, vlidort),
# from refractor-build-supplement (git@github.jpl.nasa.gov:refractor/build_supplement.git)
# ---------------------------------------------------------------------------
CONDA_PACKAGE_DIR=$(abspath $(mkfile_dir)../../refractor-build-supplement/muses-conda-channel)

# For "make configure": the build type (Debug or Release), its
# build directory, and the full size ABSCO tables the tests need (empty uses
# the reduced tables in test/unit/data/in/absco).
# ---------------------------------------------------------------------------
BUILD_TYPE=Debug
# A variant of a build type, with its own CMake options: empty, asan
# (AddressSanitizer and UndefinedBehaviorSanitizer), coverage, multiview,
# lua (the Lua compile check, which has its own environment, lua/) or clang16
# (the C and C++ built with clang 22 against gcc 16's libstdc++, its own
# environment clang16/) or oss (the AER OSS classes, with the muses-oss
# package, its own environment oss/) or nobindings (no Python bindings). Other options go in CMAKE_EXTRA.
VARIANT=
BUILD_NAME=$(shell echo $(BUILD_TYPE) | tr A-Z a-z)$(if $(VARIANT),-$(VARIANT))$(if $(ENV_NAME),-$(ENV_NAME))
BUILD_DIR=$(BUILD_AREA)/build-$(BUILD_NAME)
ENV_DIR=$(BUILD_AREA)/pixi-env-$(BUILD_NAME)
ABSCO_DIR=$(MUSES_ABSCO_DIR)
# For VARIANT=oss: the OSS data files its tests read (refractor_test_data,
# beside this repository as refractor-muses' tests expect it)
OSS_DATA_DIR=$(abspath $(mkfile_dir)../../refractor_test_data/OSP/OSS_FM)
CMAKE_EXTRA=

# Build LIDORT, VLIDORT and 2stream from thirdparty/ (yes), or use the
# environment's conda packages (no). Temporary: since the rifle merge of
# 2026-11-23 thirdparty/ is newer than the packages. Back to "no" once the
# packages are rebuilt.
# ---------------------------------------------------------------------------
BUILD_THIRDPARTY_RT=yes

# Include a Makefile.local to override things, if found
# ---------------------------------------------------------------------------

-include $(mkfile_dir)Makefile.local
ifneq ($(FRAMEWORK_BUILD_AREA),)
  BUILD_AREA:=$(FRAMEWORK_BUILD_AREA)
endif

# ---------------------------------------------------------------------------
# Past this point are the rules, shouldn't need to modify these
# ---------------------------------------------------------------------------

# A variant that needs packages the other builds must not have names its own
# environment directory here (lua/: a build that finds luabind turns
# HAVE_LUA on).
VARIANT_ENV_lua=lua
VARIANT_ENV_clang16=clang16
VARIANT_ENV_oss=oss
VARIANT_ENV:=$(VARIANT_ENV_$(VARIANT))

ifneq '$(ENV_NAME)' ''
  ifneq '$(VARIANT_ENV)' ''
    $(error VARIANT=$(VARIANT) has its own environment ($(VARIANT_ENV)/): don't give ENV_NAME with it)
  endif
  PIXI_LOCK_DIR:=$(mkfile_dir)$(ENV_NAME)
else ifneq '$(VARIANT_ENV)' ''
  PIXI_LOCK_DIR:=$(mkfile_dir)$(VARIANT_ENV)
else
  PIXI_LOCK_DIR:=$(mkfile_dir)linux
endif

# A manifest without a lock file is solved for the newest packages when its
# environment is made (a canary, newest/); check-env then compares only the
# manifest.
ifeq '$(wildcard $(PIXI_LOCK_DIR)/pixi.lock)' ''
  PIXI_LOCKED=no
endif

# pixi and cmake run from a clean environment, so an activated environment
# (muses-env, say) in the calling shell can't leak its flags into the build.
PIXI_BIN_DIR:=$(dir $(shell command -v pixi))
CLEAN_ENV=env -i HOME="$(HOME)" USER="$(USER)" TERM="$(TERM)" PATH="$(PIXI_BIN_DIR):/usr/bin:/bin"

$(ENV_DIR)/pixi.toml: $(PIXI_LOCK_DIR)/pixi.toml
	sed s"|fake-muses-conda-channel|$(CONDA_PACKAGE_DIR)|"g $< > $@

$(ENV_DIR)/pixi.lock: $(PIXI_LOCK_DIR)/pixi.lock
	sed s"|fake-muses-conda-channel|$(CONDA_PACKAGE_DIR)|"g $< > $@

ifeq '$(PIXI_LOCKED)' 'yes'
PIXI_FILE_INSTALL= $(ENV_DIR)/pixi.toml $(ENV_DIR)/pixi.lock
PIXI_FILE_DEPEND=$(PIXI_LOCK_DIR)/pixi.toml $(PIXI_LOCK_DIR)/pixi.lock
PIXI_INSTALL_COMMAND= $(CLEAN_ENV) pixi install --frozen --manifest-path $(ENV_DIR)
else
# Unlocked: solve pixi.toml for the newest packages it allows.
PIXI_FILE_INSTALL= $(ENV_DIR)/pixi.toml
PIXI_FILE_DEPEND=$(PIXI_LOCK_DIR)/pixi.toml
PIXI_INSTALL_COMMAND= $(CLEAN_ENV) pixi install --manifest-path $(ENV_DIR)
endif

VARIANT_OPTIONS_=
VARIANT_OPTIONS_asan=-DREFRACTOR_SANITIZERS=ON
VARIANT_OPTIONS_coverage=-DREFRACTOR_COVERAGE=ON
# VLIDORT with 5 viewing zenith angles and 5 relative azimuths, the least that runs every multi-view test
# (multi_view_built() in the C++ tests, require_multi_view in python); test/unit/expected_skips/multiview.txt
VARIANT_OPTIONS_multiview=-DVLIDORT_MAX_USER_VZANGLES=5 -DVLIDORT_MAX_USER_RELAZMS=5 -DREFRACTOR_TEST_VARIANT=multiview
# The Lua compile check (plan F0 step 2, section 15.6): lua/'s environment has
# lua and luabind, and these make sure CMake takes them, not a system Lua.
VARIANT_OPTIONS_lua=-DLUABIND_ROOT_DIR=$$CONDA_PREFIX -DLUA_INCLUDE_DIR=$$CONDA_PREFIX/include -DLUA_LIBRARY=$$CONDA_PREFIX/lib/liblua.so
# The clang configuration (plan F0 step 5): conda-forge's clang drivers named
# for the target (x86_64-conda-linux-gnu-clang++) read a config file next to
# them that gives the environment's sysroot, include directory and rpath, and
# they find conda's gcc 16 (libstdc++) beside them, so they need no wrapper
# script. Only CMake is given them: CC and CXX stay conda's gcc, because
# conda's pkg-config wrapper runs "$$CC -print-sysroot", which clang doesn't
# know, and would then add the system's .pc files. The Fortran stays
# gfortran.
VARIANT_OPTIONS_clang16=-DCMAKE_C_COMPILER=$$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-clang -DCMAKE_CXX_COMPILER=$$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-clang++
# The AER OSS classes (plan F0 step 2a): oss/'s environment has the muses-oss
# package (liboss.so and its Fortran modules), which FindOSS.cmake finds there.
VARIANT_OPTIONS_oss=-DREFRACTOR_OSS=ON -DOSS_DIR=$$CONDA_PREFIX -DOSS_DATA_DIR=$(OSS_DATA_DIR) -DREFRACTOR_TEST_VARIANT=oss
# The C++ library alone, without the Python bindings
VARIANT_OPTIONS_nobindings=-DBUILD_PYTHON_BINDING=OFF
ifeq '$(filter $(VARIANT),asan coverage multiview lua clang16 oss nobindings)$(VARIANT)' '$(VARIANT)'
  ifneq '$(VARIANT)' ''
    $(error Unknown VARIANT "$(VARIANT)": use asan, coverage, multiview, lua, clang16, oss, nobindings or nothing)
  endif
endif

# An environment is made when it is missing, and never deleted here: each
# holds a build's install, and make's time stamps change when git rewrites
# the committed files (a merge, a stash). Deleting is recreate-env's job.
$(ENV_DIR):
	mkdir -p $(ENV_DIR)
	$(MAKE) -f $(mkfile_dir)Makefile $(PIXI_FILE_INSTALL)
	$(PIXI_INSTALL_COMMAND)

.PHONY: recreate-env update-env create-env check-env update-lock configure print-build-area

# For the scripts (script/build_area.sh)
print-build-area:
	@echo $(BUILD_AREA)

# Recreate the environment and its build directory, deleting both: objects
# compiled against the old packages aren't seen as stale by ninja.
# ------------------------------------------------------------
recreate-env:
	-rm -rf $(ENV_DIR)
	@echo "Deleting $(BUILD_DIR), which was built against the old environment"
	-rm -rf $(BUILD_DIR)
	$(MAKE) -f $(mkfile_dir)Makefile create-env

# Update one build's environment in place (to the lock, or with
# PIXI_LOCKED=no to the newest packages; then "make update-lock" once the
# build and tests pass, and "make update-env BUILD_TYPE=..." for the other
# builds). Run ninja in the build directory before any test afterwards: the
# update can put a conda RT library back over the one built from thirdparty/.
# ------------------------------------------------------------
update-env:
	-rm -f $(ENV_DIR)/pixi.toml $(ENV_DIR)/pixi.lock
	$(MAKE) -f $(mkfile_dir)Makefile $(PIXI_FILE_INSTALL)
	$(PIXI_INSTALL_COMMAND)

# Create the environment if missing
# ------------------------------------------------------------
create-env: $(ENV_DIR)

# Stop if the environment's manifest or lock isn't the committed one
# ------------------------------------------------------------
check-env: create-env
	@for f in $(notdir $(PIXI_FILE_INSTALL)); do \
	  sed s"|fake-muses-conda-channel|$(CONDA_PACKAGE_DIR)|"g $(PIXI_LOCK_DIR)/$$f | \
	    cmp -s - $(ENV_DIR)/$$f || { echo "$(ENV_DIR)/$$f differs from $(PIXI_LOCK_DIR)/$$f:" \
	    "run update-env (in place) or recreate-env (deletes the environment and $(BUILD_DIR))"; exit 1; }; \
	done

# Copy the environment's manifest and lock back here
# ------------------------------------------------------------
update-lock:
	@test -f "$(PIXI_LOCK_DIR)/pixi.lock" || { echo "$(PIXI_LOCK_DIR) has no lock, on purpose (the canary)"; exit 1; }
	@for f in pixi.toml pixi.lock; do \
	  test -s "$(ENV_DIR)/$$f" || { echo "$(ENV_DIR)/$$f is missing or empty: is it the right BUILD_TYPE and VARIANT?"; exit 1; }; \
	done
	@for f in pixi.toml pixi.lock; do \
	  sed "s|$(CONDA_PACKAGE_DIR)|fake-muses-conda-channel|g" "$(ENV_DIR)/$$f" > "$(PIXI_LOCK_DIR)/$$f.new" && \
	    mv -f "$(PIXI_LOCK_DIR)/$$f.new" "$(PIXI_LOCK_DIR)/$$f" || { rm -f "$(PIXI_LOCK_DIR)/$$f.new"; exit 1; }; \
	done

# Have git diff, show and log -p say what changed in the HDF5 files kept in
# LFS (diff=lfs in .gitattributes), with this environment's python. Writes to
# this clone's .git/config; undo: git config --remove-section diff.lfs
# ------------------------------------------------------------
.PHONY: git-hdf5-diff
git-hdf5-diff: check-env
	git -C $(SRC_DIR) config diff.lfs.textconv \
	  "'$(ENV_DIR)/.pixi/envs/default/bin/python' '$(SRC_DIR)/script/hdf5_summary.py'"

# Write the generated imports of the python package's __init__.py files, from
# the modules' __all__ (script/update_init.sh)
# ------------------------------------------------------------
.PHONY: update-init
update-init: check-env
	$(CLEAN_ENV) pixi run --manifest-path $(ENV_DIR) bash $(SRC_DIR)/script/update_init.sh

# Configure a CMake build directory that installs into the environment.
# Then: cd $(BUILD_DIR) && pixi run --manifest-path $(ENV_DIR) ninja all install
# ------------------------------------------------------------
configure: check-env
	mkdir -p $(BUILD_DIR)
	cd $(BUILD_DIR) && $(CLEAN_ENV) pixi run --manifest-path $(ENV_DIR) bash -c '\
	  cmake $(SRC_DIR) -G Ninja -DCMAKE_BUILD_TYPE=$(BUILD_TYPE) \
	  -DCMAKE_INSTALL_PREFIX=$$CONDA_PREFIX -DCMAKE_INSTALL_LIBDIR=lib \
	  -DCMAKE_MAKE_PROGRAM=$$CONDA_PREFIX/bin/ninja \
	  -DPython3_EXECUTABLE=$$CONDA_PREFIX/bin/python \
	  -DBOOST_ROOT=$$CONDA_PREFIX -DGSL_ROOT_DIR=$$CONDA_PREFIX -DBLITZ_DIR=$$CONDA_PREFIX \
	  -DLIDORT_DIR=$$CONDA_PREFIX -DVLIDORT_DIR=$$CONDA_PREFIX -DTWOSTREAM_DIR=$$CONDA_PREFIX \
	  $(if $(filter yes,$(BUILD_THIRDPARTY_RT)),-DBUILD_LIDORT=ON -DBUILD_VLIDORT=ON -DBUILD_TWOSTREAM=ON) \
	  $(if $(ABSCO_DIR),-DABSCO_DIR=$(ABSCO_DIR)) $(VARIANT_OPTIONS_$(VARIANT)) $(CMAKE_EXTRA)'
