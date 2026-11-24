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

# Where the environments and the build directories go
# ---------------------------------------------------------------------------
BUILD_AREA=$(abspath $(mkfile_dir)../../framework-build)
ifeq '$(ENV_NAME)' ''
ENV_DIR=$(BUILD_AREA)/pixi-env
else
ENV_DIR=$(BUILD_AREA)/pixi-env-$(ENV_NAME)
endif

# The conda channel with the RT packages (lidort, lidort-twostream, vlidort),
# from refractor-build-supplement (git@github.jpl.nasa.gov:refractor/build_supplement.git)
# ---------------------------------------------------------------------------
CONDA_PACKAGE_DIR=$(abspath $(mkfile_dir)../../refractor-build-supplement/muses-conda-channel)

# For "make configure": the build type (Debug, Release or ReleaseFast), its
# build directory, and the full size ABSCO tables the tests need (empty uses
# the reduced tables in test/unit/data/in/absco).
# ---------------------------------------------------------------------------
BUILD_TYPE=Debug
BUILD_DIR=$(BUILD_AREA)/build-$(shell echo $(BUILD_TYPE) | tr A-Z a-z)$(if $(ENV_NAME),-$(ENV_NAME))
ABSCO_DIR=$(MUSES_ABSCO_DIR)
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

# ---------------------------------------------------------------------------
# Past this point are the rules, shouldn't need to modify these
# ---------------------------------------------------------------------------

ifneq '$(ENV_NAME)' ''
  PIXI_LOCK_DIR:=$(mkfile_dir)$(ENV_NAME)
else
  PIXI_LOCK_DIR:=$(mkfile_dir)linux
endif

# A manifest without a lock file is solved every time (a canary).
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

$(ENV_DIR): $(PIXI_FILE_DEPEND)
	-rm -rf $(ENV_DIR)
	mkdir -p $(ENV_DIR)
	$(MAKE) -f $(mkfile_dir)Makefile $(PIXI_FILE_INSTALL)
	$(PIXI_INSTALL_COMMAND)

.PHONY: recreate-env update-env create-env update-lock configure

# Recreate the environment, deleting it if already there
# ------------------------------------------------------------
recreate-env:
	-rm -rf $(ENV_DIR)
	$(MAKE) -f $(mkfile_dir)Makefile create-env

# Update the environment in place (to the lock, or with PIXI_LOCKED=no to the
# newest packages; then "make update-lock" once the build and tests pass)
# ------------------------------------------------------------
update-env:
	-rm -f $(ENV_DIR)/pixi.toml $(ENV_DIR)/pixi.lock
	$(MAKE) -f $(mkfile_dir)Makefile $(PIXI_FILE_INSTALL)
	$(PIXI_INSTALL_COMMAND)

# Create the environment, if needed or out of date
# ------------------------------------------------------------
create-env: $(ENV_DIR)

# Copy the environment's manifest and lock back here
# ------------------------------------------------------------
update-lock:
	sed "s|$(CONDA_PACKAGE_DIR)|fake-muses-conda-channel|"g $(ENV_DIR)/pixi.toml > $(PIXI_LOCK_DIR)/pixi.toml
	sed "s|$(CONDA_PACKAGE_DIR)|fake-muses-conda-channel|"g $(ENV_DIR)/pixi.lock > $(PIXI_LOCK_DIR)/pixi.lock

# Configure a CMake build directory that installs into the environment.
# Then: cd $(BUILD_DIR) && pixi run --manifest-path $(ENV_DIR) ninja all install
# ------------------------------------------------------------
configure: create-env
	mkdir -p $(BUILD_DIR)
	cd $(BUILD_DIR) && $(CLEAN_ENV) pixi run --manifest-path $(ENV_DIR) bash -c '\
	  cmake $(SRC_DIR) -G Ninja -DCMAKE_BUILD_TYPE=$(BUILD_TYPE) \
	  -DCMAKE_INSTALL_PREFIX=$$CONDA_PREFIX -DCMAKE_INSTALL_LIBDIR=lib \
	  -DCMAKE_MAKE_PROGRAM=$$CONDA_PREFIX/bin/ninja \
	  -DPython3_EXECUTABLE=$$CONDA_PREFIX/bin/python \
	  -DBOOST_ROOT=$$CONDA_PREFIX -DGSL_ROOT_DIR=$$CONDA_PREFIX -DBLITZ_DIR=$$CONDA_PREFIX \
	  -DLIDORT_DIR=$$CONDA_PREFIX -DVLIDORT_DIR=$$CONDA_PREFIX -DTWOSTREAM_DIR=$$CONDA_PREFIX \
	  $(if $(filter yes,$(BUILD_THIRDPARTY_RT)),-DBUILD_LIDORT=ON -DBUILD_VLIDORT=ON -DBUILD_TWOSTREAM=ON) \
	  $(if $(ABSCO_DIR),-DABSCO_DIR=$(ABSCO_DIR)) $(CMAKE_EXTRA)'
