# Changes refractor-build-supplement needs for framework 2.0 (end of F1, 2026-12-28)

For the refractor-muses session, which keeps the supplement; written at the maintainer's request. The supplement was
only read (at `5e0ef4d`). None of this has been tried in a package build.

**When: only with the commit that moves the `refractor-framework` recipe's pin to a 2.0 revision.** The recipe now pins
`1751bc21`, a 1.x framework, which still needs these settings. Moving the pin also waits for a refractor-muses ported to 2.0.

1. **`muses-package/refractor-framework/scripts/activate.sh` and `deactivate.sh`**: drop `REFRACTOR_INPUT_PATH` with its
   save and restore. The data files are inside the Python package in 2.0, and the variable overrides that; the old
   value, `$CONDA_PREFIX/etc/refractor/input`, no longer exists.
2. **The same two scripts**: drop `REFRACTOR_TEMPLATE_PATH` with its save and restore; the template and its program are
   deleted. `LUA_PATH` stays for now: `etc/refractor/config` is still installed.
3. **`muses-package/refractor-framework/recipe.yaml`**: drop the `sed` on `$PREFIX/cmake/RefractorTargets.cmake` (Linux and
   Darwin branches). The file is now in `lib/cmake/Refractor`, without absolute paths, so the `sed` would fail.
4. **`Makefile` line 1708** (the `$(ENV_DIR)` rule): its `set_env_vars.py` call sets `REFRACTOR_INPUT_PATH` too; drop it.

5. **Environments that already exist** (found by the refractor-muses session, 2026-12-28): `set_env_vars.py` writes the
   variable to `conda-meta/state` in the environment and only adds or replaces values, so an environment updated in
   place to 2.0 keeps the old path after changes 1 to 4. Make it again, or remove the entry from `conda-meta/state`.
   `/data2/smythdata/muses-env2` has it.

That session searched the MUSES repositories it works with and found no other use of the two variables or of
`RefractorTargets.cmake`. Its own list is the supplement's `claude_notes/framework_2.0_changes_todo.md`.

**Check:** build the package, then run framework's `test/sdk_consumer/run.sh` against it. The recipe's `setup_fp_env.sh`
and `extra_for_setup` lines still work and go at F5. Later phases' changes: the supplement table in
`modernization_plan.md`.
