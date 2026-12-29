# Review of the ReFRACtor framework: what holds for every reviewer

The tree is `/data2/smythdata/refractor-framework`, branch `develop_2_0`, at HEAD: a C++23 library (CMake, Boost.Test,
Blitz++, Boost.Serialization) for atmospheric radiative transfer and retrieval, with SWIG python bindings (directors), a
Python package and Fortran RT codes. 2.0 is being made: tests and a bug hunt, then a clean-up phase, are done; next come
design changes that may break the API, then other phases (the bindings become nanobind later). The maintainer wants to
know what a careful new reader finds in the tree **as it is now**.

## Independence
- Read `AGENTS.md` at the top of the repository (conventions, layout) and, if useful, `RELEASE_NOTES_2.0.md` and `README*`.
- **Do not read anything in `claude_notes/`** (earlier analyses, plans, decisions), the other reviewers' reports, the
  assistant's memory files or session transcripts, and don't read the messages of `git log` beyond a line's own history.
  The point is a view that isn't anchored on them. If a code comment points there, take the comment at its word.
- Don't assume something is fine because it looks deliberate, nor wrong because it is unusual: check.

## Read only
- Don't change, stage or commit any file of the repository. Don't run cmake, ninja, make, ctest, the full pytest suite or
  clang-tidy; don't touch the build directories or environments. Start no sub-agents.
- Two other projects are read only too and may be read when a question is "who uses this":
  `/data2/smythdata/refractor-muses` (the main user of framework, Python) and nothing else outside the repository. Don't
  search from `/` or over all of `/data2`.
- Small experiments are wanted, one at a time, only through `/data2/smythdata/framework-build/review_pass1/probe.sh`
  (`probe.sh foo.py`, `probe.sh foo.cc`: runs against the installed debug build, bounds-checked arrays, of this tree; a C++
  file takes about 45 seconds). It waits for a free slot, since others share the machine. Put your files in
  `/data2/smythdata/framework-build/review_pass1/scratch/<your prefix>/`. A probe should finish in about a minute. Loading a
  whole example configuration takes 2 to 4 GB: do it only when nothing smaller answers the question.
- The machine is shared: leave nothing running. `cp`, `mv`, `rm` are aliased interactive (`command cp`, `mv -f`, `rm -f`).
- Generated files are not to be reviewed line by line: `lib/RadiativeTransfer/*_interface*` come from templates in
  `script/rt_interface_generation` (read the templates and a sample of the output). `thirdparty/` is outside code.

## Report
Quality over count. Verify each finding against the code, by experiment where that is cheap, before you write it, and say
how; mark what you couldn't verify "suspected". "Nothing uses X" needs a search of the C++, the `.i` files, the Python
package, Lua, the tests and refractor-muses, and says so. No style points that clang-format, clang-tidy and ruff own. Say
what is good and should be kept.

Write the report to the file named in your prompt, in the form your brief gives. If you can't write the file, put the
report in your final message. Your final message otherwise: the report's path, a judgement in at most five lines, and
the list of titles with severity (or "when"), nothing more.
