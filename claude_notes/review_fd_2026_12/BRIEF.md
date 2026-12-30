# Review of a phase of design changes in the ReFRACtor framework

A C++23 library (Blitz++, Boost.Serialization, SWIG python bindings with directors, Python, Lua, Fortran RT codes) for
atmospheric radiative transfer and retrieval. A phase of design changes, which may break the API, has just been written by
one session in one day, mostly by hand. You didn't write it. Find what is wrong with it.

**The code:** the git worktree `/data2/smythdata/framework-build/fd0_framework`, at commit `b8b77d5b`. The changes are
`git log --reverse e00f24bc..b8b77d5b` there (28 commits): read a commit with `git show`, and the resulting files in the
worktree. The state before is `git show e00f24bc:<file>`. (The main tree `/data2/smythdata/refractor-framework` is being
changed and built meanwhile: don't read it.)

**What to look for, in this order:**
1. Bugs: wrong numbers, wrong or missing Jacobians, stale caches, a changed default, dangling or shared data that was
   separate (Blitz arrays share on copy construction and copy elementwise on assignment; `ArrayAd` too), lifetimes, an
   archive from before that no longer reads or reads as something else, a Python override that is no longer called.
2. A change that stops one short: an implementer, overload, sibling class, `.i` file, Lua registration, creator or
   Python director class that needed the same change. List the implementers and check each.
3. What was deleted or moved: does anything still need it (C++, `.i`, Python, Lua in `input/`, and
   `/data2/smythdata/refractor-muses`, the main user, read only)?
4. Tests that don't test what they say, or would pass with the change undone.
5. `RELEASE_NOTES_2.0.md`: a change a user meets that isn't there, or a statement there that isn't true.

**Rules:** read `AGENTS.md` for conventions. Don't read `claude_notes/` or anyone's session files: your view should not be
anchored on the author's reasons; commit messages are fine. Read only: change nothing, build nothing, run no tests or
Python from the project (the build is in use). Start no sub-agents, leave nothing running, don't search from `/` or all of
`/data2`. The generated `*_interface*` files and `thirdparty/` aren't to be reviewed. No style points.

**Report** (your final message, you may not be able to write files): for each finding a title, severity (high: wrong
results or a crash in a use that happens; medium; low), file and line, what goes wrong with which input, and how you
checked it in the code; "suspected" if you couldn't. Quality over count; try to refute each finding yourself first.
Then at most ten lines on what you checked and found right.
