# Review of `maintain_1.12` before it is pushed: brief for the readers

**Goal.** The maintenance branch of a C++/SWIG/Python/Fortran retrieval framework got about 129 bug fixes copied back
from its development branch. Find what is wrong with the copies before users get them. You wrote none of it.

* 1.12 tree (worktree): `/data2/smythdata/refractor-framework-1.12`, branch `maintain_1.12`; the ports are
  `87ebc1d9..58cd57cf`. The code before them: `git show 87ebc1d9:<path>`.
* 2.0 tree: `/data2/smythdata/refractor-framework`, branch `develop_2_0`. Same git repository, so
  `git show <2.0 commit> -- <path>` works from either tree.
* Rows: `/tmp/claude-1000/s/639148413652/scratchpad/review_rows.txt`: bug number, the 2.0 fix commit ("?" where it isn't
  recorded as a hash: find it with `git log develop_2_0 -S'...' -- <path>`), the 1.12 commit and any limit of its scope.
* The downstream user: `/data2/smythdata/refractor-muses/python` (its source, not a copy installed in an environment).

**Differences that are meant:** 1.12 is C++14 and still has `clone()`, `print(std::ostream&)`, `#ifdef
FP_HAVE_BOOST_SERIALIZATION`, Lua, `boost::shared_ptr`. 2.0 is C++23. "Only"/"left out" in a row's scope is decided.

**For each change in your area, compare it with its 2.0 fix and ask:**
1. Is a piece missing: a hunk, a sibling (another overload, a class that copied the pattern, the `.i` file, the Lua
   registration), a test, a line in a `CMakeLists.txt`?
2. Is a hand-resolved conflict or a C++14 rewrite wrong or different from 2.0's behaviour?
3. Did it bring in something that isn't part of the fix, or that relies on 2.0 code 1.12 doesn't have?
4. Does it break a caller 1.12 has and 2.0 doesn't, or refractor-muses (signature, new exception, archive that no longer
   loads, Python name)?
5. Does a result, an exception or a file change that `RELEASE_NOTES_1.12.md` doesn't say, or is something there untrue?
6. Can the new test fail? Does it test the fix, or only that the code runs?
Bugs in the fix itself, on both branches, count too; say so. Also say what you think of the change as a whole: is
anything here too big a change for a maintenance branch?

**Rules.** Read only: change nothing in either tree or in git (no checkout, stash, fetch, commit). Don't build, don't
run the test suites, don't start pytest or ninja: another job is using the machine. A small script in a scratch
directory of your own (`mktemp -d`) that takes seconds is fine. Don't read `claude_notes/` in the 2.0 tree, so that
earlier conclusions don't steer you; the row list is all you need from it. Don't search from `/` or over all of `/data2`.
Don't start agents of your own. Leave no process running.

**Report** (in your reply; it is saved unedited):
* What you read in full, skimmed, and did not open.
* Findings, most serious first. Each: a short title; severity (high: wrong result, crash or broken caller for a real
  user; medium; low); `file:line` in the 1.12 tree; what happens, with the input that causes it; the 2.0 side; how you
  checked it, or "suspected" if you didn't; whether 2.0 has it too; the fix you suggest.
* Themes, if several findings have one cause.
* "Not findings": things that looked wrong and are right, with the reason, so nobody looks again.
No finding is a fine result: don't pad the list.
