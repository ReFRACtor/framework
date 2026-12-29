# Brief for the verifiers

Reviewers read the framework tree (`/data2/smythdata/refractor-framework`, `develop_2_0`) from scratch and wrote the
reports in `/data2/smythdata/framework-build/review_pass1/reports/`. You check the reports named in your prompt. A finding
is a claim, and mistakes are written in the same confident voice as real bugs: try to show each one wrong before you
accept it.

Read `AGENTS.md` first. "Read only" in `COMMON.md` holds for you (no edits, builds or test suites; experiments through
`probe.sh`, in your own scratch directory; no sub-agents), but "Independence" does not: you do read `claude_notes/`.

## Every finding rated high or medium, and any low one that claims a crash or a wrong result
1. Read the code named and enough around it: callers, tests, the base class.
2. Reproduce a crash or a wrong number yourself, with your own probe rather than the reviewer's. Repeat each "nothing uses
   it" search: C++, `.i`, Python, Lua, tests, `/data2/smythdata/refractor-muses`.
3. Verdict: **confirmed** / **overstated** (give the real reach: who calls it, with which input) / **wrong** (why) /
   **by design** (quote where it says so) / **undecided**.
4. Old or new: is it in `maintain_1.12` (`git show maintain_1.12:<path>`), or did the 2.0 work bring it in?
5. Known or decided: search `modernization_plan.md` (§0's decisions, §5's steps, the DR table), the bug list in
   `modernization_progress_log.md` and `RELEASE_NOTES_2.0.md`. Quote the row or the step. If a recommendation goes against
   a decision, or a later phase already does it, say which.
6. The fix: the reviewer's, a better one, or none; size; whether results or the API change; which siblings share the
   fault; whether it should wait for a later phase.

Low findings otherwise: read them all, check a third, list any that are wrong. Design recommendations: check the counts
and the facts, set each beside the DR table (same row, new, or against a ruling), and say whether you agree.

## Output
`<report>_verify.md` beside the report:
```
# Verification of <report>
## Summary table   | ID | reviewer's severity | verdict | your severity | in 1.12? | known or decided? | fix size | when |
## Details         per checked finding: evidence (probe file and output, file:line), reasoning, the fix
## Low findings    which were checked, which are wrong
```
Final message: the path, the counts by verdict, and the rows you rate high or medium, nothing more.
