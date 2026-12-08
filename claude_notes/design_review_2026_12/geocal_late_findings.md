<!-- Reviewer report, 2026-12-07, for the plan review of that day. What geocal's phases missed and later reviews found, against framework's plan.
     Written by a read-only sub-agent and saved unedited by the lead session. A reviewer's claim is not
     a verified fact: ../architecture_review_2026-12-07.md says which claims the lead checked, and it wins
     where the two differ. -->

# What geocal found after its plan was "done", checked against framework's plan

Framework's plan (`/data2/smythdata/refractor-framework/claude_notes/modernization_plan.md`, "the plan") was synced at geocal `e697b8477` (2026-12-06 12:49). Everything from geocal's fresh review is later and is not in the plan. A grep for `fresh review`, `FORCE_COPY`, `MATRIX_CLOSE`, `NaN`, `verifier`, `global state` and `random order` gives no hit.

All geocal paths below are under `/data2/smythdata/geocal-repo/claude_notes/`. "CQA" is `CODE_QUALITY_ANALYSIS_2.0.md`; "lessons" is `code_quality_followup_lessons_for_framework.md`.

**Most urgent, because FT is running now:**
- Framework has the same test comparison macro that geocal found passes on NaN, empty arrays and mismatched shapes (row 5).
- Framework has the five `FORCE_COPY` `.i` files that the SWIG converter mis-converts (row 2).

## 0. Where geocal stands now

- **Fresh review, 2026-12-06 afternoon:** 188 verified findings and 36 design recommendations (CQA lines 84-97).
- **Lessons note:** it gained a new §8 "From the fresh review" (lines 205-265) in commit `99cde6703`, 13:10. The porting guide moved to §9.
- **Fixes, 2026-12-07:** the maintainer approved group 1.
  - Batch 1, `8ab4aad2d`: the ten 2.0 regressions.
  - Batch 2, `6d846307a`: seven crashes from a plain call.
  - Batch 3 (old wrong results, C++) is uncommitted in geocal's working tree, so a session is live there.
- **Still open:**
  - Group 1: the Python wrong-result fixes, PY1 and PY2, the tests that can't fail (TS1 among them), and the small build items.
  - Groups 2 to 6 of CQA §10: wrappers, design, 19 recorded decisions to look at again.
  - RC8, which waits for rifle, and the Embree plan.
- **geocal's own notes are stale:** `code_quality_followup_handoff.md:12` still says "Nothing from the review is fixed yet", and `README.md:29` says "waiting for the answers". Only `modernization_progress_log.md` is current.

## 1 and 2. What the phases missed, and whether the plan has it

Classes: (a) covered in the right phase; (b) covered but too late; (c) missing; (d) stale or wrong against what geocal says now.

| # | What geocal missed (count) | Found by; why not earlier | What geocal did | In framework's plan |
|---|---|---|---|---|
| 1 | **Regressions made by the 2.0 work itself**: 16 new in 2.0, ten in code (CQA line 92). Four from the binding conversion (NB1, NB3, NB9, NB11), two from fix steps (RC9, RC13), one from the threading phase (IG1), one build (BP1), one notify (SI8), one test (TS21). | Fresh readers with a verifier checking each against `maintain_1.28`. Old-against-new comparisons only cover valid input. Each fix was tested on the one case its finding named. RC9: `close()` added to 3 of 5 overloads while the release note said all raise. RC13: a fix moved a `flush` ahead of the call that range-checked. IG1: "the Phase 8 audit didn't catch it" (`fresh_review_2026_12/implementation_geometry_verify.md:10`). | Batch 1, each with a test. | **(d)** Plan 1931-1933: "About 15 findings were new in 2.0, all in the binding layer and the build, and all of kinds a script over the bindings can close". No longer true: RC9, RC13 and IG1 are library code. Rule 13 (line 240) and FB2 (2023-2031) cover "a fix regresses", which is (a). |
| 2 | **The converter drops `FORCE_COPY` on constructors** (NB3), and binds a `T&` constructor to a temporary (NB9). | Bindings reviewer plus the 1.28 check. Nobody had opened `i_to_nanobind.py` (CQA §11). The getter oracle tests getters, not arguments a constructor keeps. | Converter fixed in geocal's tree only, "not pushed". geocal's plan §12 says "framework depends on it" and to drop `AutoDerivativeRef(T& V, ...)` by hand. | **(c)** Checked here: `lib/Support/{spectral_range,spectral_domain,array_with_unit,auto_derivative,array_ad}.i` use `FORCE_COPY`, and `auto_derivative.i:16` has the constructor. F5 step 0 and step 1 (1570-1598) take the skeleton's converter and rules, which lack the fix. Place it in F5 step 0, and add a SWIG-time test in FT3(g) (line 610): change the caller's array after construction. |
| 3 | **Crashes from a plain Python call**: 7 (RC1, IG3, IG19, IG24, SI3, SI7, NB2), all in 1.28 too. | Readers with a script per suspicion. Phase 10's factories used the first case. RC1 is a sibling of an earlier fix (owner pointer fixed in one class, five copies left). | Batch 2. Two rules-library changes: `override_arg` passes value classes to Python overrides by copy (NB2); a band returned to Python needs `keep_alive`. | FB item 1 (1957) and FT7 (630) cover the method: **(a)**. **(d)** Plan 1913 says "hold `owner = x.weak_from_this().lock()`, not `nb::keep_alive`". geocal's log for batch 2 says "an aliasing `shared_ptr` returned to python is ignored for `enable_shared_from_this` classes; use `keep_alive`". Both are needed. Plan 2582 ("observer callbacks now get the real object, not a copy") should be rechecked against NB2's copy rule (my inference; it bites only for a copyable concrete `T`). |
| 4 | **The incomplete fix**, the commonest pattern: about 15 under CQA theme D (lines 240-254). | Fresh readers comparing siblings. The "search for siblings" rule existed and was still missed. | Lessons §8: grep siblings and overloads, and test each. | **(b)** Only in FB2 (2020, 2030). Fixes already happen in FT and F0 step 9, so it belongs in §1 rules and in the rule 13 reviewer's questions. |
| 5 | **The matrix comparison macro passes on NaN, empty arrays and mismatched shapes** (TS1): 232 sites, 5 comparing empty arrays, 3 of them Jacobian tests. | A reviewer whose area was "the tests as tests"; no earlier phase had one. | Not fixed yet (group 1, question 5). | **(c), urgent.** Framework's macro is the same: `lib/Support/unit_test_support.h:25` is `BOOST_CHECK_LT(max(abs(A - (B))), tol)`, with about 941 uses in 98 test files, plus the `ARRAYAD` forms at lines 32-33. I did not probe which sites compare empty arrays or NaN. Fix and probe before FT3 and FT4 add more. |
| 6 | **Tests with no assertion**: 94 Python tests, 42 run by default (TS5). Also tolerances that can't fail (TS2: 900 times the derivative; TS3; TS4 `or` escapes). | Same reviewer, with five sub-reviewers reading every test file. | A proposed rule: "a test must assert a value that would differ if the code were wrong". Not fixed yet. | Rule 12 (234-239), FT line 413 and FT3(c)'s single derivative helper (600): **(a)** in spirit. No mechanical check: **(c)**, small. A rough AST scan here found 13 of 84 Python test functions with no `assert` or `raises` (helpers not followed). |
| 7 | **Process-wide state.** A smoke test loaded a kernel set for the rest of the pytest worker, flaky one run in five or six (TS21). A suite had no fixture (TS12). Finding 219: the SPICE pool's values depend on load order, 120 m off, silently. | TS21: a random-order run (`pytest-randomly`). 219: rifle's real data; the symptom had been seen one session earlier as "fails only in the full run" and left. Its fix then failed at once on rifle's real lists (finding 220), which frenchpeas lacks. | Ownership model, not a mutex (`spice_kernel_pool_global_state.md`, "Decision"). A debug switch that raises on a state switch. | **(c)** for tests. Statics appear only for thread comments (1333-1336) and F8. Needed in FT: an inventory of state a test can leave behind, a reset fixture, one random-order run, and the rule "passes alone, fails in the full run is a finding". My guess at the inventory: `Logger`, the statics at 1334, Fortran saved state in the RT codes, Lua, environment variables. Rule 12's stand-in clause (237) covers finding 220: **(a)**. |
| 8 | **Wrappers that don't forward**: about a dozen across five interfaces. The fresh review found more in wrappers already swept. | Sweep on 2026-12-06, then the design reviewers. | Open (question 2.1). Position now: "One forwarding base and one test that compares every virtual of a wrapper with the wrapped object is the cure, not a sweep per release" (lessons §8). | **(b)/(d)** FT2 inventory (582) and FB item 8 (1996) plan a sweep at the end. The test fits FT3 as a table-driven conformance test, the forwarding base F1. |
| 9 | **Hand-kept per-class lists**: setters that notify, pickle state, observers on load, trampolines covering every virtual (theme B, old G7, NB11). | Design reviewers set beside the bug reviewers. | Open (group 3). | FT3(f) (608) and FB item 3 (1975) cover part. A test that every setter notifies, and a check of trampoline against virtuals, are **(c)**. The other agent has the design side. |
| 10 | **Guards that pass on empty input** (BP6): three scripts exit 0 on a tree with no files. | Build reviewer ran them on an empty tree. | Open. | Rule 4 (208) and line 854: **(a)** partly. A minimum scanned count and a fixture with a known bad case are **(c)**, for F0 step 5. |
| 11 | **Binding hazards a sweep can find**: a reference to a non-copyable class returned with the default policy (NB1, aborts); a trampoline looking up a name Python can't define (NB11). | Bindings reviewer, who read 45 of 227 binding files. The smoke test reads properties and calls no methods. | Fixed. A sweep calling every zero-argument method was not added ("needs an exclusion list to be safe"). | FB item 7's sweeps (1991-1995) don't list these: **(c)**, for F5. |
| 12 | **Documents.** A release note false for two overloads (RC9), after the fix review had already found twelve such lines. Release notes of 3,642 lines mixing user changes with phase numbers. About 230 `claude_notes/` references and about 150 finding tags in code comments (BP13). | Build and Support reviewers. | Open. | Line-by-line check at FB2 (2036) and FR item 5 (2085): **(a)**. "Comments give the reason, not a finding number" and "release notes keep user changes apart from the record" are **(c)**. Add now, since FT writes `Origin:` tags (fine in tests, not in library comments). |
| 13 | **Packaging leftovers.** Header-only code compiled in (Eigen, Blitz, nanobind) has no licence in the wheel (question 2.4). 12 tests need an optional package and don't skip (TS9). Stale 1.x files left in the prefix (244 `.i` files, CQA line 1086). mdspan undeclared outside pixi (BP1). | Build, tests and Python design reviewers. | BP1 fixed, the rest open. | Wheel licences (1869-1879) cover bundled shared libraries only: **(c)**, small. The optional-package run is tied to the wheel (1878): **(b)**; a "no optional packages" pytest run fits F0 step 5. Review pass 3's fresh-environment install (1884) covers BP1: **(a)**. |
| 14 | The earlier lessons (§1 to §7). | — | — | **(a)**, verified: output arguments (1751), enums, pure virtuals and `_v_` dispatch (1769-1776), session-named tests (403), skips (409), check gaps (861-876), licences and soname (1349), `mkinit` (1805), handoff note (2088). |

## 3. How geocal ran the fresh review

**Structure**
- Ten reviewers: three on design (core abstractions; families and layout; the Python API and downstream use) and seven on bugs, by area (Support and Interface; geometry; rasters and file layers; bindings; Python package; build and packaging; the tests as tests).
- Big areas were split: the geometry reviewer used three forks and the tests reviewer five sub-reviewers (CQA line 1332).
- Four verifiers wrote eight `_verify.md` reports.
- Everything was read-only, with scratch scripts run against the installed package, because another agent owned the build.

**Briefs**
- `fresh_review_2026_12/BRIEF.md`: don't read `claude_notes/`; read whole files; verify each finding by experiment or mark it "suspected"; fixed report format (coverage read/skimmed/not opened, findings, themes, "not findings").
- `fresh_review_2026_12/VERIFY_BRIEF.md`: be adversarial; reproduce crashes and wrong numbers; check `maintain_1.28`; search the notes for an earlier decision; give your own severity.

**What verification changed**
- 10 findings rated high by reviewers became 2.
- About 30 claims were wrong or corrected, four of them the key fact of a recommendation.
- 19 recommendations ran into recorded decisions.
- 25 low findings went unverified (CQA §11).

**Triage**
- The lead wrote one analysis, design first, with the bug catalogue tied to eight themes.
- Then a proposed order (fix now / before 2.0 / later / not worth it) and about 55 one-line questions in six groups, each with a default (CQA §9, §10).
- Fixes run as batches of 7 to 11, one agent in the build directory, each ending in a full check and a commit. Each fix gets a test, a release note line, a log entry and a backport line.

**Model, cost and time**
- The rule is "the strongest model for the reading and the verification" (lessons §8). Which model each reviewer ran on is not recorded.
- No cost is recorded.
- Commit times put the review, verification and write-up inside about 3.5 hours of wall-clock on 2026-12-06 (my inference).
- The recorded estimate for group 1 is about 48 fixes, four or five batches, 10 to 12 hours (handoff lines 16-19).

**What geocal says it would do differently** (lessons §1, §8)
- Plan this review from the start.
- Include design reviewers ("bugs are fine ... but should not be the only thing the review looks at").
- Always verify, let the verifier's word win, and keep a "claims rejected" list.
- Convert output arguments before the bug phase.
- Cure wrappers with one base and one test, not sweeps.

**Against framework's plan**
- Phase FR (2066-2090) has one reading pass by area, grouped findings and a decision sitting.
- It has no verifier pass, no design reviewers, no "don't read the notes" rule, no check against the maintenance branch or the recorded decisions, and no tests-as-tests reviewer.
- Review passes 1 to 3 (1371-1393, 1778-1780, 1881-1885) have the same gaps.
- geocal's first review (2026-12-03: seven readers, no verifier, "Everything else rests on one reader") found about 60 items. The second, three days later, found 188 more.

## 4. Statements in the plan about geocal that are now wrong

- **Lines 18-23, 3076-3079:** "its plan is finished", "Left there: one rifle session ... and the maintainer's own items". The fresh review, the group 1 fix batches, the five unanswered question groups, findings 219 and 220, and the Embree plan all came after.
- **Lines 3108-3111:** "geocal has nothing left that could change what FT does" and "Every lesson geocal recorded for framework is now placed in a phase here". Lessons §8 is unplaced, and rows 2, 5, 6 and 7 above change FT.
- **Line 3103:** "the geocal 2.0 porting guide (lessons §8 ...)". The guide is now §9.
- **Lines 2063, 2070-2071, 3093:** "about 60 items", and the 2026-12-03 analysis's "groups and decision table ... are the form". The form is now the three briefs and the question groups of CQA §10.
- **Lines 1931-1933:** see row 1.
- **Line 1913:** see row 3.
- **Lines 1996-2009:** the wrapper sweep, superseded by row 8.
- **F5 step 1 (1593-1598)** copies "the skeleton's current `cxx_python_rules/`". geocal's copy now holds two fixes the skeleton lacks (NB3 converter, NB2 `override_arg`), both "not pushed". Line 3062's "diff against geocal's" rule covers it if it is applied at a geocal commit at or after `6d846307a`.
