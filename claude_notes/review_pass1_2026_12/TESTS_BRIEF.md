# Brief for the reviewer of the tests as tests

Read `COMMON.md` beside this file first; it holds for you.

The tests are the subject, not the code: C++ in `lib/*/*_test.cc` with their fixtures, `test/` (the driver, the wrappers,
the comparison headers, the full tests, the SDK consumer), Python in `python/tests`. Would these tests notice if the code
broke? Look for:

- tests that can't fail: no assertion, a comparison that compares nothing (empty arrays, a macro that swallows a shape
  difference), a tolerance larger than the value, a caught exception that passes for any reason;
- tests that assert the code's own output (expected values written by the same code, with no other source), and where an
  independent check exists or would be cheap (finite difference, closed form, another implementation);
- tests of a double instead of the class; tests that skip silently, or that never run in any configuration;
- order dependence, shared global state, files written where another test reads, dependence on the machine;
- `expected failure` or known-problem marks whose reason is gone;
- risky behaviour with no test at all; the shared helpers (fixtures, comparison macros, golden files), read closely.

Prove it where cheap: take a copy of a test into your scratch directory and break the value or the input to see whether it
notices. Don't edit the tree.

Use the report form of `BRIEF.md` (prefix T), with a table of counts by kind of problem, a list of the ten tests or gaps
most worth the work, and what is well done.
