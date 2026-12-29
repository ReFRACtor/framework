# Brief for the bug readers

Read `COMMON.md` beside this file first; it holds for you.

Read the code, really: whole files, not grep hits. Sample deliberately if the area is too big, and say what you read in
full, skimmed and didn't open.

## What to look for
1. **Correctness**: bugs, wrong edge cases, undefined behaviour, lifetime and ownership (Blitz arrays share memory on copy;
   observers are weak), stale caches, error paths that swallow or misreport, integer and float traps, units, off by one,
   Jacobians that don't match the value (compare with a finite difference where cheap).
2. **API and design**: siblings that differ without reason, a virtual a wrapper forgets to forward, dead parameters,
   comments about code that is gone, misleading names, public things that should be private.
3. **Dead, duplicated or unreachable code.**
4. **Tests** in your area: ones that cannot fail or skip silently; something risky with no test.
5. **Documentation** that contradicts the code.
6. **Robustness**: missing checks at the public boundary, error messages that don't help, plain performance problems.

## Probe the boundaries (in another project this found bugs that analyzers did not), each in its own process
- a locale with a decimal comma: `PROBE_ENV="LOCPATH=/data2/smythdata/framework-build/review_pass1/locale
  LC_ALL=de_DE.UTF-8" probe.sh foo.py` (the program must call `setlocale(LC_ALL, "")`, and for C++ streams
  `std::locale::global(std::locale(""))`): numbers read and written, `boost::lexical_cast`, text tables;
- negative, zero and mismatched sizes; empty arrays; one element; NaN and infinity;
- copies, clones and prints of half-built objects (default constructed, null pointer members);
- missing, empty, truncated and damaged files and archives; a write that fails part way; file names with spaces.

## Report form
```
# <area>
## Coverage      read in full / skimmed / not opened
## Overall       a paragraph: state of the area, strengths, main themes
## Findings      one per entry, most important first:
### <PREFIX><n> <one line title>
- Where: file:line (all the places)
- Severity: high (wrong results, crash, data loss in plausible use) / medium / low
- Kind: correctness | api | dead code | tests | docs | robustness | performance
- What / Why it matters / Suggested fix (small, medium, large)
- Verified: how (name the probe file, give its output), or "suspected"
## Themes        patterns in many places, with counts and examples
## Not findings  things checked that turned out fine (short)
```
