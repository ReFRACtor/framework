# Brief for the design reviewers

Read `COMMON.md` beside this file first; it holds for you.

Others read the tree for bugs. Bugs you trip over are noted (one line each, at the end), but your job is the big picture:
how are the abstractions, the interfaces and the overall design? 2.0 allows breaking changes, so "this would be better
designed differently" is useful if you can say what it costs and who it touches. A later phase replaces SWIG by nanobind:
don't spend time on what exists only because of SWIG beyond naming it.

Read headers first (they are the design), then enough implementations and real uses (tests, the Python configuration
layer, refractor-muses as the real downstream user) to judge how the design works in practice.

1. **The abstractions**: the central concepts; is each one clear idea with one job? Interfaces minimal, or wide with
   optional virtuals and "not implemented" defaults? Which virtuals do most subclasses override, which almost none? Value
   and reference types, const-correctness, who may change what and how others find out (observers, caches), ownership.
2. **Consistency**: do siblings look alike (construction, naming, units, conventions, errors)? One way to do a thing or
   several? Conventions a user must know that the types don't express.
3. **Composition and layering**: `Interface`, `Implementation`, `Support`, `StateMapping`, `RadiativeTransfer`, Python;
   dependencies that go the wrong way; what is hard to extend; what a downstream project writes to add an instrument.
4. **The failure model**: exceptions, what holds after a failure, silent fallbacks.
5. **Cross-cutting mechanisms**: serialization, auto-derivatives, the state vector and its mappings, observers, caching,
   units: applied uniformly? What does a class write to take part, what happens to one that forgets?
6. **The API as a user meets it**: write two or three common tasks as code and count the concepts; what is surprising,
   missing, or exposed that shouldn't be; names and documentation.
7. **Size and shape**: what would you split, merge, rename, delete?

Be concrete: classes, files and lines, counts ("of 23 subclasses, 4 override X"), short examples. Give credit: say which
ideas carry the load and should stay.

## Report form
```
# Design review: <area>
## Coverage          read in full / skimmed / not opened
## The big picture   one page: what the design is, in your words, and your judgement
## Strengths         with the evidence
## Assessment        by topic, with evidence and counts
## Recommendations   numbered, most valuable first:
### <PREFIX><n> <title>
- What and where / Why (what it costs today)
- Proposal, size (small, medium, large), whether it breaks the API, what it touches in refractor-muses
- When: before 2.0 / later / only if cheap
## Not worth changing   odd but right, or wrong but not worth the cost
## Bugs noticed in passing
```
