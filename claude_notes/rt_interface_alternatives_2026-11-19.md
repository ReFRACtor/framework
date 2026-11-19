# Alternatives to the generated LIDORT/VLIDORT interface code

2026-11-19. Planning only: nothing in the code was changed. This bears on Q19 of `modernization_plan.md`
(regenerate or hand-maintain the interface files), which stays open.

## 1. What has to be solved

LIDORT 3.8 and VLIDORT 2.8 are called through nested Fortran derived types that are not `bind(C)`. The present
code (`lidort_interface_*`, `vlidort_interface_*`, `spurr_interface_*`, about 66k lines) gives C++ and Python a
getter and setter for every field of every type, a wrapper for every master routine, and a binary dump of the
whole state for serialization.

Measured here on 2026-11-19:

| Fact | Value |
|---|---|
| Fields with generated accessors | 340 (LIDORT), 349 (VLIDORT), in 46 and 49 classes |
| Distinct fields the hand-written C++ drivers touch | about 95 |
| Field kinds in the LIDORT type definitions | real scalars and fixed-size arrays, default `logical` (103), `integer`, 14 `character(len=N)` fields, 29 nested types. No allocatable or pointer components |
| Python use of field access in framework | `Lidort_Pars.instance().maxmoments_input` in `factory/creator/rt.py`; a test script sets nine fields |
| Python use downstream | `refractor/muses/refractor_fm_object_creator.py` sets seven `lidort_modin` flags and `ts_earth_radius` through `rt_driver.lidort_interface` |
| `write_fortran_file` used outside serialization | one test (`lidort_driver_test.cc`) |
| Where LIDORT comes from | conda packages `lidort 3.8`, `vlidort 2.8.3`; the sources are also in `thirdparty/` |

Three requirements follow, and the alternatives differ in which they keep:

1. The C++ drivers set and read about 95 fields per solver and call the masters.
2. Python (refractor-muses) reaches fields the drivers do not set. Today that is any field.
3. The Fortran state survives serialization.

Fortran has no reflection, and the standard gives C no view of a derived type that is not `bind(C)`. So every
approach is one of these: (a) per-field glue code written by a tool or by hand, (b) the types made visible to C
by changing or mirroring their layout, or (c) a narrower boundary that keeps the types on the Fortran side.

## 2. Third-party tools

None does this job. Most go the other way or stop at Python.

| Tool | What it does | Fit |
|---|---|---|
| Shroud (LLNL, 0.14) | Wraps C and C++ libraries for Fortran and Python from a YAML description | Wrong direction |
| SWIG-Fortran (ORNL) | Generates Fortran interfaces to C++ | Wrong direction |
| FortWrap (2.3) | Parses Fortran, writes C++ proxy classes. A derived type becomes an opaque handle, and procedures taking it become methods | Right direction, but it wraps procedures, not components. LIDORT has no accessor routines, so the per-field Fortran would still have to be written. Small single-author project, gfortran only |
| f90wrap | Fortran to Python through f2py, with derived types as opaque handles and generated component accessors | Python only. The consumers here are C++ drivers. It also adds an f2py build step |
| gfort2py | Python `ctypes` access that reads gfortran `.mod` files to learn type layouts | Python only, tied to gfortran's `.mod` format |
| f2py | Fortran to Python | No derived types |
| `gfortran -fc-prototypes` | Writes a C header from `bind(C)` types and procedures | Useful only if the types are made `bind(C)` (option C below) |
| `ISO_Fortran_binding.h` (F2018) | C descriptors for assumed-shape arrays | Could replace the hand-rolled shape fields; removes no per-field code |
| stfc `fparser` (0.2.x on PyPI) | Maintained Fortran 2003/2008 parser, descended from the F2PY one | Not a wrapper, but a replacement for the uninstallable parser the present generator needs |

The direction of each tool is from its documentation. Two things are from memory and search snippets only and
should be checked before relying on them: that FortWrap gives no component access, and the current version
numbers.

So the in-house generator in `../rt_interface_generation` is not a reinvention of something available: it is
the tool a search for one would hope to find, built for C++ instead of Python. The real choices are design
choices.

## 3. The approaches

### A. Keep the present design and files

What Q19 (a) says now: the files are source, edited by hand.

* For: nothing to do; tested; all three requirements met; muses unaffected.
* Against: 66k lines to carry through every modernization step (nanobind in place of `.i`, `std::shared_ptr`,
  warnings); a LIDORT upgrade means hand-editing or reviving the generator; serialization goes through a
  temporary file.

### B. Keep the design, repair the generator, and make its output small

Move the generator into this repository, replace the F2PY G3 parser with stfc `fparser`, and write nanobind
instead of SWIG. Then change what it emits: one table line per field (type, rank, name) in place of thirty
lines of accessor, print, size check and binding, with one C++ template or macro expanding the table. The
Fortran side can shrink the same way but less, since each field still needs its `c_loc` statement.

* For: keeps all three requirements and the driver code as it is; a LIDORT upgrade is a rerun; the
  modernization edits a few templates instead of 66k lines; compile time of the bindings drops.
* Against: real work on a generator last touched in 2023 (the parser swap is the uncertain part); macro or
  template accessors are harder to read and debug than the plain ones; 2stream and first order are not covered
  (their scripts are broken, §6.6 of the plan).
* The size after the change is an estimate (a few thousand lines), not measured.

### C. Make the layout visible to C

Two forms.

**C1, patch LIDORT so its types are `bind(C)`.** Then a C header (from `-fc-prototypes`) describes them, C++
holds the struct directly, and all of `*_interface_types.F90` and `*_io.F90` goes (about 29k lines): the struct
can be serialized as bytes. The masters still need thin wrappers or `bind(C)` themselves.

* Against: `character(len=N)` components are not allowed in a `bind(C)` type, so 14 fields and the code that
  fills them must change; default `logical` is not interoperable, and changing its kind runs through all of
  LIDORT, so in practice it is left and the compiler's warning accepted. The patch is carried on every LIDORT
  and VLIDORT release and into the conda packages. The C++ accessor layer over the struct is still needed
  unless the drivers use struct members directly.

**C2, mirror the layout without touching LIDORT.** Generate only a C struct that matches what gfortran lays
out for the unmodified type (what gfort2py does from `.mod` files), and check it at start-up with one
`storage_size` comparison per type.

* For: no upstream patch, no Fortran glue.
* Against: outside the standard. It holds for gfortran with default flags and these plain types, and nothing
  guarantees it for another compiler or flag set. A wrong layout that happens to have the right total size
  fails silently.

### D. A narrow hand-written boundary

Keep the derived types wholly in Fortran. Write a small `bind(C)` Fortran module by hand: create and destroy a
state, setters for groups of inputs taking plain arrays, `run`, and getters for intensity and Jacobians. This
is the shape of the 2stream and first-order interfaces, but written for the 95 fields used and not generated
for all of them.

* For: the smallest result (hundreds of lines per solver), standard Fortran, no generator, readable;
  serialization can save the driver's own inputs and drop the temporary file; a LIDORT upgrade touches one
  short file.
* Against: requirement 2 is lost as it stands. The flags muses sets would have to become named options on the
  driver, which is a break for refractor-muses (release note); printing the whole LIDORT state and the offline
  Fortran file exchange go unless written by hand; each new field needed later is an edit in three places; the
  drivers must be rewritten against the new boundary and re-verified against the expected results.

### E. Access by name

A middle form between B and D. One `bind(C)` routine per type takes a field name and returns address, type
code and shape (a `select case` with a few lines per field, generated or hand-written). C++ has one generic
class, `field<double, 2>("ts_phasmoms_total_input")`, and Python gets one binding that reaches any field.

* For: the C++ and binding side falls from about 25k lines to a few hundred, and requirement 2 is kept in
  full; the Fortran table is simple enough to maintain by hand if the generator is dropped.
* Against: a misspelled field name is found at run time, not compile time; views should be looked up once and
  kept, not per call; the Python spelling changes (`modin.mbool().ts_do_focorr(True)` becomes something like
  `modin["ts_do_focorr"] = True`), again a break for muses; the common Spurr base classes lose their typed
  virtual accessors.

## 4. Comparison

| | A keep | B slim generator | C1 patch types | C2 mirror layout | D narrow facade | E by name |
|---|---|---|---|---|---|---|
| Code to maintain | 66k | few k (est.) + generator | about 35k less | about 35k less | under 2k (est.) | few k (est.) |
| Generator needed | no (or yes at upgrade) | yes | header only | yes, small | no | optional |
| Any field from Python | yes | yes | yes | yes | no | yes |
| Standard-conforming | yes | yes | mostly (logicals) | no | yes | yes |
| Patch to LIDORT | no | no | yes | no | no | no |
| Break for refractor-muses | no | no | no | no | yes | yes (spelling) |
| Driver rewrite | no | no | some | some | yes | mechanical |
| LIDORT upgrade | hand edit | rerun | re-patch | rerun | review one file | regenerate or edit table |

Speed does not separate them. The present accessors are views on Fortran memory, but the drivers copy the
optical inputs into those views on every call anyway, and the solve dominates.

## 5. Recommendation

* No library replaces this code. Do not adopt f90wrap, gfort2py or FortWrap for it.
* C1 and C2 are not worth it: one carries a patch to third-party code, the other depends on unspecified
  layout.
* The choice is between B and D, and it turns on requirement 2. If muses is to keep reaching arbitrary LIDORT
  fields, B. If the handful of flags it sets can become named driver options, D gives the least code and no
  generator, at the cost of a driver rewrite and a muses release note.
* Until that is decided, A stands, as the plan says.

Suggested trial before deciding, in a scratch directory: take one small type (`lidort_modified_boolean`) and
one master (`lidort_lps_master`), and write the B table form and the D facade for them. Compare lines, compile
time and how the driver code reads. This is the same two-way trial Q19 already asks for, with D added.

## 6. Sources

* <https://pypi.org/project/llnl-shroud/>, <https://shroud.readthedocs.io/en/stable/struct.html>
* <https://github.com/jameskermode/f90wrap/releases>, <https://pypi.org/project/f90wrap>
* <https://sourceforge.net/p/fortwrap>, <https://groups.google.com/g/fwrap-users/c/905dKLXyDes>
* <https://pypi.org/project/gfort2py/>
* <https://gcc.gnu.org/onlinedocs/gfortran/Generating-C-prototypes-from-Fortran.html>,
  <https://gcc.gnu.org/onlinedocs/gcc-12.1.0/gfortran/Derived-Types-and-struct.html>
* <https://github.com/stfc/fparser>, <https://pypi.org/project/fparser/>
* SWIG-Fortran: <https://arxiv.org/pdf/1904.02546>

## 7. Decision and follow-up measurements (2026-11-19)

**Decided by the maintainer: B, with the full field interface kept**, since what will be needed later is not
known. The plan was edited for it the same day (§7.3 below).

### 7.1 The 2stream and first-order scripts: tried in a scratch copy

Nothing in `../rt_interface_generation` or in framework was changed. Same start-up workarounds as the
2026-11-10 run (old `fparser` source on `PYTHONPATH`, the `numpy.distutils` stand-in).

The cause of both failures is one thing. In December 2022 the masters templates were renamed
`interface_masters_concrete.*` and then given the abstract-base accessors, which only the LIDORT and VLIDORT
wrappers support. The 2stream and first-order scripts still ask for the old names.

Fix tried: the templates as they were before the rename (`git show d41daa8^:templates/interface_masters.{h,i}`)
put back under a new name, `interface_masters_flat.*`, and made the default in `write_cpp_master_classes`.
For 2stream also the two modules listed in framework's order. That is all: two template files restored, two
lines changed, two lines swapped.

| Output | Against framework's file |
|---|---|
| `twostream_interface.F90` (653 lines) | identical |
| `twostream_interface.h` | 113 lines differ: the marked `MANUAL CHANGE` and `MANUAL EDIT` blocks (non-virtual `Printable`, `print_to_string` removed, seven non-const BRDF accessors, setters for `nlayers` and `ntotal`, serialization declarations) |
| `twostream_interface.i` | 44 lines differ: marked manual changes (`GenericObject` base, `print_parent`, pickle, three attribute spellings) |
| `first_order_interface.F90` (3,279 lines, from `thirdparty/lidort-3.8/lidort_focode` with the 1.5 script) | identical |
| `first_order_interface.h` | 65 lines differ: non-virtual `Printable` and `print_to_string` removed, on seven classes (the same edits as LIDORT's, §6.6 of the plan) |
| `first_order_interface.i` | 24 lines differ: `%shared_ptr` and `print_parent` |

Not generator output, and staying hand-written unless a template is written for them:
`twostream_interface_serialization.cc`, `first_order_interface_serialization.cc` (the script writes one, but in
the LIDORT temporary-file form, which is wrong for these classes: 939 lines differ), and the two test files.

So repairing them is small, and what is left is the same job as for LIDORT: carry the hand edits back into
templates or script options. The 1.4 first-order script is not needed (framework uses the 1.5 sources).

What these two do not share with LIDORT is the template. Their classes own their arrays and pass them as flat
arguments, so the table-driven form needs its own, simpler, masters template. They do share the parser, the
variable wrappers and the Fortran masters template, so the parser swap is done once for all four.

### 7.2 LIDORT and VLIDORT

They are already one generator: `spurr_ms_parse.py`, `spurr_ms_output.py` and one set of templates. The two
`*_config.py` files differ only in paths and module names, and `vlidort_parse.py` adds a table renaming nine
VLIDORT fields to their LIDORT names. Every change under B is made once and applies to both.

How alike the outputs are (accessor signatures in the two `*_interface_types.h`, class prefixes ignored):
364 are the same in name, type and rank, out of 488 (LIDORT) and 519 (VLIDORT); 445 names are common, the
difference being mostly an extra Stokes dimension in VLIDORT. The Spurr abstract base (657 pure virtuals)
already uses this, and it is why 742 lines of driver are common (`multiscatt_*_driver.cc`) against 274 and
362 specific to each.

Further use under the table form: the abstract base is a third hand-synchronized copy of the common
signatures. With field tables it can be derived from the two tables (their intersection), so a field common
to both is reachable through the base without anyone listing it.

### 7.3 The parser, and the generator's size

Tried the same day in a scratch virtual environment holding only `fparser` 0.2.5 (stfc, from PyPI) and
`jinja2`. The maintained package still ships the old F2PY parser as `fparser.one`. With the generator's
imports pointed at it (`fparser.one`, `fparser.common.base_classes`) and one call replaced
(`get_bit_size()`, which it lacks, by `8 * get_byte_size()`), all five scripts run on Python 3.13: LIDORT,
VLIDORT, Spurr, 2stream, first order 1.5. The output has the same differences from framework's files as with
the old parser (the hand edits and nothing else), and for 2stream and first order it was compared directly
and is byte for byte the same. `six` and the `numpy.distutils` stand-in are not needed. Upstream calls
`fparser.one` available but not supported, so the version should be pinned.

The generator is 36 files and 174 KB: 3.3k lines of Python and 1.2k lines of templates. The clone at
`../rt_interface_generation` has no remote configured.

The plan was edited for all of this on 2026-11-19 (§0, §6.6, F1 step 2a, F4 step 1b, F5 step 2a, F6).

### 7.4 Decisions of the second round (2026-11-19) and the `fparser.two` trial

* The generator comes into `script/rt_interface_generation/` by a subtree merge, history kept, from the clone
  on this machine. It is complete (not shallow, 48 commits from 2018-02-21, `git fsck` clean, nothing
  uncommitted), so the JPL GitHub repository is not needed.
* The parser is brought up to date: `fparser.two`, not `fparser.one`.

`fparser` (STFC, the continuation of Pearu Peterson's F2PY G3 parser) holds two parsers. `fparser.one` is
the original (5.3k lines): tolerant, regular expressions per statement, with an analysis layer the
generator is written against (86 lines use its objects, 62 of them in `variable_wrappers.py`); upstream
keeps it but does not support it. `fparser.two` (18k lines) follows the Fortran 2003 grammar rule by rule,
with 2008 additions, is strict, and gives a parse tree with no analysis; it is the supported one. There is
no later form.

Trial, reading only: `fparser.two` parsed 83 of the 85 files the five scripts read, in 66 seconds; the two
`*_pars.f90.in` files stop it at their CMake placeholders and parse once those are filled. Derived types
and their components (type, kind, dimensions, name), a master's arguments with types and intents, and its
`use` statements come straight out of the tree. So the port is a model module of the generator's own that
walks the tree and does what the old analysis did (type lookup across files, kind names, declaration
order), with the wrappers reading that model. Output must stay byte for byte the same as an `fparser.one`
baseline, which makes the port exactly checkable. Plan: F1 step 2a, §6.6.
