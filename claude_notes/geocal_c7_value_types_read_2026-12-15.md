# geocal's C7 value-type design, read for framework (2026-12-15)

geocal's session (geocal-repo-b9) asked framework to read its C7 design before its move batch (`Time`,
`ImageCoordinate`, `FrameCoordinate`) starts. Read by refractor-framework-ac; nothing built or run. The reply sent to
geocal is section 2. Nothing here changes framework's code: framework is SWIG until F5, and whether any framework
type moves off `GenericObject` has not been ruled (section 4).

Read: geocal `claude_notes/c7_value_types_design.md`, `c7_value_types_design_review_fable.md`,
`maintainer_decisions_2026_12_14.md` (last section: "go, with Fable's changes"), and framework's requirements as
geocal recorded them (`c7_framework_requirements_2026_12_13.md`, R1 to R7). Prototype: `cxx-python-skeleton`,
branch `modernize`, `e76a50b`, `ae54b9b`, `d6677cc` (not pushed): `cxx_python_rules/lib/value_type.h`, the caster and
`register_value_type` / `register_not_value_type` in `cxx_python_rules/nanobind/cxx_python_rules_nb.h`,
`PrintableValue<T>` in `printable.h.sample`, `nanobind/type_registry.h`, `nanobind/check_value_types.py`.

## 1. What the API is (short)

- Marks, class templates in the project namespace: `is_value_type<T>` (opt in, for a class that isn't a
  `GenericObject`), `is_not_value_type<T>` (copyable, deliberately not a value). A copyable, not abstract
  `GenericObject` class is a value by default (geocal's finding 112 rule, `copy_const_ref_v`), so nothing changes
  until a class is marked.
- `value_copy<T>::copy`: the copy python gets; the copy constructor by default, specialized for a class whose copy
  constructor shares data (a Blitz member). A specialized rule is applied to every crossing, by-value results too.
- `ValueStandIn<T>`: a `GenericObject` holding a `T`, exported under `T`'s old name with `T`'s version and tracking,
  so a bare `T` as the top object of an archive (pickle, shelve, `GenericObjectMap` entry) writes the bytes it wrote
  as a `GenericObject`.
- `PrintableValue<T>`: `Printable` without the virtual `GenericObject` base.
- `check_value_types.py MODULE...`: every bound class must be registered, a value type, marked not a value, or in
  an allow file.

## 2. Reply sent to geocal (2026-12-15)

All seven requirements are met as the design's table says, with one exception (a) and one gap (b). Checked in the
skeleton's code, not from the notes.

a. **The slicing `static_assert` must not be `!std::is_polymorphic_v<T>`** (the review's item 4 wording). Every
   class still derived from `GenericObject` is polymorphic (the virtual destructor), and a specialized copy rule is
   needed exactly there: framework's R1 case (`ArrayAdWithUnit<T, D>`; not `ArrayWithUnit<T, D>`, see section 4 item 2; while they are
   `GenericObject` classes) and geocal's own option `value_copy<ArrayAd<T, D>>` (design note, section 5). The
   skeleton's `ToyArray<T>` passes only because it is a plain class. A plain hierarchy root with a virtual `print`
   is polymorphic too. What slices is a *derived* object, so the condition is one of:
   `static_assert(!std::is_polymorphic_v<T> || std::is_final_v<T>)`; or a run time check in the caster
   (`typeid(value) != typeid(T)` raises, naming both types); or (b), which makes them compose.
b. **`register_type`'s copy function doesn't use the copy rule** (`type_registry.h:204`:
   `std::make_shared<B>(dynamic_cast<const B&>(g))`, the copy constructor). `override_arg` uses it for a
   `CXX_PYTHON_RULES_VALUE_HIERARCHY` base, so a derived class with a specialized rule reaches a python override as
   a shallow copy: finding 112 by a third route. With `value_copy<B>::copy` there, the registry holds a rule copy per
   dynamic type, and the caster of a polymorphic `T` with a rule can use the registry entry of `typeid(value)` when
   that isn't `T`: rules and `GenericObject` hierarchies then compose, and the assert is needed only for a plain
   hierarchy.
c. **framework's answer to the review's question on R4 and R7** ("the design note should say which"): the default
   rule serves `Spectrum` / `NamedSpectrum`. Their copy constructors become deep in FD7 (DR26, before F5), with
   `SpectralDomain` and `SpectralRange`; `AutoDerivative<T>` is deep today. `ArrayAd<T, D>` gets `is_not_value_type`
   (shallow by ruling). `ArrayWithUnit` and `ArrayAdWithUnit` are not ruled (a deep rule or not a value; wrong for `ArrayWithUnit`, which is deep: section 4 item 2): neither is
   in a hierarchy, both are polymorphic and not final, which is why (a) matters.
d. **Please keep the three traits class templates** and say in the README that a constrained partial specialization
   is a supported way to mark a whole hierarchy (`template<std::derived_from<Base> T> struct is_not_value_type<T>`).
   framework has several hundred component classes; most are not copyable (`Observable` and `Observer` delete
   their copy constructors, `observer.h:47,219`), so the default is mostly harmless there, but the ones that are
   copyable can't each carry a mark.
e. **The archive limit in framework**: no objection, and nothing to do until a framework type moves. framework's
   `FP_GENERIC_BASE` is a `void_cast_register` only (`fp_serialize_support.h:43`), as geocal's, so the stand-in's
   "same bytes" argument should carry over (not tested). framework has its own `GenericObjectMap`
   (`lib/Support/generic_object_map.h`), so the version bump and the pre-move flag are an edit there on the day.
   Its stored map fixture holds 16 components and no bare value (`serialized_configuration_fixture.cc:25-40`); the
   python tests build maps of components in memory; refractor-muses' python source doesn't name `GenericObjectMap`.
   Stored files outside the two repositories were not swept.
f. No objection to the geocal batch or to the rules library sync.

**geocal's answer (the same day):** all taken, recorded in its `step10_plan.md`, "C7 move batch". (a) and (b) go
into the rules library before the sync: the registry's copy function goes through `value_copy`, the caster takes
the entry of the dynamic type, and a `static_assert` covers only plain hierarchies. (c) and the "applies now"
correction (section 3, item 6) go into its design note, (d) into the README. The batch runs after geocal's 10c
batch; geocal will name the skeleton commits when the changes are in.

**Made (geocal's message later on 2026-12-15):** geocal's move is its `92670c644`; the rules library changes are
the skeleton's `4764374` and `3bbb269` (`modernize`, not pushed). Read in the skeleton's source, nothing built or
run:

- (a) `value_copy_rule_allowed_v<T>` is `!is_polymorphic_v<T> || is_final_v<T> || is_base_of_v<GenericObject, T>`,
  asserted in `value_type_copy<T>` only when `T` has a specialized rule (`value_type.h:122-140`).
- (b) `register_type`'s copy function is `value_type_copy(dynamic_cast<const B&>(g))`, and null for a class marked
  `is_not_value_type` (`type_registry.h:207-211`). The caster of a polymorphic, not final `GenericObject` class
  **with a rule** copies an object whose `typeid` isn't `T` through the registry entry of the dynamic type
  (`copy_as_dynamic_type`; a `TypeError` naming both types when there is no entry or no copy), and a throwing rule
  keeps its message (`cxx_python_rules_nb.h:783-812`, `.cc:111-134`).
- (d) The README names the constrained partial specialization ("framework's components") and says marks and rules
  aren't inherited (`nanobind/README.md`, "The three traits").
- **One case left, told to geocal:** the dynamic route is taken only when the *static* type has a rule. A concrete,
  copyable base with the default rule and a derived class with a rule, given to python as `const Base&`: the
  caster falls through to nanobind, which copies with the dynamic type's copy constructor (`nb_type_put`, the
  `cpp_type_p` lookup), so the derived class's rule is passed by and the copy is shallow. The sample has only a
  base with a rule (`ToyGenericArray`) or an abstract one (`ToyArrayBase`). No framework case: `ArrayAdWithUnit`
  is not a value and in no hierarchy, `Spectrum` / `NamedSpectrum` have the default rule after FD7. Look again at
  F5 step 1.
  **geocal's answer (the same day, promised, not yet made):** geocal has no such pair (no specialized `value_copy`,
  no `is_not_value_type`). Its reviewer (geocal-repo-6a) found the mirror case: a base with a rule and a derived
  class without one, whose implicit copy constructor calls the base's copy constructor, not its rule. The fix is
  a check, not a caster change: `register_type` records whether a class has a rule, `check_value_types.py` fails
  when a value class with a rule has a bound value class base or subclass without one, and the README says so. So
  for framework at F5: in a hierarchy of value classes, a rule on one class means a rule on each. Also coming:
  `ValueStandIn` declared in every build (`--without-boost-serialization` compiles again), and a note that the
  pre-move mark is one-shot, so a later batch of moves (a framework type, if one ever moves) needs a mark per
  type. **Made: the skeleton's `0101d27`** (`modernize`, not pushed; seen in the source, not run): `_cxx_copy_rule`
  set by `register_type` and `register_value_type` (`type_registry.h:216`), the sweep's check in both directions
  (`check_value_types.py:111-117`), the one-shot note (`value_type.h:318`: a second batch needs a mark per type
  and a higher map version; another project's own `shared_ptr<GenericObject>` container gets no mark). No API
  change from what was read above.
- **The pre-move check moved** out of `T::serialize` (a misread binary preamble could skip `serialize`) into the
  input archives of the rules library's `serialize_function.cc` (`load_object`, `load_pointer`). geocal's note
  that a reader with its own archive classes needs the same hook doesn't touch framework: nothing in framework
  reads a geocal archive (no use of geocal in `lib/`, `python/` or the CMake files), no framework type moves
  (section 4 item 1), and framework's own `GenericObjectMap` keeps its version. It would matter only on the day
  framework takes the rules library's `GenericObjectMap` and moves a type.

## 3. For framework, when it gets there (F5 steps 0 and 1; FD7)

1. **`FP_DONT_TRACK` has no user**, so every framework value type is tracked selectively: the review's must-change 1
   (pin `track_always` on each moved type, with a by-value golden file) applies to each framework type in full.
2. **`Time` has the size trap** geocal's had: four `boost::operators` bases (`fp_time.h:29-33`), each with an
   `empty_base<Time>`; chain them and `static_assert` the size if `Time` moves.
3. All ten candidates have public default constructors (`ValueStandIn<T>` needs `T value_{}`).
4. The golden archive table has bare value records as their own archives (`DoubleWithUnit`,
   `AutoDerivativeDouble`, `AutoDerivativeWithUnitDouble`, `ArrayWithUnit_double_*`, the spectral types:
   `serialize_all_instances_support.cc`): those are the records a stand-in would have to read, and the test of it.
5. F5 step 0's survey: which copyable concrete `GenericObject` classes are not values (the sweep's
   `is_not_value_type` list), starting with `ArrayAd` and the unruled `ArrayAdWithUnit`.
6. The design's section 7 says "the C++ half applies now" to framework. It applies once framework uses the rules
   library's `generic_object.h` and `std::shared_ptr`; today framework has its own `GenericObject` and
   `boost::shared_ptr`.
7. Lua (`luabind_object.h:507`) takes a `GenericObject`: a value type off the base crosses luabind as a value or
   through a stand-in. Not looked at.

8. **`printable()` gives a `__repr__` since the skeleton's `a75abcb`** (2026-12-16, geocal's sync of the rules
   library: `finish_module`, `printable_repr` / `printable_repr_def`, `value_equality`, `unpackable`; `d4048b4`
   before it; the skeleton's and geocal's `cxx_python_rules/` trees are the same now, no rules version change).
   The repr is `<Name: text>` with `text` what `str()` gives, all its lines (`cxx_python_rules_nb.h`, the comment
   above `printable_repr`). Under SWIG framework's classes have python's default repr (no `__repr__` in a `.i`
   file or in `python/refractor`). Many framework prints are nested and long (53 files in `lib/` use `OstreamPad`;
   a forward model prints its whole configuration), and a repr is taken without being asked for: a debugger's
   variable view, pytest's failure report, a list of objects at the prompt. So F5 decides (step 5a, with DR31's
   `__repr__` for the value types) between the library's repr as it is, a short one for the component classes
   (the first line, or the class name), or none; `printable`'s three `def` lines are separable
   (`printable_repr_def` is the repr alone), so framework's own helper is possible without a library change.
   Whether any framework `print` computes something expensive wasn't checked. Not raised with geocal.

## 4. For the maintainer (1 and 2 ruled 2026-12-15)

1. ~~Whether framework moves any of its own types~~ **Ruled 2026-12-15: no framework type moves in 2.0** (plan §0,
   "Value types off `GenericObject`"). The plan's §13.10 table had said geocal decided against it "and not proposed
   here"; geocal has now decided for it (three types), so the reason is framework's own: the gain is small here
   (its `GenericObject` is one virtual destructor, about a pointer an object, not measured; the bulk data is in
   Blitz arrays; geocal measured no end-to-end gain, only memory and bulk containers) against a stand-in, golden
   files, a C++ break and a Lua check for each type. So section 3's items 1 to 4 and 7 and section 2's item e are
   for a later release, if ever; items 5 and 6 stand for F5. Had a type moved, the archive limit would not have
   mattered either: nothing of framework's has to stay loadable (plan §0, "Archives"), which section 2's item e
   overlooked when it was sent.
2. ~~`ArrayAdWithUnit` at the python boundary~~ **Ruled 2026-12-15: not a value, as `ArrayAd`
   (`is_not_value_type`), with its arrays read only from python** (plan §0, "Value types off `GenericObject`").
   Left for F5: whether a by-value result that shares a member's or a cache's arrays is copied when shared (step
   0's survey of the 26 returns first), and the write paths that don't go through numpy (step 5a, DR31). If DR26's
   timing makes the C++ copy deep first, the default rule serves and the mark goes. The question as it was put:
   not a value (as `ArrayAd`), or a deep copy rule; or its C++ copy is
   made deep after DR26's timing, and the default rule serves. Its copy constructor and assignment share today
   (`array_ad_with_unit.h:25-33`, `reference(V)`); 26 functions in `lib/` headers return one by value, none by
   `const&`; which of the 26 return a member wasn't checked. Can wait for F5.
   **The maintainer's suggestion (2026-12-15): read-only numpy arrays** instead of a copy. Read, not run: the rules
   library does this already (`blitz_array.h:32-47`: a view is read only unless the C++ getter returns a non-const
   reference), so with `value` and `jacobian` bound from `ArrayAd`'s const getters, `a.value[0] = 1` raises for a
   shared object. It leaves three things: (i) writes that don't go through numpy: `ArrayAd.__setitem__` (`write`),
   `ArrayAdWithUnit`'s `value` setter (`ArrayAd::operator=` copies elements into the existing, shared arrays),
   `reference`; (ii) the other direction, C++ changing the data under an object python kept; (iii) the flag is per
   class, not per object, so an `ArrayAd` python made is read only through `value` too (no `.value[...] =` or
   `.jacobian[...] =` in framework's python or refractor-muses' source, by grep; `v = a.value; v[0] = x` wouldn't
   be found). For (ii) the rules library has a second tool for bare arrays: a by-value result is copied only when
   its Blitz block is shared (`blitz_array.h:447-467`); the same test could be `ArrayAd`'s copy rule at the python
   boundary. (Ruled the same day, above: the read-only arrays taken, the copy when shared left for F5.)
   **Correction (2026-12-15, later the same day):** `ArrayWithUnit` is not part of this question. Its copy
   constructor and assignment are deep already (`array_with_unit.h:19-20, 32-33`; the architecture review's §3.5
   said so), so it is a value with the default rule. Sections 2 (items a and c) and 3 (item 5) named it wrongly as
   sharing; geocal was told the same day.
3. Which session carries F5: geocal asked for this to be forwarded to "the session that owns the nanobind
   conversion". F5 hasn't started, so this note is the record; refractor-framework-03 was not messaged.
