# lib/Support, lib/StateMapping, swig_rules and the common `.i` files (reader S)

Probe files and their outputs are in `/data2/smythdata/framework-build/review_pass1/scratch/S/`
(`p1.cc` … `p6.py`, each with a `.out`). "Aborts" below means the debug build (`BZ_DEBUG`, `assert`); a Release
build reads or writes out of range at the same place without a message.

## Coverage

Read in full
- `lib/Support`: `auto_derivative.*`, `array_ad.*`, `array_ad_with_unit.*`, `auto_derivative_with_unit.*`, `unit.h/.cc/.i`,
  `double_with_unit.*`, `scalar_with_unit.*`, `float_with_unit.*`, `array_with_unit.*`, `hdf_file.*`,
  `hdf_file_generating.*`, `observer.h/.cc`, `observer_serialize_support.h`, `state_vector.*`,
  `state_vector_observer.h/.cc`, `sub_state_vector_observer.h/.cc`, `sub_state_vector_proxy.h/.cc`,
  `sub_state_vector_array.h`, `fp_exception.*`, `printable.h`, `generic_object*.h/.cc`, `null_deleter.h`,
  `fp_serialize_support.h`, `blitz_array_serialize_support.*`, `fp_blitz_serialize_types.h`,
  `boost_rational_serialize_support.*`, `linear_interpolate.*`, `linear_interpolate_ad.h`, `log_interpolate.h`,
  `linear_algebra.*`, `fp_gsl_matrix.*`, `fp_gsl_integrate.*`, `spectral_domain.*`, `spectral_range.h/.cc`,
  `spectral_bound.h/.cc`, `spectrum.h/.cc`, `named_spectrum.*`, `stacked_radiance_mixin.*`, `fp_time.*`, `logger.*`,
  `accumulated_timer.h`, `ascii_table_file.*`, `ifstream_cs.*`, `filtering_fstream.h`, `expandvars.*`,
  `array_ad_cache.h`, `polynomial_eval.h/.cc`, `bin_map.h`, `closest_point.h`, `constant.*`, `default_constant.h/.cc`,
  `old_constant.*`, `wgs84_constant.h`, `deep_copy.h`, `fe_disable_exception.*`, `fortran_string.h`,
  `string_vector_to_char.h/.cc`, `rf_gauleg.*`, `rayleigh_greek_moment.h/.cc`, `angle_util.*`, `ostream_pad.h`,
  `CMakeLists.txt`.
- `lib/StateMapping`: every header, `.cc` and `.i`.
- `lib/fp_common.i`, `lib/fp_shared_ptr.i`.
- `swig_rules`: `include/swig_python_attribute.i`, `swig_exception.i`, `swig_print.i`, `swig_pickle.i`,
  `director_serialization.i`, `swig_std.i`, `swig_rational.i`, `swig_iostream*.i`, `swig_array.i`, `swig_array_inc.i`;
  `lib/serialize_function.h/.cc`, `weak_ptr_serialize_support.*`, `serialize_shared_ptr.h`, `swig_to_python.h`,
  `python_ref_ptr_cleanup.h`, `swig_type_mapper_base.h`, `swig_type_mapper.h`, `python_exception.h`.

Skimmed (declarations and greps, not line by line)
- `state_vector.i`, `state_vector_observer.i`, `sub_state_vector_observer.i`, `director_example.i`.
- The tests: all `*_test.cc` of both directories were scanned for cases without checks, catch blocks, early returns
  and missing cases (5770 lines); read closely only `array_ad_cache_test.cc`, `fp_time_test.cc`,
  `sub_state_vector_proxy_test.cc` and parts of `auto_derivative_test.cc`, `linear_interpolate_test.cc`.

Not opened
- `swig_rules/include/my_shared_ptr.i`, `shared_ptr_type_mapper.i`, `swig_boost_array*.i`, `swig_boost_optional.i`,
  `swig_vector_shared_ptr.i`; `swig_rules/lib/python_lib_init.h`, the `*.sample` files, `DirectorNotes.md`; the Python
  and shell scripts of `swig_rules`.
- `lib/Support`: `observer.i`, `generic_object*.i`, `spectral_range.i`, `spectral_bound.i`, `spectrum.i`, `constant.i`,
  `default_constant.i`, `polynomial_eval.i`, `string_vector_to_char.i`, `rayleigh_greek_moment.i`, `fp_exception.i`,
  `director_example.h/.cc`, the test support headers (`snapshot_test_support.h`, `unit_test_support.h`,
  `derivative_test_support.h`, `global_fixture.*`, `expected_failure_support.h`, `array_layout_test_support.h`),
  `constants.F90`, `logger_f.F90`.

## Overall

The area is in better shape than its age suggests. Error messages name the file and the values, HDF5 and GSL errors
are turned into framework exceptions, the observer lists are copied before notifying and survive an observer that
throws, archives that are missing, empty, truncated or have a damaged array shape are refused with a clear message,
a write to a full device is reported, and reversed, strided and Fortran-order numpy arrays arrive correctly in C++.
The weak points are at the edges. (1) `HdfFile` treats a file name as a shell word and its serialization reopens a
`CREATE` file, which empties it. (2) The `StateVector` bookkeeping for removing and re-adding observers is not
consistent: the claimed size only grows, a flag stays set, the proxy class cannot be removed. (3) `ArrayAd` has an
invariant ("the Jacobian has at least one column") that three of its own entry points break, and a 2-D conversion
with a wrong size check. (4) The Python layer has a handful of constructors and operators that do something other
than what they say (`ArrayAd_double_2(3, 4)`, `Time ==`, integer indexes to `StateMappingAtIndexes`). (5) Sibling
value types copy differently, which is the source of several aliasing surprises. Most findings are small fixes; the
two `HdfFile` ones and the scalar read are the ones to do first.

## Findings

### S1 Unpickling (or loading an archive of) an `HdfFile` opened with `CREATE` empties the file
- Where: `lib/Support/hdf_file.cc:9-28` (`save`/`load`; `load` calls `init()` at line 27), `295-310` (`init`, `CREATE` opens with truncation)
- Severity: high
- Kind: correctness
- What: the archive holds the file name and the mode, and loading reopens the file in the saved mode. For `CREATE`
  that is `H5F_ACC_TRUNC`: the file written a moment ago is replaced by an empty one. Any object that holds an output
  `HdfFile` and is pickled, deep-copied (`deep_copy` goes through serialization) or checkpointed does this.
- Why it matters: silent loss of an output file, far from the cause.
- Suggested fix (small): load always opens `READ` (or `READ_WRITE` when the saved mode was a writing one and the file
  exists), never `CREATE`; a test that pickles a created file and reads its data afterwards.
- Verified: `p2.py` H1: `size after close: 10048`, `size after dumps: 10048`, `size after loads: 195`, then
  `reading /x afterwards: ... H5Dopen2 failed`.

### S2 `HdfFile` passes the file name through the shell's word expansion
- Where: `lib/Support/hdf_file.cc:322` (`expandvars(fname)`), `lib/Support/expandvars.cc:18-37` (`wordexp`, first word returned)
- Severity: high
- Kind: robustness
- What: `expandvars` is `wordexp`, so a name is split at blanks and only the first word is used, `$(...)` and
  backticks run commands, and `(`, `)`, `&`, `|`, `;`, `<`, `>` are errors. `HdfFile` is the only caller.
- Why it matters: `HdfFile("p2 with space.h5", CREATE)` creates (and truncates) a file named `p2`; a directory with a
  blank in its name makes every input unreadable with a message that shows the right name; a name taken from a
  configuration or a product listing can run a command.
- Suggested fix (small): expand only `~` and `$VAR`/`${VAR}` in framework's own code (a dozen lines), or call
  `wordexp` with `WRDE_NOCMD` after quoting the string; in either case use the whole result. Tests for a blank, a
  parenthesis and `$HOME`.
- Verified: `p2.py` H2: after creating `"p2 with space.h5"` the directory holds `p2` and no file of the full name;
  `HdfFile("$(touch p2_INJECTED)p2_x.h5")` → `command substitution ran: True`; `"p2_(paren).h5"` →
  `expandvars failed ... (wordexp error 2)`.

### S3 The scalar `HdfFile::read_field<T>(name)` reads the whole dataset into one `T`
- Where: `lib/Support/hdf_file.h:728-746`; callers `lib/Implementation/gas_vmr_apriori.cc:125-135`,
  `oss_configuration_fixture.cc`, tests
- Severity: high
- Kind: correctness
- What: `T res; d.read(&res, pred_arr<T>());` with no look at the dataset's size (`DataSpace ds` is fetched and not
  used). HDF5 writes every element of the dataset to `&res`, so a dataset with more than one element overwrites the
  stack. The array overloads check the rank; this one checks nothing.
- Why it matters: memory corruption decided by the content of an input file.
- Suggested fix (small): `if(ds.getSimpleExtentNpoints() != 1) throw` with the dataset's name and size; the same for
  the `std::string` specialization if it has the pattern. A test with a two-element dataset.
- Verified: by reading only. Not run: a C++ probe that instantiates `HdfFile` templates doesn't link with
  `probe.sh` (no `-lhdf5_cpp` on its link line), and Python has no scalar read.

### S4 `StateVector::observer_claimed_size` never shrinks: removed observers leave their slots behind
- Where: `lib/Support/sub_state_vector_observer.h:65-71` (`notify_add` claims, `notify_remove` only sets `pstart = -1`),
  `lib/Support/state_vector.h:24-33,57-61,126-132`; user `python/refractor/framework/heritage/strategy_executor.py:155`
- Severity: medium
- Kind: correctness
- What: removing an observer, or `clear_observers()`, leaves the claimed size as it was, so the next observer added
  starts after the old ones and `update_state` wants the old size plus the new. `strategy_executor.py` clears the
  observers between retrieval steps for exactly this reuse; refractor-muses sets `observer_claimed_size` by hand
  (`current_state.py:664-700`, `current_state_uip.py:561-616`), which is the work-around.
- Suggested fix (small): `clear_observers()` sets the claimed size to 0 (and empties `x` and `cov`, which it already
  does for the state); for a single removal either document that the slot stays or refuse to remove any but the last.
- Verified: `p2.py` S2: `after clear_observers: claimed 2 state size (0,)`, `new observer start index 2 claimed 3`,
  `update_state with 1 value: StateVector is of size: 1 not the expected size: 3`.

### S5 `keep_state_when_removed` stays set after one `remove_observer(obs, True)`
- Where: `lib/Support/state_vector.h:31,59,145`
- Severity: medium
- Kind: correctness
- What: the two functions that take the flag store it in a `mutable` member for `notify_remove` to read; the plain
  `remove_observer(Obs)` and `clear_observers()` (default `false` is stored, the one-argument override is not) leave
  it. After one "keep" removal every later plain removal keeps the state too.
- Suggested fix (small): set the member in the plain overload as well, or reset it after the notification
  (a scope guard), or pass the flag as an argument of the notification.
- Verified: `p2.py` S1: `after remove_observer(p, True): flag True`, then
  `after plain remove_observer(p2): flag True p2 surface pressure 900.0` (the state was kept).

### S6 `remove_observer` notifies an observer that was never registered, which detaches it from its real StateVector
- Where: `lib/Support/observer.h:366-379` (`remove_observer_do`)
- Severity: medium
- Kind: correctness
- What: the observer is erased from the list if present, and `notify_remove` is called whether it was or not.
  `sv2.remove_observer(a)` with `a` attached to `sv1` sets `a`'s start index to -1 and clears its state while `sv1`
  still lists it; the next `sv1.update_state` throws `pstart < 0`.
- Suggested fix (small): notify only when the observer was found.
- Verified: `p2.py` S3: `after sv2.remove_observer(a): a start index -1`, `sv1.update_state: pstart < 0`.

### S7 A `SubStateVectorProxy` cannot be removed from its StateVector, and cannot hold an observer of size 0
- Where: `lib/Support/sub_state_vector_proxy.cc:41-52`; only user `lib/Implementation/ground_coxmunk_plus_lambertian.*`
- Severity: medium
- Kind: correctness
- What: on removal `SubStateVectorObserver::notify_remove` calls `update_sub_state` with empty arrays, and the proxy
  slices `Sv_sub(Range(offset, offset + n - 1))` out of them. A proxied observer of size 0 gives `Range(0, -1)`.
- Why it matters: `clear_observers()` (S4's user) on a configuration with the Cox-Munk plus Lambertian ground aborts
  the debug build and reads out of range in Release. The suite's one test doesn't remove.
- Suggested fix (small): when `Sv_sub.rows() == 0` pass empty arrays to every proxied observer; skip observers of
  size 0; test both.
- Verified: `p5.cc`: `remove a proxy` → `Bad array slice: Range(0, 1, 1). Array is Range(0, -1)`, signal 6 (a plain
  observer is removed fine); `proxy with a size 0 observer` → assertion in `blitz::Range::Range`, signal 6.

### S8 `auto_derivative(Array<double,2>, Array<double,3>)` compares columns with rows: `ArrayAd<double,2>::to_array()` fails for a non-square array
- Where: `lib/Support/auto_derivative.h:646` (`Val.cols() != Jac.rows()`), message at `651` and `677`; used by `array_ad.h:334-341`
- Severity: medium
- Kind: correctness
- What: the check should use `Jac.cols()`. A non-square, non-constant 2-D `ArrayAd` cannot be converted; a square
  value with a Jacobian of the wrong second size passes the check. The message prints `Jac.rows()` as "Jac cols".
  There is no overload for rank 4, so `ArrayAd<double,4>::to_array()` cannot be instantiated.
- Suggested fix (small): fix the comparison and the message; add the non-square case to `auto_derivative_test.cc`.
- Verified: `p1.cc` A1: `ArrayAd<double,2>(2,3,4).to_array()` → `EXCEPTION: Val and Jac need to have the same number
  of rows and cols.Val rows: 2`; A1b (3x3) is fine; A1c (3x3 value, 3x2x4 Jacobian) is accepted and aborts in the slice.

### S9 `ArrayAd::operator=(const AutoDerivative<T>&)` reads out of range for a constant, and drops the gradient of a constant array without a word
- Where: `lib/Support/array_ad.h:357-365`
- Severity: medium
- Kind: correctness
- What: `if(!is_constant()) jac = V.gradient()(ig);` indexes the empty gradient of a constant `V`. When the array is
  constant and `V` has a gradient the gradient is ignored (the other `operator=` throws for that case).
- Suggested fix (small): `jac = 0` for a constant `V`; throw (same text as the array overload) when the sizes differ.
- Verified: `p1.cc` A2: assertion `assertInRange`, signal 6. A2b: value set, `is_constant 1 nvar 0`, no error.

### S10 Three ways to get an `ArrayAd` without the "at least one Jacobian column" invariant, and what follows
- Where: `lib/Support/array_ad.h:125-136` (`ArrayAd(Val, nvar, Force_copy)` uses `nvar`, not `max(nvar, 1)`),
  `325-332` (const `jacobian()` returns an empty array for a constant, non-const the internal N x 1);
  `lib/StateMapping/state_mapping.cc:42-43`
- Severity: medium
- Kind: correctness
- What: (a) `ArrayAd(val, 0)` holds an N x 0 Jacobian, and slicing it (`a(Range(0,1))`) aborts; element access,
  `to_array()` and `copy()` work, and `copy()` repairs it. (b) `mapped_state(...).jacobian()` on a temporary takes the
  non-const overload, so `StateMapping::jacobian_retrieval` returns N x 1 instead of N x 0 when the mapped state is
  constant (an `AtIndexes` mapping with nothing retrieved). (c) the default constructor has `is_const == false` and
  `number_variable() == 1`.
- Suggested fix (small/medium): `max(nvar, 1)` in the constructor; make the non-const `jacobian()` of a constant
  array throw or return the same empty array (callers that write to it are few: grep `jacobian() = `); bind the
  result in `jacobian_retrieval` to a `const` reference.
- Verified: `p1.cc` A3: `const jac shape (0,0) nonconst jac shape (3,0)`, `ArrayAd(3,0): nonconst jac shape (3,1)`,
  slice → signal 6; A4: `jacobian_retrieval shape (2,1)` with `retrieval rows 0`. `p3.cc`: element, `to_array`, `copy` fine.

### S11 `StateMappingAtIndexes`: results of `mapped_state` share one array, and the Python integer-index constructor loses order and duplicates
- Where: `lib/StateMapping/state_mapping_at_indexes.cc:28-57` (returns the member `full_state`, a shallow copy),
  `lib/StateMapping/state_mapping_at_indexes.i:18-37`
- Severity: medium
- Kind: correctness / api
- What: (a) `mapped_state` writes into the member and returns it, so an earlier result changes at the next call, and
  one mapping object given to two components hands each the other's values. (b) The `pythonprepend` turns an integer
  array into flags (`flags[idx] = True`): `[3, 1]` becomes `[1, 3]`, a repeated index is dropped, an empty array
  raises numpy's "zero-size array to reduction operation", `[-1]` an `IndexError`, and an integer array of 0 and 1
  meant as flags is read as indexes. The C++ integer constructor (`.i` line 42) is unreachable from Python.
- Suggested fix (small): return `full_state.copy()`; in the `.i` pass integer arrays to the C++ constructor (remove the
  conversion) and let C++ validate.
- Verified: `p2.py` M1: `first result before/after the second call: [10. 2. 30. 4.] [100. 2. 300. 4.]`; M2:
  `[3, 1] -> retrieval_indexes [1 3]`, `[1, 1, 3] -> [1 3]`, `[] -> ValueError zero-size array ...`.

### S12 XML archives, `Time::to_string` and generated names follow the C++ global locale
- Where: `swig_rules/lib/serialize_function.cc` (the archive streams are not imbued), `lib/Support/fp_time.cc:97-103`,
  `lib/Support/state_vector.cc:265`, `lib/Support/sub_state_vector_array.h:77,265`, `double_with_unit` printing
- Severity: medium (only for a C++ host that calls `std::locale::global`; Python does not, and the C locale alone
  changes nothing here)
- Kind: robustness
- What: under `de_DE` the XML archive writes `2,50000000000000000e+00`; such a file cannot be read in the classic
  locale and a classic one cannot be read under `de_DE`. `Time::to_string` gives `2011-01-01T12:00:00.500.000Z`,
  the default state vector name is `State vector 1.500`, `DoubleWithUnit` prints `2,5 cm`. `Exception` messages,
  the unit parser, `parse_time` and binary archives are right in both.
- Suggested fix (small): `imbue(std::locale::classic())` on the archive streams before the archive is made and on
  the stream in `Time::to_string` (or format with `std::format`); `std::to_string` instead of `lexical_cast` for
  the names.
- Verified: `p3.cc locale` under `LC_ALL=de_DE.UTF-8` (`p3loc.out`): `xml has '2.5': 0 has '2,5': 1`,
  `to_string 2011-01-01T12:00:00.500.000Z`, `'State vector 1.500'`; `p4.cc`: written under de_DE, read in C →
  `Trouble reading file p4_de.xml: input stream error`, and the reverse the same (`p4a.out`–`p4d.out`).

### S13 State vector names are not serialized
- Where: `lib/Support/state_vector.cc:15-16` (no `default_sv_names`), `lib/Support/state_vector_observer.cc:10` (no `sv_name_`)
- Severity: medium
- Kind: correctness
- What: a pickled or deep-copied `StateVector` loses `default_state_vector_name`, an observer loses the names set
  with `sv_name`.
- Suggested fix (small): add both members (with a class version so old archives still load); round-trip tests.
- Verified: `p2.py` S4: `['My pressure']` → `[]`; `['first', 'second']` → `['State vector 1', 'State vector 2']`.

### S14 `Time::frac_year` divides by one day too few; `frac_day_of_year` is 1-based against its comment; neither is tested
- Where: `lib/Support/fp_time.cc:62-73` (denominator `Dec 31 00:00 - Jan 1 00:00`), `49-55`; users
  `lib/Implementation/reference_vmr_apriori.cc:278,316`, `dispersion_fit.cc:70`
- Severity: medium
- Kind: correctness
- What: the year's length is taken as 364 (365 in a leap year) days, so the fraction passes 1 on December 31:
  noon of 2011-12-31 is 2012.0014. The error grows through the year to one day. `frac_day_of_year` returns 1.0 at
  midnight of January 1 where the comment says "days since midnight January 1".
- Why it matters: the secular trend and the seasonal cycle of the reference VMR a priori use it (an error of up to
  0.3 % of a year in the phase; small, but the result for December 31 belongs to the next year).
- Suggested fix (small): denominator `ptime(date(year + 1, 1, 1)) - ptime(date(year, 1, 1))`; decide and document
  the base of `frac_day_of_year` (`dispersion_fit.cc` subtracts 4.1, so check which it expects); tests for January
  1, December 31 and a leap year. Expected results of the a priori tests will move slightly.
- Verified: `p1.cc` T1: `2011-01-01T12:00:00Z frac_year 2011.001374`, `2011-12-31T12:00:00Z frac_year 2012.001374`,
  `2011-01-01T00:00:00Z ... frac_day_of_year 1`. `fp_time_test.cc` has no case for either.

### S15 `HdfFileGenerating` leaves a half-written file under the final name, and deletes the old output first
- Where: `lib/Support/hdf_file_generating.cc:11-20` (destructor calls `close()`, which renames), `40-50` (`remove(fname)`)
- Severity: medium
- Kind: correctness
- What: the class exists "to avoid creating files when an error occurs", but the destructor renames
  `.generating` to the final name whatever happened; only an explicit `abandon()` prevents it. `hdf_file()` removes
  an existing final file before the new one is written. In Python `hdf_file()` also returns a wrapper of a reference
  into the object, which dangles after `close()` (suspected, not run).
- Suggested fix (small/medium): the destructor abandons unless `close()` was called (a `std::uncaught_exceptions()`
  check is the smaller change); drop the `remove`, `rename` replaces the old file at the end.
- Verified: `p6.py`: after an exception between two writes `final file exists: True .generating exists: False`,
  `final file has /first: True has /old: False`.

### S16 `StateMappingGaussian` accepts any number of coefficients
- Where: `lib/StateMapping/state_mapping_gaussian.cc:59-119` (`ngaussians = (rows - 1) / 2` at 84)
- Severity: medium
- Kind: robustness
- What: with 1 or 2 coefficients no Gaussian is evaluated and a profile that doesn't come from the input is scaled
  and returned; with an even count the last coefficient is ignored. Also: `component` is resized twice after being
  constructed with that size, `total_optical_depth` is computed twice, the doc comments name parameters that don't
  exist (`Press`, `Linear_AOD` on the wrong functions), the class comment says absorbers and the code aerosol.
- Suggested fix (small): throw unless `rows >= 3` and odd; tidy the rest.
- Verified: `p2.py` M3: 1 and 2 coefficients → `[0. 0.00090909 0.00090909]`; 3 and 4 give the same
  `[0.00076564 0.00081298 0.00050306]`.

### S17 A Python `StateMapping` subclass cannot give its name to C++
- Where: `lib/StateMapping/state_mapping.i:25` (`%python_attribute(name, std::string)`, not virtual)
- Severity: low
- Kind: api
- What: the director class is declared without `virtual` on `name`, so C++ callers (`StateMappingComposite::name`,
  output) see the base's text.
- Suggested fix (small): declare it virtual in the `.i` (as `named_spectrum.i` does) and have Python override `_v_name`.
- Verified: `p2.py` M4: `python name: mine`, `composite name (C++ calls name()): state mapping, log`.

### S18 `ArrayAd` in Python: size constructors offered for every rank, no `dtype`/`copy` in `__array__`, integer index on rank 2 fails
- Where: `lib/Support/array_ad.i:73-77` (constructors), `103` (`__array__(self)`), `134` (`__getitem__`)
- Severity: medium (the abort) / low
- Kind: api
- What: all five `(n1, ..., nvar)` constructors are declared for each rank. `ArrayAd_double_2(3, 4)` builds a
  3 x 3 value with a 3 x 4 x 4 Jacobian; `ArrayAd_double_1(2, 3, 4)` stops the interpreter with a Blitz assertion
  (undefined in Release). `np.array(a, dtype=float)` raises `TypeError`, numpy 2 warns about the missing `copy`.
  `a2[1]` on a rank-2 array raises `'int' object is not iterable`.
- Suggested fix (small): declare per rank only the constructor with that many sizes (an `%extend` with a check, or
  `#if DIM == n`); `__array__(self, dtype=None, copy=None)`; wrap a bare index into a tuple.
- Verified: `p2.py` A1, A2 (outputs as quoted; A2 → `Assertion 'N_rank >= 2' failed`, signal 6).

### S19 `Time` objects don't compare in Python
- Where: `lib/Support/fp_time.i:179-185` (`__cmp__`, which Python 3 never calls)
- Severity: medium
- Kind: api
- What: `Time.time_unix(100) == Time.time_unix(100)` is `False` (identity) and `<` raises `TypeError`. The `.i`
  also carries 140 lines of a commented-out datetime typemap, and `frac_year`, `frac_day_of_year`, `to_string`,
  `time_iet` are not wrapped.
- Suggested fix (small): `__eq__`, `__lt__`, `__le__`, `__hash__` in the `%extend`; delete the commented block.
- Verified: `p2.py` T1: `equal times a == b: False`, `a < c: TypeError '<' not supported ...`.

### S20 `ArrayAdMapCache::insert` and `ArrayAdVectorCache::insert` keep the old value for an existing key
- Where: `lib/Support/array_ad_cache.h:48-53` (`std::map::insert`), `137-147`; user
  `lib/Implementation/atmosphere_standard.cc:426-429,448-468` (outside my area)
- Severity: medium
- Kind: correctness
- What: a second `insert` with the same key changes nothing (map) or appends an entry that `find` never returns
  (vector). `AtmosphereStandard` recomputes and inserts on every call when `can_cache_channel` is false (the
  default) and then returns `cache[wn]`, the first value ever stored for that wavenumber since the last clear; it
  is right only as long as the cache is cleared at every state change, and the map grows by one Jacobian-carrying
  array per wavenumber although caching is off. The comments of `find` ("STL lower bound") and `operator[]`
  ("will return the closest one") describe something else.
- Suggested fix (small): `insert_or_assign` / overwrite the found entry; in `AtmosphereStandard` return the computed
  value directly when caching is off (for the Implementation reader to confirm).
- Verified: `p1.cc` C1: `after insert(10, 1), insert(10, 2): cache[10] = 1`; `vector cache: 1 entries 2`. The
  `AtmosphereStandard` consequence is from reading.

### S21 `scattering_angle` returns NaN for some exact backscatter geometries, and is a non-inline function in a header
- Where: `lib/Support/angle_util.h:10-26` (`acos(sca_rad)` at 22); user `lib/RadiativeTransfer/raman_sioris.cc:235`
- Severity: medium
- Kind: correctness
- What: the cosine is formed from products and square roots and can leave [-1, 1] by one ulp. The function has
  external linkage in a header: a second translation unit that includes it breaks the link.
- Suggested fix (small): clamp before `acos`, use `sin` instead of `sqrt(1 - cos^2)`, mark it `inline`.
- Verified: `p2.py` G1: `NaN results: 1 of 13122 example (63.0, 63.0, 180.0)` (zenith angles 0..80 in steps of 1,
  azimuth 0 and 180).

### S22 `SpectralDomain::add_padding` pads the finer end by less than asked, and its sample index is 0-based
- Where: `lib/Support/spectral_domain.cc:267-349` (points from `max(spacing_left, spacing_right)` at 287-288, indexes at 304-310);
  users `raman_sioris` tests, `serialize_all_instances_implementation.cc:817`, `python/tests/downstream_contract_test.py`
- Severity: low
- Kind: correctness
- What: the number of added points comes from the larger of the two end spacings and is used on both ends, so the
  end with the smaller spacing gets less than the padding. The returned `sample_index` counts from 0 with -1 for
  padding, where the class says sample indexes are 1-based. A negative padding, or two equal first points, aborts
  (negative or infinite size). The function isn't `const`.
- Suggested fix (small): count the points per end; say in the comment that this index is 0-based (or make it
  1-based with 0 for padding, after checking `raman_sioris`); throw for padding < 0 and spacing 0.
- Verified: `p1.cc` S1: grid 1.0, 1.1, 1.3, 1.7 padded by 1.0 → `0.7 0.8 0.9 1 1.1 1.3 1.7 2.1 2.5 2.9`,
  `sample_index -1 -1 -1 0 1 2 3 -1 -1 -1`; S2, S3 → signal 6.

### S23 `linear_algebra`: `solve_least_squares_qr` overwrites its `const` matrix; `svd` can't be called from Python; `Rcond < 0` isn't what the comment says
- Where: `lib/Support/linear_algebra.cc:64-90` (`GslMatrix Agsl(const_cast<...>(A))` at 68), `20-22,38`; `linear_algebra.i` (`svd`)
- Severity: low
- Kind: correctness / api
- What: `GslMatrix` uses a C-ordered contiguous array in place, so the QR decomposition lands in the caller's `A`
  (the one caller, `radiance_scaling_linear_fit.cc:82`, passes a local). `svd`'s three output arguments are
  non-const array references, for which there is no typemap. The comment of `solve_least_squares` promises machine
  precision for `Rcond < 0`; the code then zeroes nothing. `svd` needs rows >= columns although the comments say
  any M x N. `GslIntegrate`'s `key` argument is ignored.
- Suggested fix (small): copy `A` in the QR function; give `svd` a Python wrapper that returns a tuple or drop it
  from the `.i`; correct the comments.
- Verified: `p1.cc` L1: `A changed: 1 B changed: 0`; `p2.py` L1: `TypeError in method 'svd', argument 2 of type
  'blitz::Array< double,1 > &'`.

### S24 `Poly1d::operator()(const ArrayAd&)` throws when the coefficients have derivatives and the grid has none
- Where: `lib/Support/polynomial_eval.cc:30-36` (result sized with `Arr.number_variable()`)
- Severity: low
- Kind: api
- What: the natural call, retrieved coefficients on a constant grid, fails; `dispersion_polynomial.cc:128-131`
  works around it by giving the grid a zero Jacobian of the right size.
- Suggested fix (small): size the result with the larger of the two variable counts.
- Verified: `p1.cc` P1: `Size of gradient in AutoDerivative doesn't match value you are trying to assign. Size of
  destination is 0 and size of source is 2`.

### S25 `AsciiTableFile` (test support): `skip_rows` loop never counts, a missing file is an empty table, short rows are uninitialised
- Where: `lib/Support/ascii_table_file.cc:17` (`skip_rows++` for `skip_idx++`), `13`, `42`, `53-58`
- Severity: low (used by tests only: `absorber_xsec_test.cc`, `xsec_table_*_test.cc`)
- Kind: correctness / tests
- What: with `skip_rows > 0` the loop runs until the int overflows, reads the whole file away and returns an empty
  table. A file that can't be opened gives 0 x 0 without an error. A row with fewer numbers than the first leaves
  the rest uninitialised, one with more writes past the row (assert in debug), a non-number ends the row silently,
  and a `#` anywhere drops the whole line, data included. Under a decimal-comma C++ locale nothing parses.
- Suggested fix (small): fix the loop, throw when the open fails or a row's count differs, cut the line at `#`.
- Verified: `p3.cc`: `AsciiTableFile(skip_rows=1): 0x0 after 35.98 s`; `missing file: 0x0 (no error)`;
  `ragged table: 3x3 row1 4,4.66541803176e-310`; `row with a trailing comment: table is 1x2`.

### S26 The numpy to Blitz typemaps cast values silently
- Where: `swig_rules/include/swig_array_inc.i` (`to_numpy<T>`: `numpy.asarray(obj, dtype)`), used by every array argument
- Severity: low
- Kind: robustness
- What: a float array given for an `int` argument is truncated, an int64 beyond 32 bits wraps, anything becomes
  `bool`; numpy's `RuntimeWarning` is the only sign. The same conversion runs in overload type checks.
- Suggested fix (medium): convert with `casting="same_kind"` (or check `np.can_cast`) for integer and bool targets.
- Verified: `p2.py` N1: `sample index from [1.9, 2**32+5]: [1 -2147483648]`. (`StateMappingAtIndexes` has its own
  check and refuses a float array: good.)

### S27 Misspelled exception names in the Python layer; `Unit` isn't hashable
- Where: `lib/Support/array_with_unit.i:89`, `lib/Support/array_ad_with_unit.i:74` (`NonImplementedError`);
  `swig_rules/include/swig_pickle.i:67,87,98` (`RuntimeException`); `lib/Support/unit.i` (`__eq__` without `__hash__`)
- Severity: low
- Kind: correctness
- What: the intended messages (index of a rank-4 array; a pickle of another version) come out as `NameError`.
  `hash(Unit("m"))` raises, so a unit can't be a dict key or set member. `ArrayWithUnit_float_1[0]` raises
  `NotImplementedError` because a `float32` isn't a `float`.
- Suggested fix (small): correct the names, add `__hash__` (name and SI conversion), test each branch once.
- Verified: `p2.py` U1: `ArrayWithUnit_double_4[...]: NameError name 'NonImplementedError' is not defined`,
  `hash(Unit('m')): TypeError unhashable type: 'Unit'`. The `swig_pickle.i` lines are from reading.

### S28 Code that cannot compile or cannot be reached
- Where / What (each from reading; "no caller" searched in `lib` C++ and `.i`, `python/`, Lua files in `lib`, the tests and `/data2/smythdata/refractor-muses/python`):
  - `hdf_file.h:652-662`: `read_field_with_unit(Dataname, Start, Size)` uses `res.data`, which doesn't exist; it
    compiles only because nothing instantiates it. The two `Default_unit` overloads (`678`, `698`) test `/Unit` and
    `/Units` but not the lowercase `/units` that `read_units` accepts. No caller of any of the three.
  - `array_with_unit.h:108-146`: the three "rank D-1" three-argument `operator()` templates are symmetric with the
    "rank D-2" ones, so a call that would use them is ambiguous.
  - `scalar_with_unit.cc`: `convert_wave(R, Pixel_grid)` is a template defined in the `.cc` without an explicit
    instantiation (link error on use); `ScalarWithUnit`'s default constructor leaves `value` unset;
    `float_with_unit.i` has no `%template`. Users of the family: only `lib/Implementation/oss_interface.h/.i`.
  - `swig_iostream.i`, `swig_iostream_inc.i`: no `.i` file declares a stream argument other than `print`, which
    `swig_print.i` ignores, so the typemaps are unused. If they are kept: `read` ignores a failed
    `PyBytes_AsStringAndSize` (a text-mode file), `write` passes `(int) n` for `y#`.
  - `linear_algebra.i`: `svd` (S23). `auto_derivative.i`: the `AutoDerivativeRef(T&, Array&)` constructor.
    `hdf_file.i:66`: a template declaration inside `%extend` that generates nothing.
  - `swig_type_mapper.h`: private `cpickle_module/dumps/loads`, copies of the ones in `swig_pickle.i`, unused.
  - Under `HAVE_LUA` (not built in the debug build, not run): `array_with_unit.cc:243-256` registers 2-D and 3-D
    readers that take a 1-D array; `hdf_file.cc:54-63` `hdf_file_read_string_vector_row` ignores `row`.
- Severity: low
- Kind: dead code
- Suggested fix (small): delete or repair each with a test; for the ruling, the `ScalarWithUnit` family and the
  stream typemaps are the two with a case for keeping.
- Verified: by reading and the searches named; the Python-visible ones by `p2.py` (L1).

### S29 Tests that can't tell, and cases that are missing
- Where: `lib/Support/array_ad_cache_test.cc:53-57,62-66,101-105,110-114` (try/catch with `BOOST_CHECK(true)`, against
  the rule in `AGENTS.md`); `auto_derivative_test.cc:135-143` (`array_assignment` has no check);
  `fp_time_test.cc` (no `frac_year`, `frac_day_of_year`, `parse_time` errors); `sub_state_vector_proxy_test.cc` (no
  removal, S7); `state_vector_test.cc` (no reuse after `clear_observers`, S4; no name round trip, S13);
  `hdf_file_test.cc` (no scalar read of a larger dataset, S3; no serialization of a `CREATE` file, S1);
  `linear_interpolate_test.cc` and others (`if(false) std::cerr << d;` left in)
- Severity: low
- Kind: tests
- Suggested fix (small): `BOOST_CHECK_EXCEPTION` with a message predicate; one case per finding above.
- Verified: by reading the files; each missing case is a probe of this report that found a defect.

### S30 Smaller points
- Severity: low; each from reading unless a probe is named
- `unit.cc` parser: run-together text is accepted (`Unit("kmm")` = 1000, `Unit("PA")` = 1e15, peta-ampere), `"1 / cm"`
  and `""` are refused (`p2.py` U1). `unit.h:41-52`: the constructor's parameters are named current then
  temperature, the slots (`units::K` 4, `units::A` 5) and the class comment are the other way round.
- `state_vector.h`: `update_state(X)` keeps an existing covariance of the right size, the comment says a dummy
  identity is set. `add_observer_and_keep_reference` stores the reference before `add_observer` can throw, and
  nothing ever drops `ref_list`.
- `sub_state_vector_array.h`: `SubStateVectorArray2` is a copy of ~190 lines that differs in one base class; an
  unused `used_t(1)`; `mapped_state_covariance` is O(n^4).
- `logger.h:21-24`: only a `std::string`/`const char*` containing a newline flushes; a message ended with the
  character `'\n'` waits for the next string. `lg_write_log_wrap` throws through Fortran frames.
- `serialize_function.cc`: `mark_pointer` serializes the whole object into a string first to find the pointers
  (twice the time and a full copy in memory); `write_file` writes the target in place, so a failed write leaves a
  damaged file where a good one was (write to a temporary and rename).
- `swig_array.i:434,441`: the type check for `std::vector<blitz::Array>` never releases the iterator and leaves a
  Python error set for a non-iterable. `fp_common.i` includes `shared_ptr_type_mapper.i` twice.
- `hdf_file.h`: `read_units`' comment gives another order than the code; fixed-length dataset strings aren't
  trimmed the way attributes are; `hdf_file.cc:471` message lacks its closing quote; `READ_WRITE` needs an
  existing file, which isn't said.
- `array_ad_with_unit.h`: `print` writes only the class name (`p2.py` U1).
- `fp_exception.h`: `range_min_check` accepts NaN, `range_check` refuses it; a comment says `GenericObject` brings
  `enable_shared_from_this`, it doesn't.
- `bin_map.h`: `operator[]` on an empty map dereferences `rbegin()`. `closest_point` of an empty target.
- `rayleigh_greek_moment.cc`: the array of the first call's depolarization factor is returned for every later
  factor (documented in the header; a `Constant` with another factor silently gets the first).
- `default_constant.h`, `old_constant.h`: `DoubleWithUnit(x, "g / mol")` parses the unit text at every call;
  Avogadro's and Planck's constants are the 2002/2006 values (a science decision, noted only).
- Outside my area, seen in passing: `lib/Example/example_level_1b.h:47` reads "altitude" with `units::deg`.

## Themes

- **File names and modes are trusted** (S1, S2, S15, `write_file` in S30): four places where a failure or an odd
  name costs a file. One rule would cover them: write to a temporary and rename, never reopen for writing on load,
  never hand a name to the shell.
- **Bookkeeping on removal** (S4, S5, S6, S7): adding observers is well tested, removing them is not; four defects
  in the same forty lines of behaviour. The Python strategy executor and refractor-muses both reuse state vectors.
- **Copy semantics differ between sibling types** (design, about 8 classes): `ArrayAd` copy-constructs shallow and
  assigns into its storage; `ArrayAdWithUnit` is shallow in both; `ArrayWithUnit` copy-constructs deep;
  `SpectralDomain` copy-constructs data deep but the sample index shallow and assigns deep; `SpectralRange` and
  `Spectrum` copy-construct shallow and assign deep; constructors from arrays (`StateMappingOffset/Scale/AtIndexes`,
  `SpectralDomain`, `SpectralRange`) keep the caller's storage. S11(a) is one result. A sentence in each class
  comment, and "values out are copies" as the rule for accessors that return a member, would remove most surprises.
- **The `ArrayAd` constant/variable distinction leaks** (S8, S9, S10, S24, and `operator==`, `operator<<` ignoring
  `is_const`): five places where a constant operand is the untested branch.
- **Python wrappers that differ from the C++ they wrap** (S11b, S17, S18, S19, S23, S27, S28): 7 findings, each a
  few lines of `.i`; none is covered by a Python test.
- **Comments that describe another function** (S16, S20, S22, S23, S30): about 10 places; cheap to fix when the
  function is touched.

## Not findings

- Reversed, strided, reverse-strided, Fortran-order and transposed numpy arrays arrive with the right values
  (`p2.py` N1), although `PythonMemoryBlock` and the stride arithmetic in `swig_array_inc.i` look fragile on paper.
- Truncated pickles raise `UnpicklingError`; an XML archive with a negative array size is refused ("input stream
  error"), one with a size of 2e9 raises `std::bad_alloc` as a `RuntimeError`; a write to `/dev/full` reports "No
  space left on device"; a missing and an empty archive file give clear messages (`p2.py` Z1). Keep `CheckedSink`
  and the error translation in `read_file`.
- `Exception` text, `range_check` messages, the unit parser, `Time::parse_time` and binary archives are the same
  under `de_DE` (`p3loc.out`). The C locale alone (what Python's `locale.setlocale` changes) affects nothing found.
- `Observable` copies its lists before notifying, drops an observer whose `notify_add` throws, and an expired weak
  pointer never matches a reused address. `AutoDerivative`'s `*=` and `/=` are safe against self-aliasing;
  `AutoDerivativeRef::operator=` checks the size before writing.
- `LinearInterpolate` refuses unsorted and repeated x, handles one point, and with `OUT_OF_RANGE_ERROR` refuses NaN
  (`p1.cc` I1); the AD specialization pads constant points to the common variable count.
- `HdfVlenStrings` releases variable-length strings; HDF5 exceptions are wrapped with the file and dataset name.
- `StateMappingAtIndexes` refuses a float array and validates indexes before storing; `StateMappingComposite` keeps
  the name index order.
- `GslMatrix`/`GslVector` free what they allocate; the GSL error handler is off and `gsl_check` reports.
- `FeDisableException`, `fortran_string`, `StringVectorToChar`, `OstreamPad`, `deep_copy`/`detached_copy`: fine.
