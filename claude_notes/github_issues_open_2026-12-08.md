# Open JPL GitHub issues, and where they touch the modernization (2026-12-08)

The JPL repository (`github.jpl.nasa.gov/refractor/framework`) can't be reached from frenchpeas, so this file
carries its open issues to the modernization sessions. It is a list of what we might do, and of what the plan
already does that would close an issue. **It is not a source of decisions** (maintainer, 2026-12-08): most of
these issues are from 2017 to 2021, and what they ask may no longer be wanted. A change suggested by an issue is
brought to the maintainer as a new row, like anything else added during a phase (plan §10, "The design changes
grow into a rewrite"). When a step of the plan closes an issue, write it in the progress log with the issue
number, and the maintainer (or a session on rifle) closes it on GitHub.

## What was done on 2026-12-08

Of 53 open issues, 35 were closed on rifle the same day, each with a comment giving the evidence:

* **Done or no longer relevant** (checked against `develop_2_0`): #12, 18, 23, 27, 35, 38, 49, 67, 71, 74, 75,
  76, 77, 78, 87, 90, 92, 96, 102. #27 (the long tests' expected values) is now bugs 11 and 12 of the bug
  list.
* **Not planned:** the renames #2, 3, 4, 8, 13, 15, 44, 86; #17 (rearrange the source tree); #7 (UDUNITS);
  #26 and #65 (macOS); #93 (OSS integration, which MUSES does in refractor-muses); #30 (Level1bApodization);
  #21 and #37 (doxygen; not re-checked, closed at the maintainer's word). Some of these overlap the plan's
  own renames (DR29: `spec_index` to `sensor_index`, `number_spectrometer`); the plan's rulings stand, the
  closed issues don't argue for more.

18 remain open: the three filed that day (#130 to #132) and fifteen older ones.

## The open issues

"Plan" says where the modernization already touches the code. "Could fold in" is a suggestion for the
session doing that step, to bring to the maintainer, not a ruling.

### Already tracked by the plan (the bug list)

| # | Issue | State in the code | Plan |
|---|---|---|---|
| 130 | `VlidortRt`'s aerosol Jacobian has the wrong sign for the b1 greek matrix element | Bug list row 86; `james_mcduffie_list_2026-12-07.md` item 7 | Filed from the bug list. A fix closes it. |
| 131 | `LRadRt`'s Jacobian with respect to the surface albedo is 2 to 4% off finite differences | Bug 87, ruled 2026-12-08: today's behaviour is kept, snapshot tests stop it changing | For a scientist after the plan; not modernization work (`issues_to_file_2026-12-08.md`) |
| 132 | `PCARt`'s Jacobian leaves out d(corr)/dx | Bug 156, ruled as 131 | As 131 |

### Code the plan already changes: could fold in

| # | Issue (year) | State in the code | Where the plan touches it | Could fold in |
|---|---|---|---|---|
| 63 | Jacobian size changes between retrieval steps; `nvar = max(a.number_variable(), b.number_variable())` sticks at a larger size when the state vector shrinks (2019) | 21 `std::max(...number_variable()...)` sites in `lib/**/*.cc` | **FD1 (DR21): derivatives seeded on attach**, the state vector's blocks; DR24 (one invalidation channel) | FD1 could add a test: a retrieval where the state vector shrinks between steps, with each cached `nvar` checked. If seeding on attach makes the `max` pattern unnecessary, the issue can be closed with that test |
| 83 | `FluorescenceEffect` always returns an `ArrayAd` with the full number of variables, even when no Jacobian is asked for, so the ILS convolves every Jacobian column (2019) | Still so: `fluorescence_effect.cc:86-87` sizes from `f_surf` and the O2 column, and lines 110-111 then widen `rt_solar_rad` to match | Bugs 5, 37, 48, 122 are on the same class (FT, F0 step 9) | When bug 122 (the `StateMapping` never applied) is fixed, check this too: with a constant input, the output should have 0 variables. Cheap, and a test is easy |
| 11 | Remove `hdf_band_name` from the C++ classes; push it to the configuration (2017) | `IlsTable` and `IlsGaussian` still take and return it (`ils_table.h:57,75`, `ils_gaussian.h:16,25`) | **F1 step 2b (DR4)** deletes `IlsImpBase::band_name` and `hdf_band_name`, whose serialized members go | Check whether the `IlsTable`/`IlsGaussian` copies are in DR4's scope. If they are, F1 step 2b closes #11; if not, they are a new row for the maintainer (refractor-muses and the creators would have to be searched first) |
| 10 | `SpectralWindowRange` shouldn't use the `Dispersion`/instrument classes; give it the sample grids instead (2017) | It holds `std::vector<shared_ptr<SampleGrid>>` (`spectral_window_range.h:37-41,107`), set after construction. The `Dispersion` type is gone, only the name remains | **F1 step 2b (DR4)** deletes the `Dispersion` alias and files; bugs 88, 128, 135 are on this class | Mostly done already (it holds `SampleGrid`, not `Dispersion`). Once the alias goes, the remaining ask is a rename of `dispersion()`; decide whether that is still wanted, else close |
| 59 | The Rayleigh "Avogadro" constant `a0 = 6.02297e26` (2019) | Still in `rayleigh_imp_base.cc:82` with its "not sure what this number is" comment. The 2019 discussion: it is per kmol, with the 1e3 from Pa; the digits are an old value. `RayleighBodhaine` uses 6.0221367e23 | DR16/FD5 touch the optical properties, not this; the snapshot tests hold today's numbers | Not a refactor: changing the digits changes results (about 1e-4 relative). At most, replace the comment with the unit (particles per kmol) while the file is open. The value is for a scientist, like #131 |
| 9 | `SolarDopplerShiftPolynomial`'s `apply_doppler_shift` flag should be the presence or absence of the object (2017) | Still a constructor flag (`solar_doppler_shift_polynomial.cc:123`), serialized | Not in the plan. DR32 adds keywords and `None` for optional arguments at F5 | Only if the maintainer wants it: the flag is serialized and the creators set it. Otherwise leave it |
| 47 | `RadiativeTransferSingleWn` requires `number_stream()`, which `FirstOrderRt` etc. don't need; it is there for `LRadRt` (2018) | Still pure virtual (`radiative_transfer_single_wn.h:36`) | **DR11 (FD4, then F5)** narrows `RadiativeTransfer` and merges its bases; `RadiativeTransferSingleWn` is "the seam LSI, PCA and LRad compose on" (architecture review) | The same kind of narrowing as DR11. A session at FD4 could check who calls `number_stream()` and bring a row: move it down to the drivers LRad needs, or leave it |

### Not touched by the plan

These stay open as possible later work; nothing in the plan needs them.

| # | Issue (year) | State in the code | Note |
|---|---|---|---|
| 33 | 2stream's `stream_value`: the documentation says 0.5 for scattering and sqrt(1/3) for thermal; the NIR default is the other way round (2018) | `twostream_driver.cc:326-329`: `do_fullquadrature` gives sqrt(1/3), otherwise 0.5; the comment at line 283 says `false` is only for comparison against LIDORT | A science question (which value the retrievals want), not checked here. Could go to James McDuffie with the RT questions |
| 34 | The ABSCO HDF format should allow a different number of temperatures per pressure (2018) | `AbscoHdf` reads a rectangular `Temperature` field | File format work |
| 39 | Give the solar model to the RT as its source in the region where solar and thermal overlap, instead of scaling afterwards (2018) | Not done | RT and physics work |
| 40 | Leap seconds in the time conversions (2018) | Not done. The architecture review's §5 item 6 has a related suspicion: `Time::time_pgs` uses a constant offset, so if PGS time is TAI93 it is off by the leap seconds since 1993 | If Phase FB probes `time_pgs` (plan, FB's list), the answer bears on #40 |
| 70 | Track a name for each Jacobian column alongside `ArrayAd` (2019) | `ArrayAd` has no names; the names come from `StateVector::state_vector_name` | FD1's `blocks()` (named blocks with start and length) gives most of what is asked, at the state vector instead of on each array. When FD1 is done, decide whether that is enough to close it |
| 80 | The aerosol property file should hold the reference wavelength (2019) | `reference_wn` is still set in the configuration | Data format work |
| 81 | Chain rule math functions (`exp`, `log`, ...) for `ArrayAd` as `AutoDerivative` has (2019) | Not done | refractor-muses asks for the same thing (vectorised `ArrayAd` arithmetic from Python, architecture review §4, "wish list"). DR31 (F5) adds operators on the value types, not these. A candidate for after F5 |
| 97 | A script to convert cross section data to a binary format that carries its conversion factors (2021) | Not done (`XSecTableSimple`, `AbsorberXSec`) | Data work |
