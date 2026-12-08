# Review of the open JPL issues against the plan (2026-12-08)

`refractor-framework-ac` (an opus sub-agent, read only; five claims repeated by that session, two more by
refractor-framework-03: the `reference_wn` parameter type and `Skip_jacobian`'s single use) checked
`github_issues_open_2026-12-08.md` against today's code and the plan, at the maintainer's request. The issue
texts themselves couldn't be read (the JPL host isn't reachable): all from the note and the code. **Issues inform,
they don't decide** (maintainer). Corrections to the note are here, not edited into it.

## Per issue: which step closes it, and the check

| # | Note right? | Closed by | Check that shows it closed |
|---|---|---|---|
| 130 | yes | F0 step 9 (bug 86) | `derivative_all_rt/vlidort_rt`: expected failures 11 -> 0 |
| 131 | yes | none (after the plan, a scientist) | `derivative_all_rt/l_rad_rt` expected failures 6 -> 0 |
| 132 | mostly: only the 3M path is corr*(J2S+JFO) (`pca_rt.cc:410-411`); 2M is corr*J2S+JFO (:413-414) | none | the `pca_rt` Jacobian against finite differences |
| 63 | the count is 24 in lib (22 .cc + 2 in `linear_interpolate_ad.h`), and the `max` sites aren't the mechanism (below) | FD1 partly | a new test (below) |
| 83 | yes, but misses the cause: `StandardForwardModel::radiance` passes `Skip_jacobian` to the RT only (`standard_forward_model.cc:76`) | none | `radiance(i, true)` with fluorescence retrieved gives 0 variables |
| 11 | partly: misses `IlsFunction::hdf_band_name` (interface, `.i`, Lua) and `IlsFastApply`'s copy; serialized in `ils_table.cc:13`, `ils_gaussian.cc:12`; creators and Lua pass it; no C++ reader | F1 step 2b only partly (DR4 removes `IlsImpBase`'s pair) | `grep -rn hdf_band_name lib python input` finds 0 |
| 10 | mostly (the `Dispersion` alias still exists, `dispersion.h:12`); bugs 128, 135 are fixed, 88 is F5's | F1 step 2b removes the alias; the rename of `dispersion()` would be FD8 (DR29) | `dispersion.h` gone |
| 59 | yes; the 1e3 comes from g/mol against kg, not Pa; difference 1.4e-4 relative | none | - |
| 9 | yes, but the object can't be dropped: the solar models read `solar_distance()` from it and Lua builds one only for the distance | none | - |
| 47 | `FirstOrderRt` does need the stream count (`first_order_driver.h:24`); one call through the base (`l_rad_rt.cc:132`) plus `HresWrapper`; DR11 never touches `RadiativeTransferSingleWn`, so #47 isn't in DR11's scope | none | - |
| 33 | yes | none | - |
| 34 | missed: the `Absco` base has handled NaN-padded jagged temperature grids since `30ad8442` (2018-11-08), `absco.cc:92-104,234-237`; untested | maybe already done | an `AbscoHdf` test with a NaN-padded Temperature |
| 39 | misses bug 27 and Q38 (the mixed solar and thermal case) | none | - |
| 40 | yes; callers pass TAI93 times; `time_iet` is a sibling with a constant offset | an FB probe only | a test of `time_pgs` against a known TAI93-UTC pair |
| 70 | yes | FD1 (`blocks()`) partly | the maintainer decides |
| 80, 81, 97 | yes | none | - |

**#63's mechanism**: the `max` sites recompute the width each call and can't make it stick. Stored state can:
`AerosolOptical` keeps `nvar` from the state vector's notification (`aerosol_optical.h:28,162`) and sizes its
cache with it; a holder whose state vector is destroyed gets no `notify_remove` (`observer.h:187`, an empty
destructor) and keeps the old width; `RayleighImpBase` guards its cache by a width (`rayleigh_imp_base.cc:72`).
FD1's "seeded on attach" covers a holder attached late, not one left unattached or detached.

## Questions for the maintainer (with the reviewer's recommendation)

1. **#11** (extends DR4, a new question): delete `IlsFunction::hdf_band_name` and the `IlsTable`, `IlsGaussian`,
   `IlsFastApply` copies at F1 step 2b? No C++ reader; refractor-muses' only use is `omi/config` (DR8 removes it);
   but they are serialized, printed, passed by creators and Lua, and `IlsFunction` is a DR10 extension point.
   *Recommended: yes, as a new row.*
2. **#10**: close once the alias goes; rename `dispersion()` only if added to FD8. *Recommended: close without the rename.*
3. **#47**: move `number_stream` down? *Recommended: leave it; close #47 with that reason.*
4. **#83**: should the spectrum effects and the instrument honour `Skip_jacobian`? To rule before bug 31 is fixed
   (that fix makes two more effects widen the spectrum). *Recommended: pass the flag through at FD4, or accept
   today's behaviour in writing.*
5. **#63**: FD1 adds a test (radiance and Jacobian with N elements, shrink the state vector, check the column
   count and a finite difference; again with a holder left unattached); close #63 if it passes. *Recommended: do it.*
6. **#9**: close (the object is needed for the solar distance). *Recommended: close.*
7. **#34**: an `AbscoHdf` test with NaN padding; close if it passes. *Recommended: do it.*
8. **#39**: decide at FD4 whether the mixed solar and thermal case is refused or documented (bug 27); keep #39
   open as physics.
9. **#59, #33**: for a scientist; add to James McDuffie's list.

## Possible bugs (by reading, not run): bug list rows 165 to 168
