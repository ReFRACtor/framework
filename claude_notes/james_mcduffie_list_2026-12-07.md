# For James McDuffie: what the 2.0 design sitting decided that touches his work (2026-12-07)

From the FT2 sitting of 2026-12-07 (`architecture_review_2026-12-07.md` §4 has each ruling;
`modernization_plan.md` the steps). For the maintainer to send or talk through: nothing here has been sent.
His RT work of 2026-11-30 to 12-03 (multi-view, thermal) is merged into `develop_2_0` (`jpl_master` at
`a4d71eea`), so no step waits for him; the design changes go on top of it.

## Tell him

1. **`clone()` is removed from all components** (DR1), his `GroundRossLi::clone` included
   (`ground_ross_li.h:97`, `.cc:126-131`, `.i:31`) and the two checks of it (`ground_ross_li_test.cc:68-78`,
   `python/test/ground_ross_li_test.py:62-63`). A copy through serialization takes its place. A class arriving
   from `master` shouldn't bring a `clone()`.
2. **`RtAtmosphere` keeps one route to the layer properties, `optical_properties()`**, plus the blackbody
   functions (DR15). The `*_wrt_rt` functions become methods of `AtmosphereStandard`. His multi-view bodies in
   `spurr_rt.cc` (`:394-398`, `:441-446`) are rewritten to it; new RT code should call only
   `optical_properties()`.
3. **`OpticalProperties` becomes one concrete class** with a Jacobian-basis setting, the LSI and PCA forms thin
   subclasses (DR16). The `total_*` accessors and `intermediate_jacobian` that `SpurrRt` uses stay.
4. **`AtmosphereStandard` gets one constructor** (DR18); `rh`, `constant` and the argument order are kept, so
   `python/test/thermal_rt_test.py` doesn't change.
5. **`ForwardModel::setup_grid()` becomes a deprecated function that does nothing** (DR13); the grid is built
   in the constructor.
6. **`RadiativeTransfer` keeps only `reflectance`**; the Stokes functions move to
   `RadiativeTransferFixedStokesCoefficient`, so `SpurrRt` and his tests are unaffected (DR11). The name
   `reflectance` stays; **the unit label of a thermal result is wrong today** (always `sr^-1`: bug 27) and
   gets fixed.
7. **`spec_index` becomes `sensor_index`** (DR29), by a script committed to the repository and run right after
   a merge of JPL's `master`; he can run the same script on his branch before merging.
8. **His multi-view work and the `GroundRossLi` creator stay as they are.** One set of driver functions over
   N geometries (DR37) was proposed and **not taken**.
9. **`rt_driver_compare.{h,cc}` and `rt_driver_scenario.{h,cc}` are deleted** (his unfinished files of
   2024-11-13, never in the build; they would not compile as written). `thermal_jacobian_check.h`, the VLIDORT
   against LIDORT consistency test and the multi-view tests do that job now. They stay on `maintain_1.12`.
10. **The MUSES-specific files leave framework** (DR8): `muses_osp.py`, `config/muses_simulation.py`,
    `factory/creator/muses.py`, `factory/creator/gmao.py`, `input/gmao.py`. **`omi/config` in refractor-muses
    is removed with them**; refractor-muses' own `osp_reader.py` and `gmao_reader.py` are the maintained
    readers.
11. **The factory and creator layer stays, whole**: a creator is kept if its C++ class is kept, fixed if
    broken (six are: bugs 20, 23, 26) and given a test.
12. **Kept for testing or later use, some in a new `Heritage` area** (`lib/Heritage`, `rf.heritage`): the
    Connor solver, the executor with `output/` and `run_rf_config.py`, `Level1bInfo`. Deleted from his
    Python: `plot.py`, `safe_matplotlib_import.py`, `executor/testing.py`, `bin/construct_config_diagram.py`,
    `bin/write_optical_properties.py`; `support/utils/create_solar_tables.py` is replaced by a program that
    takes band ranges directly.

## Ask him (the default taken if he has no view is in brackets)

1. Does he plan more multi-view work (first order, thermal multi-view, another geometry mode), and for which
   instrument? [the feature stays as it is]
2. Would he want one set of driver functions over N geometries, with the single-view ones kept as N = 1
   wrappers? [no: the two sets stay]
3. Should the default VLIDORT and LIDORT geometry limits stay, so that only the `multiview` build variant
   tests VLIDORT multi-view? [stay]
4. Does anything of his still use framework's MUSES simulation path or `omi/config`? [no: both are removed]
5. Is the factory and creator layer still his intended way to configure a new instrument? [it is kept, fixed
   and tested, either way]
6. `RamanSiorisEffect`'s check against MUSES Ring output lives in refractor-muses'
   `tests/unit/raman_effect_test.py` and is built on `omi/config`: is it worth rewriting on refractor-muses'
   own object creator? [yes, in the refractor-muses step after the framework work]

## Added 2026-12-08 (FT3, the maintainer's ruling of the same day)

7. **A sign error in `VlidortRt`'s aerosol Jacobian for the b1 element** (bug list row 86). FT3 compared it with
   finite differences: Q and U with respect to an aerosol (kahn_2b, level 2) come out 1.35e-4 where the finite
   difference is -9.9e-8, and I is off by 0.6 to 2%. By reading: `vlidort_rt_driver.cc:259` divides the signed
   derivative `sign * num` by the unsigned element `pf_in` (`:244-247`), while the element stored is `sign * src`
   (`:181`), so for b1 (sign -1) the relative derivative has the wrong sign. From his VLIDORT vector work of
   2026-09-22 (`a9cd6e48` to `b2eb9bbe`). Does he agree, and does he want to fix it on `master` (it would then
   come over with the next merge)? Until then the test `derivative_all_rt/vlidort_rt` holds today's numbers as
   an expected failure. Filed as JPL issue #130 (2026-12-08). [fixed in F0 step 9 if he has no view]

## Added 2026-12-08 (the old JPL issues, the maintainer's ruling)

8. **JPL #59**: the Rayleigh "Avogadro" constant `a0 = 6.02297e26` in `rayleigh_imp_base.cc:82` (per kmol; an
   old value, 1.4e-4 relative from today's; `RayleighBodhaine` uses 6.0221367e23). Should it change? Changing it
   changes results; today's value is kept until he says.
9. **JPL #33**: 2stream's `stream_value` (`twostream_driver.cc:326-329`): `do_fullquadrature` gives sqrt(1/3),
   otherwise 0.5; the documentation in the issue says the reverse for scattering and thermal. Which do the
   retrievals want?

## Added 2026-12-13 (the maintainer's ruling on triage T16)

10. **Bug 193, the b2 sign for nstokes 4: the sign was wrong, fixed on `develop_2_0`.** (He already knows of the problem itself.)
    `VLidortRtDriver` puts b2 into both greek slots it fills with sign +1 (`greek_slot` 11 and 14, `derooij_elem`
    5), where VLIDORT's F-matrix supplement documents GREEKMAT(L,N,12) = -b2 and (L,N,15) = +b2
    (`vfzmat_Master.f90:148-157`). A probe (`script/bug_hunt/vlidort_greek_sign_probe.py`) makes the greek coefficients of one aerosol both
    through VLIDORT's `vfzmat` and through framework's driver and compares them slot by slot: every slot agrees but
    (3,4), where `vfzmat` has -b2 and the driver had +b2. Fixed on `develop_2_0` only (not backported; he works on
    `master`), with a C++ test (`vlidort_driver/greek_matrix_convention`). Does he
    agree with the result? `master` and 2.0 are brought to agree after he has verified it.

11. **`Level1bScaleRadiance` passes the uncertainty through unscaled** (handoff question 51, 2026-12-13).
    `radiance()` multiplies the radiance by the band's factor and returns the wrapped `Level1b`'s uncertainty
    unchanged (`level_1b_scale_radiance.cc:28`), as his original test of 2016 (`394ff049`) checks. Intended (the
    scaling corrects a bias, not the noise), or should the uncertainty scale by |factor|? [documented as intended
    if he has no view]
