# The review of Phase FD (2026-12-29)

Three Fable sessions read the phase's changes (`BRIEF.md`; findings in `atmosphere.md`, `state.md`, `rt.md`). An Opus session that wrote
neither the code nor the reviews then checked the findings and the first version of the fixes, by reading only.

## What the check of the fixes changed

* A new test (`atmosphere_standard/state_of_other_variables`) updated a state vector the atmosphere isn't in: it proved nothing. Corrected.
* An atmosphere added to a state vector without a state counted one variable (an empty `ArrayAd` has `number_variable() == 1`), where the
  code before had none. refractor-muses can do this when a step retrieves nothing. Corrected, with a test.
* `total_single_scattering_albedo`, `rayleigh_fraction` and `aerosol_fraction` lost derivatives as the two totals did; `AerosolOptical`
  needed the atmosphere's change. Corrected, with tests.
* An object without elements attached past the end made `update_state` and the names throw. Corrected, with a test.
* `L_Rad` read the surface type during a notification as well as at the start of a calculation: only the second is left.
* **One claim was wrong:** a false warning about unsaved settings with sun and thermal emission but no scattering of it. LIDORT and VLIDORT
  refuse that combination, so no calculation ends there. The test checks the refusal.
* One of the reviews' claims was wrong too: `spectrum.spectral_range.data[:]` never could be written in Python, only `data_ad[i] = ...`.

## Findings left as they are

| Finding | Why |
|---|---|
| atmosphere 6: gas columns of the stored Jacobian are zero at 13179 cm^-1 | the gas columns are covered by the forward model's tests |
| state 4: `attach` on a vector that holds the state of another layout | in the documentation and the release notes |
| state 6: `from_x_subset_exclude_gap` differs from refractor-muses in rounding at the threshold | the notes say "for a grid that is in order" |
| state 7: the rename script leaves `script/` alone | meant |
| rt 4: nothing fails when the read at the calculation's start is undone; `PCARt` with a changed number of layers isn't tested | open test gaps |
| rt 5: `OSSForwardModel` keeps its grid when a part is replaced | in the release notes |
| rt, smaller: settings half restored after direct writes to the Fortran types | a warning says so |
| only the atmosphere removed while the ground stays in the state: the ground's derivatives are left out | rare; a whole state is attached and removed together |
