# Actions on the JPL GitHub issues, for a session on `rifle` (plan §17)

Written by the sessions running the plan (frenchpeas can't reach JPL); the rifle session does each and marks it
done. Newest at the end.

| Date | Issue | Action | Reason, with the commit or note | Done |
|---|---|---|---|---|
| 2026-12-08 | #47 | close | Ruled 2026-12-08: `RadiativeTransferSingleWn::number_stream()` stays; `FirstOrderRt`'s driver uses the stream count and `LRadRt`/`HresWrapper` call it through the base (`github_issues_review_2026-12-08.md`, `a0244d32`) | |
| 2026-12-08 | #9 | close | Ruled 2026-12-08: the Doppler shift object can't be dropped when no shift is wanted; the solar models read `solar_distance()` from it (`github_issues_review_2026-12-08.md`) | |
| 2026-12-08 | #11 | comment | To be closed by F1 step 2b, which now deletes `hdf_band_name` from `IlsFunction`, `IlsTable`, `IlsGaussian`, `IlsFastApply` (ruled 2026-12-08) | |
| 2026-12-08 | #10 | comment | To be closed when F1 step 2b removes the `Dispersion` alias; no rename of `dispersion()` (ruled 2026-12-08) | |
| 2026-12-08 | #63 | comment | FD1 adds a test of a shrinking state vector; closes it if it passes; possible bug list row 165 | |
| 2026-12-08 | #83 | comment | FD4 passes `Skip_jacobian` through to the spectrum effects and the instrument (ruled 2026-12-08); bug list row 166 | |
| 2026-12-08 | #34 | comment | The `Absco` base has handled NaN-padded temperature grids since `30ad8442` (2018); a test is to be added, closing it if it passes | |
| 2026-12-08 | #59, #33 | comment | Added to James McDuffie's list as science questions | |
| 2026-12-08 | #40 | comment | Possible bug list row 167 (`time_pgs` and leap seconds), for Phase FB's probe | |
