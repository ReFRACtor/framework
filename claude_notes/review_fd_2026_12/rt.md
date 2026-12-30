# FD review, RT, forward model, instrument, value types (Fable, 2026-12-29; code read only)
1. high for Lua: sample_grid.cc:22 still registers SampleGrid::sample_grid: the Lua build doesn't compile.
2. medium/low: Python spec.spectral_range no longer shares with the Spectrum (deep copy constructor), so a Python SpectrumEffect can't change the spectrum; two copies per access. Level1bCache.radiance(i) the same.
3. low, suspected: has_unsaved_settings true after a thermal calculation without thermal scattering (LIDORT writes checked flags back).
4. low, test gap: nothing fails with b0931f06 undone; PCARt not in reused_rt_test.
5. low: Python OSSForwardModel keeps its spectral grid when a part is replaced.
6. low: ChapmanBoaRT's units (no sr^-1) make a radiance not convertible to a per steradian Level 1B's: say so in the notes.
Smaller: LRadRtBase::notify_update still reads the ground; IlsInstrument with Skip_jacobian drops the uncertainty; half restored settings after direct Fortran writes (warned).
