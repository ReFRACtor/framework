# FD review, atmosphere and optical properties (Fable, 2026-12-29; code read only). No high or medium finding.
1. low: script/bug_hunt/{spectrum_effect_jacobian,raman_sioris_temperature,surface_pressure_fd}_probe.py pass vector_gas_absorption to AbsorberAbsco.
2. low: OpticalProperties WRT_RT initialized twice overwrites an intermediate_jacobian() the caller holds (optical_properties.cc:243, resize keeps memory); test initialize_twice holds only total_optical_depth.
3. low: release notes lack: moments with Jacobians on LSI/PCA throw; WRT_INPUT with different Jacobian sizes throws; num_jacobians == 0 means detect (was < 0).
4. low: AtmosphereStandard's removed Python overloads: say in the notes to pass None in the 10 argument form.
5. low: AtmosphereStandard still an Observer<Pressure> nothing attaches (only old archives): remove or comment.
6. low: stored values: gas columns of the Jacobian all zero at 13179 (gas doesn't absorb there); value of phase_function_moments_wrt_state_vector not stored.
7. low, old: scattering_sum sizes its Jacobian from Rayleigh; constant Rayleigh with aerosol derivatives in WRT_INPUT adds (n,N) to (n,1).
