# FD review, state vector, mappings, solvers, archives (Fable, 2026-12-29; code read only). No high finding.
1. medium: RadianceScalingSvFit/SvMusesFit: detach (with or without keep) leaves scaling_coeff with the old Jacobian (refreshed only in notify_update).
2. low-medium: AtmosphereStandard sv_jac_size = Sv.state().rows() (06fdd02c) undoes 2369c94e (2019): number of Jacobian variables can differ from the state's size (update_state(ArrayAd)). Notify_remove keeps the old size. Take it from the inputs?
3. low: StateVector::attach raises observer_claimed_size before it refuses, or for an object without elements.
4. low: attach on a vector that still holds the previous layout's state overwrites kept values (after clear_observers(true)).
5. low: Heritage ConnorSolver returns the refused point (bug 316's sibling).
6. low: from_x_subset_exclude_gap differs from muses in edge cases (rounding at the threshold, ValueError for bad input); notes say "the same matrices".
7. note: rename script leaves script/ alone and double-quoted "spec_index".
