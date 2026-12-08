<!-- Reviewer report, 2026-12-07, for the plan review of that day. Design review: state, observers, state mapping, solvers and cost functions.
     Written by a read-only sub-agent and saved unedited by the lead session. A reviewer's claim is not
     a verified fact: ../architecture_review_2026-12-07.md says which claims the lead checked, and it wins
     where the two differ. -->

# Design review: state/observer/mapping (A) and solver/cost-function (B)

Read-only; nothing was built or run, so every behavioural claim is from reading the code. Framework paths are relative to `/data2/smythdata/refractor-framework`; `muses:` means `/data2/smythdata/refractor-muses/python/refractor`. Only framework's own code, its Python, its Lua config and refractor-muses were checked as users; other downstream repos were not. Virtual counts are `virtual` lines per header, destructor included.

## 1. Verdicts

**A. The core idea is sound; three things around it are not.** `StateVector` broadcasting to weakly-held observers that each own a slice is fine, and lifetime handling (`this_obj`, registration from constructors) works. The problems:
1. State-vector layout is a side effect of `add_observer` call order, and attachment is a separate step nobody checks.
2. `StateMapping` is not a pure function (two implementations stash component state in it) and serves two different roles.
3. `clone()` is a 40-declaration pure-virtual family with no production caller and inconsistent semantics.

The `SubStateVectorArray<Base>` mixin works but is what forces virtual inheritance, two-phase `init()`, and the nanobind "director in a diamond" cases. A held parameter block would be cleaner, but it is the one large change here: "consider", not "do". AutoDerivative leakage is real but intrinsic to forward-mode AD: leave it.

**B. Two parallel solver stacks, and the newer one is over-layered.** The legacy Connor chain duplicates the `ProblemState`/`NLLSSolver` hierarchy; `ConnorSolverMAP` is the same algorithm ported, and `ErrorAnalysis` branches between the two. The newer hierarchy has layers with zero or one implementer, a dead status protocol, about ten never-called convenience methods, and four copies of the "current x". refractor-muses uses only `NLLSMaxAPosteriori` + `MaxAPosterioriSqrtConstraint` as an "evaluate at x, then query" object and re-implements Levenberg-Marquardt in Python. The MAP layer is the valuable part; the scaffolding around it can shrink.

## 2. Class diagrams (`v` = virtual inheritance, `[n]` = concrete implementers)

```
GenericObject                         (virtual base of everything)
├ Printable<T>                        CRTP; print / desc / print_parent
├ Observer<T>                         typed; about 40 notify_update overrides, 23 ignore the argument
│ └ StateVectorObserver               +sv_name_; 23 headers derive (Pressure, Ground, Absorber, RtAtmosphere, Instrument ...)
│   └v SubStateVectorObserver         pstart/plen, sv_full/sv_sub; 2 pure
│      ├v SubStateVectorArray<Base>   (v Base, v SubStateVectorObserver) coeff, cov, mapping
│      │    ├v 11 *ImpBase            (26+ direct concrete derivations)
│      │    ├  6 classes deriving directly (PcloudDirect, EmpiricalOrthogonalFunction ...)
│      │    └v GenericStateImpBase    [2, both muses Python]
│      ├v SubStateVectorArray2<Base,ObservableBase>  [1: ObservationSvImpBase; 4 muses Python]
│      └v SubStateVectorProxy         [1: GroundCoxmunkPlusLambertian]
├ CacheInvalidatedObserver            untyped; CalculationCache<T> [5 users], CalculationCacheIndexed<T> [1]
├ Observable<T>                       weak olist + weak colist + strong ref_list; 33 classes repeat add/remove_observer
│ └ StateVector                       x_ (ArrayAd, identity jacobian), cov_, pstart counter, default names
└ StateMapping                        7 virtual, 1 pure (clone)
     [9 C++: Linear, Log, Offset, Scale, Gaussian, BasisMatrix, AtIndexes, Composite, Interpolate x4; 1 muses]
Non-state ImpBases: IlsImpBase, RayleighImpBase, XSecTableImpBase, OpticalPropertiesImpBase (caching/helpers only)
```

```
ProblemState (X)
├v CostFunc → v CostFuncDiff → v NLLSProblem
│      [NLLSMaxAPosteriori, NLLSMaxLikelihood, NLLSProblemScaled, FmNLLSProblem (dead), 9 test problems]
├v CostFuncState → v CostFuncDiffState         [0 derivers]
├v NLLSProblemState (R, J)                     mixed into the NLLS adaptors
└v ModelState (M, K) → v ModelMeasure          25 virtuals
     ├v ModelMeasureStandard                   FM list, Observation list, StateVector
     ├v MaxAPosteriori (Xa, Sa, chol)          [MaxAPosterioriStandard, MaxAPosterioriSqrtConstraint]
     └v MaxLikelihood (empty)                  [BardMLProblem, MeyerMLProblem: test problems only]
NLLSMaxAPosteriori : v NLLSProblem, v NLLSProblemState; holds shared_ptr<MaxAPosteriori>; director

IterativeSolver (Observable; accepted points; status)
├ CostMinimizer → CostMinimizerGSL             [1; tests only]
└ IterativeSolverDer                           [1 deriver] → NLLSSolver
     ├v NLLSSolverGSL → v LMSDER, v LMDER      (framework Python creators, Lua)
     ├v NLLSSolverGSLSM                        (tests only)
     ├  NLLSSolverLM                           (framework creator; muses omi config)
     └v ConnorSolverMAP                        (+ConvergenceCheck)

Legacy, outside IterativeSolver:
CostFunction → ConnorCostFunction [1];  ConvergenceCheck → ConnorConvergence [1]
ConnorSolver (Observable<ConnorSolver>) + ConnorSolverState + ConnorIterationLog
ErrorAnalysis(ConnorSolver | MaxAPosteriori), dynamic_casts to AtmosphereStandard
InitialGuess / CompositeInitialGuess / InitialGuessBuilder;  Output → OutputHdf   (Lua / L2FpConfiguration only)
```

## 3. Table

| Class | virt (pure) | Implementers / users | Verdict | Evidence |
|---|---|---|---|---|
| `Observer<T>` / `Observable<T>` | 13 (2) | everywhere | sound, redundant channel | Typed and cache channels overlap; 23/40 handlers ignore the argument |
| `CacheInvalidatedObserver`, `CalculationCache` | 4 / 1 | 6 C++; muses holds it as a member (`muses:muses/muses_altitude_pge.py:58`) | sound | The channel most edges actually need |
| `StateVector` | 5 (0) | all | leaky | `observer_claimed_size` is a public settable counter (`state_vector.h:123-129`), never reduced on remove |
| `SubStateVectorObserver` | 9 (2) | all state classes | sound | Slice bookkeeping is small and correct |
| `SubStateVectorArray<Base>` | 9 | 17 SWIG instantiations | works, costly | Virtual bases, `init()` instead of constructors (`sub_state_vector_array.h:19-37`) |
| `SubStateVectorArray2` | 9 | 1 | redundant | 155-line copy differing in one line (105 vs 261) |
| `SubStateVectorProxy` | 4 | 1 | sound, niche | |
| `GenericState` + `ImpBase` | 11 (1) | 2 muses classes | redundant if blocks are held | Exists only because Python can't use the template (`generic_state.h:14-21`) |
| `*ImpBase` (state ones) | ~9 each | 26+ | sound, inconsistent | Four hand-rolled `cache_stale` flags beside `CalculationCache` |
| `StateMapping` | 7 (1) | 9 C++ + 1 muses | leaky, two roles | Stateful implementations; `jacobian_retrieval` has one caller class |
| component `clone()` | 40 pure decls | 123 impls; 0 production callers | near-dead, inconsistent | Proposal 1 |
| `ProblemState` | 11 (0) | base of all | sound idea, over-virtual | `set()` used once (`connor_solver_map.cc:118,124`) |
| `CostFunc` / `CostFuncDiff` | 11 (1) each | only via `NLLSProblem` | fat | `message_t` never set; `cost_gradient(_x)`, `gradient_size`, `zero_num_evaluations` have 0 callers |
| `CostFuncState`, `CostFuncDiffState` | 5 | 0 | dead | Named only in a comment (`nlls_problem_state.h:18-22`) |
| `NLLSProblem` | 14 (3) | 3 real + test problems | sound core, fat edge | `residual_jacobian(_x)` called only from tests |
| `ModelMeasure` | 25 (2) | 2 real | fat | Implementers override 5 `_eval` + `parameters`; `model_x`, `model_jacobian`, `measurement_computed`, `uncert_weighted_jac_inner_product` have no outside caller |
| `MaxAPosteriori` | 16 (0) | 2 | sound | Used by framework Python, muses, `ErrorAnalysis` |
| `MaxLikelihood` | 3 (0) | test problems only | near-dead | Empty class body |
| `MaxAPosterioriSqrtConstraint` | 13 | muses (7 files) | sound, one wart | 7-argument `get_state`/`set_state` (`.h:136-150`) |
| `NLLSMaxAPosteriori` | 9 | framework Python, muses | sound | muses' subclass overrides no C++ virtual |
| `IterativeSolverDer` | 3 | 1 deriver | redundant layer | Adds one vector |
| `CostMinimizer(GSL)` | 2 | tests; Lua use commented out | near-dead | |
| `NLLSSolverGSLSM` | — | tests only | near-dead | No creator, no Lua |
| `ConnorSolver`, `CostFunction`, `ConnorCostFunction`, `ConnorIterationLog`, `ConnorSolverState` | 14 / 3 (1) | Lua; one broken Python creator | redundant | Proposal 6 |
| `ConvergenceCheck` | 5 (2) | 1 | sound enough | 4 output arguments (`convergence_check.h:215-220`) |
| `ErrorAnalysis` | 1 | Lua, tests; muses has its own | leaky | 5 `if(solver) ... else` branches (`error_analysis.cc:69,177,191,205,265`) |
| `InitialGuess*`, `Output*` | 5–46 | Lua / `L2FpConfiguration` only | legacy | Neither Python consumer uses them |

## 4. Ranked proposals

**1. Delete the component `clone()` family. Do in 2.0, before the mechanical conversion.**
- **No production caller.** Every non-test `->clone()` on a component in `lib/` sits inside another `clone()` body. Top-level callers are 7 C++ test files (29 calls in `atmosphere_standard_test.cc`) and one Python test. muses writes 10 `def clone` only because it is pure virtual.
- **Coefficient convention differs.** Five clones pass retrieval-view `coeff` to a constructor that applies `retrieval_state` again: `temperature_level.cc:83`, `aerosol_extinction_level.cc:25`, `pcloud_direct.cc:38`, `scale_cloud_direct.cc:34`, `surface_temperature_direct.cc:38`. With a log or at-indexes mapping this is wrong. Others map first: `absorber_vmr_level.cc:87`, `ground_lambertian.cc:181`, `dispersion_polynomial.cc:147`.
- **Sharing structure is lost.** `AtmosphereStandard::clone` clones pressure, then every child clones it again (`atmosphere_standard.cc:517-548`, `absorber_absco.cc:705`, `absorber_vmr_level.cc:86`, `aerosol_optical.cc:369`). The clone has five or more `Pressure` objects where the original shares one. `attach_children_to_sv` attaches only `pressure_ptr()` (`:613`), so a clone attached to a state vector with retrieved surface pressure would be internally inconsistent.
- **Other defects.** The mapping is sometimes cloned, sometimes shared (`ground_lambertian.cc:185`). `StateMappingGaussian::clone` drops `min_desired` (`state_mapping_gaussian.h:30`). `GenericStateImpBase::clone` returns an empty object (`generic_state.h:59-60`). `AbsorberXSec::clone` is shallow (`absorber_xsec.cc:224`).
- **After:** one `deep_copy(obj)` through the existing serialization, which preserves sharing, for the tests that want a frozen copy.
- **Blast radius:** 40 headers, about 60 `.cc`, 40 `.i` lines, 7 test files; muses deletes 10 methods.
- **Risk:** serialization is compile-optional (`FP_HAVE_BOOST_SERIALIZATION`). If that must stay optional, keep `clone` on `AtmosphereStandard` only and fix it.

**2. Make state-vector layout explicit and attachment checkable. Do in 2.0; the API before, enumeration with the pointer conversion.**
- Layout is whatever order `add_observer` was called in (`sub_state_vector_observer.h:59-65`). `attach_children_to_sv` reproduces "the historic order" by hand (`atmosphere_standard.cc:601-631`); Lua needs 13 overloads (`state_vector.cc:37-136`).
- muses knows each element's offset, so it sets `observer_claimed_size = pstart`, attaches, then restores it (`muses:muses/current_state.py:664-670`), from 26 call sites.
- An unattached component silently stays constant with a zero Jacobian; nothing checks.
- `keep_state_when_removed` is passed through a `mutable` flag on the observable (`state_vector.h:31-34,140`).
- **After:** `StateVector::attach(obs, start = append)` records a named block `{id, start, len}`; `remove` releases it; `blocks()` is queryable; the counter setter goes away. Second step: components expose their state-holding children so a cost function can assert that everything reachable is attached or deliberately frozen.
- **Blast radius:** `state_vector.{h,i}`, `sub_state_vector_observer.h`, `retrieval.py:153-186`, muses `current_state.py` (gets simpler).
- **Risk:** low.

**3. `StateMapping`: make it stateless, add sizes. Do in 2.0, before.**
- `mapped_state(z)` isn't given the full values, so implementations capture them inside `retrieval_state()`: `StateMappingAtIndexes` has `mutable full_state` (`state_mapping_at_indexes.h:80`, `.cc:38-52`), and muses' `StateMappingUpdateArray` does the same (`muses:muses/state_mapping_update_array.py:81`). Offset and Scale take the profile in the constructor and ignore the argument (`state_mapping_offset.h:39`, `state_mapping_scale.h:38`).
- Consequences: a mapping can't be shared between components. `MaxAPosterioriSqrtConstraint` calls `retrieval_state(zeros)` only to learn a size (`max_a_posteriori_sqrt_constraint.cc:55,92`), which resets that state. Framework Python already notes "maps have side effects" (`retrieval.py:270`).
- `jacobian_retrieval` is used only by `MaxAPosterioriSqrtConstraint` (`.cc:130,142`). `state_vector_name_index` matters for subset maps only, and muses overloads it with a `-999` sentinel.
- **After:** `mapped_state(z, x0)` with `x0` owned by the component; `retrieval_state(x0)` pure; `retrieval_size(mapped_size)`. Consider making `jacobian_retrieval` a free function.
- **Blast radius:** 9 C++ mappings + 1 muses, 29 `mapped_state` call sites, 4 `retrieval_state` call sites, the archive of `StateMappingAtIndexes`.
- **Risk:** medium; covered by the existing mapping tests.

**4. Replace the `SubStateVectorArray<Base>` mixin with a held parameter block. Consider; prototype on `Pressure` + `GenericState`; decide before nanobind.**
- The mixin forces `virtual public Base, virtual public SubStateVectorObserver`, hence the "most derived class calls the constructor" trap and `init()` (`sub_state_vector_array.h:19-58`).
- It makes 23 interfaces `StateVectorObserver`s whether or not they hold state, and needs the `%sub_state_virtual_func` macro in 15 `.i` files.
- It is the source of `GenericState`, `SubStateVectorArray2` and `SubStateVectorProxy`.
- **After:** `ParameterBlock {coeff, mapping, cov, name_fn, on_update}` is the observer; an ImpBase owns one (or two, replacing the Proxy); interfaces lose the virtual bases; Python classes hold a block.
- **Blast radius:** all state-holding classes, every archive, 6 muses subclasses.
- **Benefit:** removes the hardest nanobind cases. **Risk:** high.
- **Independent of that decision, do now:** merge `SubStateVectorArray2` via a default template argument.

**5. One invalidation channel. Dedupe in 2.0 with the pointer conversion; full unification is "consider".**
- `AtmosphereStandard` registers on absorber and aerosol through both channels (`atmosphere_standard.cc:239-240,255-256`). Its `invalidate_cache()` override means "notify my observers" (`atmosphere_standard.h:206-210`).
- `AbsorberAbsco` carries four `Observer<T>` bases whose handlers all invalidate and forward (`absorber_absco.h:41-75`).
- Four ImpBases hand-roll `cache_stale` (`absorber_vmr_imp_base.h:47`, `aerosol_extinction_imp_base.h:63`, `stokes_coefficient_imp_base.h:43`, `rayleigh_imp_base.h:56`).
- Eager handlers read the atmosphere mid-notification (`twostream_driver.cc:673-684`, `first_order_driver.cc:43-50`, `pca_rt.cc:83-94`). The atmosphere is attached before its children and notifies first (`atmosphere_standard.h:183-185`, `.cc:603`), so they can see half-updated state.
- **After:** typed observers only where the argument is used (solver logs, `NamedSpectrum`, `MaxAPosterioriSqrtConstraint`, `StateVector`); dependency edges use the cache channel; eager work moves to first use.

**6. Retire the legacy Connor chain. Maintainer decision; at minimum drop its Python binding and the creator.**
- `ConnorSolverMAP` is the same algorithm on `NLLSSolver`, with the doc comment copied (`connor_solver_map.h`).
- Framework Python's `LegacyConnorSolver` monkey-patches `solve` (`retrieval.py:332-350`); its 3-argument branch calls with none (`:340`). The executor only captures `IterativeSolver` and reads `solver.problem.max_a_posteriori` (`configuration_interface.py:115,157-172`), so this creator cannot work there.
- muses uses none of it. Lua uses it (`config_common.lua:3133`); `ConnorSolverMAP` is already registered for Lua (`register_lua.cc:290`).
- **After:** delete `ConnorSolver`, `ConnorSolverState`, `CostFunction`, `ConnorCostFunction`, `ConnorIterationLog` and `ErrorAnalysis`'s first constructor.
- **Risk:** the Lua full-test expected values are tied to `ConnorSolver` numerics (the MAP version scales through `NLLSProblemScaled`). This is the "keep Lua if affordable" question.

**7. Prune the problem/solver hierarchy. Deletions in 2.0, before; flattening is "consider".**
- Delete `CostFuncState`, `CostFuncDiffState`, `FmNLLSProblem`, the never-set `message_t`/`mssg` (`cost_func.h:38-45,163`) and the solver tests on it (`nlls_solver_lm.cc:223,491,529,582`; `nlls_solver_gsl_sm.cc:132`), and the uncalled methods in section 5.
- Move the 9 test NLLS problems, `Bard`/`MeyerMLProblem` and `ModelMeasureBard`/`Meyer` out of `librefractor.so` and the Python module (`Implementation/CMakeLists.txt:24-26,45,60,68,76-79,98-99,112`).
- Fold `IterativeSolverDer` into `NLLSSolver`.
- Make the derived-quantity methods of `ModelMeasure` and `MaxAPosteriori` non-virtual; that leaves 6 real virtuals.
- muses is unaffected: it uses `parameters`, `residual`, `jacobian`, `expected_parameter_size`, `max_a_posteriori`, `model`, `jacobian_fm`, `model_measure_diff_jacobian_fm`, `mapping`.
- **Risk:** archive class registration; tests that count evaluations.

**8. One source of truth for the current point. Do in 2.0, with the pointer conversion.**
- X lives in `NLLSProblemScaled`, `NLLSProblemState`, `ModelState` and `StateVector`.
- `ModelMeasureStandard::parameters` skips `sv->update_state` when x equals its cached X (`model_measure_standard.cc:191-193`), and nothing clears M/K when the `StateVector` is updated directly, as framework Python does (`strategy_executor.py:127`).
- **After:** `ModelMeasureStandard` observes its `StateVector` and clears its cache on outside updates; `get_state`/`set_state` become one value struct.
- **Risk:** low.

## 5. Dead or near-dead

- **Classes:** `CostFuncState`, `CostFuncDiffState`, `FmNLLSProblem` (no caller, no test); `MaxLikelihood` + `NLLSMaxLikelihood` (test problems and stale Lua only); `CostMinimizer(GSL)`, `NLLSSolverGSLSM` (tests only); `ConnorSolverState`.
- **Methods with no caller outside their own class:** `model_x`, `model_jacobian`, `cost_gradient`, `cost_gradient_x`, `gradient_size`, `zero_num_evaluations`, `model_measure_diff_aug`, `param_a_posteriori_uncertainty`, `measurement_computed`, `measurement_jacobian_computed`, `uncert_weighted_jac_inner_product` (one internal use).
- **Methods called from tests only:** `residual_jacobian(_x)`, `model_jacobian_x`, `gradient_x`.
- **`state_used()`:** pure on `AbsorberVmr` (`absorber_vmr.h:62`) plus 3 ImpBase implementations, 0 callers; a remnant of the old used-flag.
- **Stale Lua:** `config_common.lua:3161-3171` names `MaxLikelihoodOCO` and a two-argument `NLLSMaxAPosteriori` that don't exist.

## 6. Sound, bugs seen, and unverified

**Sound, leave:**
- The weak-reference lifetime model and constructor-time registration.
- `SubStateVectorObserver` slicing.
- `StateMappingComposite`, `StateMappingBasisMatrix`.
- `MaxAPosteriori` / `ModelMeasureStandard` / `NLLSMaxAPosteriori` as the retrieval core, including the lazy "evaluate at x, then query" cache.
- `IterativeSolver` as an observable with accepted-point history.
- `NLLSSolverLM`.
- AD plumbing: 29 `resize_number_variable` sites and 95 `is_constant` checks are the price of the approach.
- Covariance riding on `StateVector` (used by a few `*_uncertainty` accessors and framework's multi-step executor): odd but harmless.

**Bugs seen while reading (not run):**
- `python/refractor/framework/factory/creator/mapping.py:57,65,73,81` call `rf.StateMappingInerpolate*`; SWIG exports `StateMappingInterpolate*` (`state_mapping_interpolate.i:40-43`).
- The clone defects listed in proposal 1.
- `retrieval.py:340`.

**Could not verify:**
- Whether the half-updated-atmosphere reads in proposal 5 ever produce a wrong result, or are always corrected by a later re-notification.
- Whether framework's Python factory loses components that share a `sub_state_identifier`: the dictionary is keyed by it (`retrieval.py:84-86`), the default is `"unknown/not_set"`, and per-band classes return constants such as `"fluorescence"`.
- Whether an exception thrown by the forward model through GSL's C frames (`gsl_lsp.cc:11-28`, no try/catch) leaks the GSL workspace (`nlls_solver_gsl.cc:78,146`).
- Whether a callback that removes an observer during `notify_update_do` (a range-for over a `std::list`, `observer.h:264-277`) occurs anywhere.
- The already-planned Observer copy problem was not re-examined.
