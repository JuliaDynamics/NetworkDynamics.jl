# NetworkDynamics Release Notes

## v1.6.0 Changelog

- New opt-in keyword `writeback` for `initialize_component!` and `initialize_componentwise!`. With
  `writeback=:snapshot` the mutating init no longer writes its overrides into the defaults of
  the component. The complete result is stored as a snapshot instead, which `NWState(nw)`
  returns. Changing a default (or InitFormula/Constraint) afterwards drops the snapshot.
  A component keeps the writeback style of its first mutating init. `:snapshot` becomes the
  only style in the next breaking release ([#460]).
- `NWParameter(nw)` fills the parameters like `NWState(nw)`, so init formulas, `default_from`
  and the init snapshot count. `free_u(nw)` and `free_p(nw)` return the symbols without a value
  in `NWState(nw)` ([#460]).
- `set_mtk_defaults` (and with it `@cached_component`) converts values with DynamicQuantities
  units to the unit declared on the symbol and strips them, like `@mtkmodel` does ([#461]).
- New option `NWState(nw; guess=:states)`: guesses fill the states only, parameters keep their
  default or stay `NaN`. This is useful for `find_fixpoint` such that guesses on parameters don't
  end up as "fixed" in the fixpoint (the method does not vary parameters).
- `find_fixpoint` throws right away when the start contains `NaN` states and names them. The
  symbol lists in its errors are cut after 5 entries.
- Fix: `alg_kwargs` of `initialize_component` now reach the default solver algorithm
- **The component initialization checks the structural rank of the init problem.** A maximum
  matching between equations and free variables gives the structural rank, an estimate which
  lies between the true rank and the number of equations. If it is below the number of free
  variables, the equations cannot determine all of them. The init then throws by default,
  since the result of such an init cannot be trusted. The new keyword `underconstrained=:error`
  of `initialize_component[!]` and `initialize_componentwise[!]` takes `:warn` or `:ignore` to
  solve the problem anyway ([#464]).
- `constrain_obs_defaults=true` pins values written to observables by init formulas as well.
  Observable defaults which the other defaults already determine get no constraint, they are
  checked before the solve and throw if they disagree ([#464]).
- **Clearer rules for indexing with `s.v[...]` and `s.e[...]`.** Reading and writing now follow the
  same rules ([#467]):
  - Everything is a filter and may match any number of symbols, also none. This includes component
    names and `src=>dst` pairs.
  - Lists are resolved one entry after the other, so the result has the order of the list. Before,
    `s.v[1, [:b, :a]] = [1, 2]` wrote the values to the wrong symbols.
  - Within a component every symbol is returned once, even if several filters match it. A repeated
    component is repeated in the result, `s.v[[1, 1, 2], :x]` returns three values.
  - A single match is returned as a plain value and not as a vector, as before. Writing accepts both,
    `s.v[1, [:x]] = 1` and `s.v[1, [:x]] = [1]`.
  - A proxy is a vector in broadcasting, `s.v[1].p .= [1, 2]` and `s.v[1].p .+= 1` work now.
  - The only exception is an index which is unique by design, a component number with a single
    variable like `s.v[1, :x]` or `s.v[1, 2]`. It throws if there is no such variable.

[#460]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/460
[#461]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/461
[#464]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/464
[#467]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/467

## v1.5.0 Changelog

- **Simplification respects `irreducible` and piecewise coefficients.** A variable marked
  `[irreducible=true]` is never solved for and stays a state. A variable is also no longer solved
  for when its coefficient contains an `ifelse`, as in `ifelse(c, a, b + k*x)`: one branch may
  have coefficient zero, and the solved expression would divide by it ([#448]).
- `NetworkDynamics.FrozenNWState(s)` makes an immutable copy of an `NWState` together with the
  internal buffers, so reading many observables from one state does not re-evaluate the rhs
  each time ([#445]).
- Topology queries for injector clusters: `is_injector`, `injector_vidxs`, `cluster_hub`,
  `loopback_eidxs` and `is_loopback(nw, idx)` ([#446]).
- Feed forward injector vertices can have external inputs ([#449]).
- `find_fixpoint` on a network without states returns the state directly instead of calling
  the solver.
- `get_jac_prototype` no longer reports batches whose conditionals were rewritten. It only warns
  when a batch falls back to a dense function, `warn=false` silences that. The `verbose` keyword
  of `get_jac_prototype` is deprecated in favor of `warn`. `Network` takes `warn=true` as well and
  forwards it when `sparse=true` ([#451]).
- Fix `get_jac_prototype` missing entries for `ifelse` on parameters or time in component code ([#451]).
- `InitFormula` and `GuessFormula` compare and hash by their fields, so `setdiff`, `Set` and `unique` work on them ([#453]).
- New keyword `constrain_obs_defaults` for `initialize_component[!]` and `initialize_componentwise[!]`. With
  `true`, defaults on observables become init constraints instead of being checked after the solve ([#455]).
- Defaults, guesses, inits and bounds of an alias class are stored once, on its canonical symbol.
  The accessors (`set_default!`, `get_guess`, …) accept any member of the class, and values
  written on aliases are moved over when the component is built. `get_defaults_dict` and `show`
  therefore list the canonical symbol, not the alias the value was set on. Conflicting defaults
  on one class now error at construction.

[#445]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/445
[#446]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/446
[#448]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/448
[#449]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/449
[#451]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/451
[#453]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/453
[#455]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/455

## v1.4.0 Changelog

### Component cache

- **Reworked MTK cache with a global mode** ([#433], [#441]). With `set_mtk_cache!(:on)`, a
  `System` with the same structure as an earlier one reuses its generated functions, while
  defaults, guesses and other metadata are still read from the new system. `:check` rebuilds
  every hit and errors if it differs. `mtk_cache_stats` lists the entries with build times and
  hits.
- The cache functions are renamed to `set_mtk_cache!`, `with_mtk_cache`, `wipe_mtk_cache!` and
  `mtk_cache_mode`. The old names are deprecated ([#433]).
- **`@cached_component`** defines a component constructor like `@component`, but with the cache
  on it builds each `System` only once per set of structural keyword arguments ([#438]).
  `register_cache_context!` adds package-wide settings read in such a body to the cache key ([#437]).

### Callbacks

- **Component callbacks take a single symbol list** ([#410]). `ComponentCondition(f, syms)` with
  `f(u, t)` and `ComponentAffect(f, syms)` with `f(u, ctx)`. The list may name states,
  parameters, inputs, outputs and observables, so affects can react to observed values directly.
  The old `(f, sym, psym)` forms still work but warn once.
- **Event iteration** ([#416]). `DiscreteComponentCallback(cond, affect; iterative=true)` runs in
  synchronous rounds at an event instant until no condition fires, with a DAE reinitialization
  between rounds. `event_maxiter` and `event_failure` bound the loop.
- Affects can skip the step-size reset with `ctx.dt_reset[] = false` ([#410]), and the
  reinitialization with `ctx.derivative_discontinuity[] = false` ([#419]).
- Callbacks batch by the type of their condition, so closures created at one place share a batch
  ([#416]). `PresetTimeComponentCallback`s with equal `ts` share one `PresetTimeCallback` ([#419]).
- Preset-time callbacks run before the other discrete callbacks at an instant, so those see the
  jump ([#416]).
- `save_parameters!` stores only the changed values instead of a full copy of the parameters ([#411]).

### Models and networks

- **Parallel edges** ([#403]). Several edge models may connect the same pair of vertices; the
  graphless constructor then builds a `NetworkDynamics.ComponentGraph`. `EIndex(src => dst)`
  throws if it matches more than one edge.
- Networks without edges can be built from an empty edge list, e.g. `Network(vms, [])` ([#405]).
- **Outputs fed forward from the input become algebraic states** in the MTK simplification, with
  the input equation as residual, e.g. the bus voltage and the current balance ([#406], [#414],
  [#421]). Their observables no longer read the input. The algebraic states of such components
  change, e.g. PSS/E machines now keep `busbar₊u_r`, `busbar₊u_i` instead of the stator currents.
- **Solving on the GPU** ([#392]). A network adapted to CUDA can be solved end to end, with a
  `CuSparseMatrixCSR` Jacobian prototype for the sparse solvers on the device. Component
  callbacks don't run on the device yet.
- Enzyme reverse-mode AD works through MTK edges ([#443]).
- `chk_component` reports allocations in f and g, with `ad=true` also for Duals. The new
  `chk_network(nw)` does the same for the network rhs ([#400], [#407]).

### Performance

- **A new network reuses the compiled solver** ([#409], [#436]). `Network` only keeps the type
  parameters `{TB,CR}`; on IEEE39 the first solve of a second network drops from 17 s to 0.4 s.
  `Network(...; fullytyped=true)` restores the fully typed version.
- **`ODEProblem(nw, ...)` uses `FullSpecialize` by default** ([#409]), so sparse Jacobians no
  longer run at chunk size 1. About 40 % faster on IEEE39; `specialize=SciMLBase.AutoSpecialize`
  restores the old behavior.
- **Faster MTK components** ([#415], [#432]). Integer powers are written out as products, common
  subexpressions are computed once and edges write their outputs through one view. The rhs of a
  large PowerDynamics network got about 4× faster.
- **Observed functions only evaluate what is needed** ([#408]), and only run the network rhs if a
  requested observable reads an input. Aliases of states and parameters resolve directly to
  their slot.
- Shorter compile times when building and initializing large networks ([#435]).

### Fixes

- DAE (re)initialization starts with Newton also without a `jac_prototype`. The upstream default
  started with Broyden, which could land on a different root after an event ([#402]).
- Several differing `initf` for one target no longer error at construction; initialization
  decides which one fires and reports a disagreement ([#404]).
- Init formulas in a loop: a rule which fires again replaces its own earlier value instead of
  reporting a conflict with it ([#418]).
- Injector nodes with states and feed forward never evaluated their `f` ([#417]).
- Calling the network with Duals allocated on every call ([#407]).
- The sparsity detection fell back to a dense `g` for conditionals in MTK edges with separate src
  and dst outputs ([#434]).
- External inputs referencing an output which is not a state, e.g. `VIndex(2, :o)`, failed at
  construction ([#439]).
- `ODEProblem` without callbacks no longer stores `callback=nothing`, which broke
  SciMLSensitivity ([#443]).

### Breaking and behavior changes

- **Solves no longer change `prob.p`** ([#431]). Every solve works on a copy; for the parameters
  at the end of a solution use `NWState(sol, sol.t[end])`.
- **`NWState(x)` and `NWParameter(x)` only fill from metadata for a `Network`** ([#440]). For an
  `ODEProblem` they copy `prob.u0` and `prob.p`, `NWParameter(s::NWState)` copies `s.p`, and
  other arguments are deprecated. `NWState(p::NWParameter)` is deprecated too, use
  `NWState(p, uflat)`, which now keeps `p`.
- `mtkcompile=true` and `:compare` throw if ModelingToolkit is not loaded, instead of silently
  skipping the structural simplification ([#442]).
- `get_initformulas`, `get_guessformulas`, `get_initconstraints` and `get_callbacks` return a
  vector instead of a tuple. `InitFormula` and `GuessFormula` lost their type parameter ([#435]).
- The cache key includes bindings and init/guess formulas, so components differing only in
  `set_initf` no longer share formulas. The `:odesystem_simplified` metadata is no longer set
  ([#433]).
- `OrdinaryDiffEqNonlinearSolve` is a weak dependency, only to require at least v2.9.4 ([#402]).

[#392]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/392
[#400]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/400
[#402]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/402
[#403]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/403
[#404]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/404
[#405]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/405
[#406]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/406
[#407]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/407
[#408]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/408
[#409]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/409
[#410]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/410
[#411]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/411
[#414]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/414
[#415]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/415
[#416]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/416
[#417]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/417
[#418]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/418
[#419]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/419
[#421]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/421
[#431]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/431
[#432]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/432
[#433]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/433
[#434]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/434
[#435]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/435
[#436]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/436
[#437]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/437
[#438]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/438
[#439]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/439
[#440]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/440
[#441]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/441
[#442]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/442
[#443]: https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/443

## v1.3.0 Changelog

- **Initialization values now travel across a two-term algebraic constraint.** An equation
  `0 ~ a*x + b*y` with numeric coefficients determines either symbol from the other, so both
  directions join the resolution graph next to the observed and output equations — this is how
  a provided interface current reaches an injector through the KCL of a bus. Wider constraints
  are left alone. Where such a rule determines a settable state, that state is no longer handed
  to the nonlinear solver.
- **`find_fixpoint` accepts a solve that stalls just short of convergence.** NonlinearSolve
  terminates at `≈3e-13`, tight enough that a larger network can miss it on cancellation noise
  and report `Stalled` with a perfectly good residual. A non-success return code is now only an
  error if the residual also misses the new `tol=1e-10` keyword. The solver's own tolerances are
  untouched, so it still converges as far as it can.
- **`find_fixpoint` and DAE initialization now select a sparsity-aware nonlinear solver** when the
  network carries a `jac_prototype`, via `NetworkDynamics.default_fixpoint_alg` and
  `NetworkDynamics.default_dae_init_alg`; `find_fixpoint`'s `alg` defaults to `nothing`
  meaning "let NetworkDynamics decide", and an explicit `alg` still overrides. This also makes
  `SparseMatrixColorings` a dependency, since NonlinearSolve only enables sparse-AD coloring
  when it is loaded somewhere in the process.
- **`set_jac_prototype!` now stores a pattern with a full diagonal**, whether it computed the
  pattern itself or was handed one. Solvers size the iteration matrix `W = M/γ - J` from the
  prototype, and `W` has a diagonal whatever the mass matrix looks like. Without those entries
  the sparse `W` silently grows on first use, which breaks a GPU sparse solver that has already
  factorized the prototype symbolically. `get_jac_prototype` still reports the detected pattern
  unchanged, structural zeros on the diagonal included.
- **`SparseConnectivityTracer` is now a regular dependency** instead of a weak one, and the
  sparsity detection moved from `ext/NetworkDynamicsSparsityExt.jl` into `src/sparsity.jl`.
  `get_jac_prototype` and `set_jac_prototype!` work without loading anything extra.
- **`Network(...; sparse=true)`** detects the Jacobian sparsity pattern and stores it right
  away, equivalent to calling `set_jac_prototype!` on the finished network. The default stays
  `false`; a future `:auto` may change that.
- **Nested conditionals no longer defeat the sparsity detection.** The if/else rewrite works on
  conditionals in value position and runs bottom-up, so nested `ifelse` and `elseif` chains
  collapse instead of pushing the whole component onto the dense fallback.

## v1.2.0 Changelog

Initialization-time formula resolution is now a single dependency graph
([#387](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/387)). Init formulas, guess
formulas, observed equations and output equations all describe the same thing — `out = f(in…)` —
so they go into one bucket of rules and the execution order falls out of which symbols are
already known. This replaces the old approach of expanding observables into the formulas that
read them.

- **Optional `InitFormula`s** (kwarg `optional=true`, `set_initf(…; optional=true)`, or the
  `[initf_optional = <expr>]` variable option): a formula whose inputs never become known is
  skipped instead of failing the initialization. Where `weak` yields on the *target* (a value is
  already there), `optional` yields on the *inputs*. The two are independent and combinable.
- An observable reached through a *scaled* alias (`y ~ -x`) is now resolved by the graph in both
  directions instead of being folded into the aliasmap, so which way the scaling applies is
  decided per query. A value written on `y` still reaches the state `x`, on the init path and on
  the `NWState` path alike.
- **`bounds` written on a scaled alias no longer move onto the underlying state.** That is a theoretical breakage from v1.1 but i am sure nothing depends on it.

## v1.1.0 Changelog

Cross-component initialization metadata for per-unit / base-value handling: three separate
features that resolve at three different times.

### Added

- **Weak `InitFormula`s**: a formula declared `weak` (kwarg `weak=true`, macro
  `@initformula weak=true …`, `set_initf(…; weak=true)`, or the `[initf_weak = <expr>]`
  variable option) *yields* to a value the user already set — it is dropped at init when its
  single target already carries a `default` or is written by a strong formula. This is the
  right precedence for defaulting (a value that follows another *unless* pinned), the inverse
  of a plain `initf`, which always overwrites.
- **`bound_to` parameter metadata**: `@parameters S_b [bound_to = :busbar₊S_b]` declares a
  parameter as a structural alias of another symbol in the *same* component. It is realized as
  a real MTK binding before compilation, so the bound parameter leaves `psym` and reappears as
  an observable of its target — one true parameter for the quantity, nothing can desync. An
  explicit default on a bound parameter, or an unresolvable target, is an error.
- **`default_from` parameter metadata**: `@parameters S_b [default_from = (:src, :busbar₊S_b)]`
  weakly copies a parameter's *default* from a neighboring component — the src/dst vertex of an
  edge (`:src`/`:dst`), or the hub an injector node hangs off (`:hub`). The value is resolved at
  network init and baked into a weak `InitFormula`, so it follows the source but stays
  independently settable (contrast `bound_to`, which eliminates the parameter). Unlike
  `bound_to`, the source lives in a *different* component, resolvable only once the graph exists.

## v1.0.0 Changelog

Three themes: ModelingToolkit v11 support (which drops the AGPL dependency), a
reworked initialization pipeline, and the SciML v3 stack.

### Breaking

- **`ModelingToolkit` v10 → v11** ([#344](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/344)).
  MTK v11 split into `ModelingToolkitBase` (MIT) and `ModelingToolkit` (AGPL);
  NetworkDynamics now only depends on the MIT half, so the AGPL dependency is gone.
  (This does not make the package copyleft-free: the `SparseArrays` stdlib still pulls in
  SuiteSparse, whose UMFPACK/CHOLMOD/SPQR binaries are GPL-2.0-or-later. That is the
  weaker, non-network-clause copyleft that large parts of the Julia ecosystem already carry.)
  Along with it: `SymbolicUtils` ≥4, `Symbolics` ≥7.
- **MTK models are no longer simplified by `mtkcompile`** ([#344](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/344)).
  A built-in pipeline (alias/linear-state elimination, algebraic and nonlinear loop
  breaking, simple DAE index reduction) took its place, since `mtkcompile` lives in the
  AGPL half. Pass `mtkcompile=true` for the old behavior, `mtkcompile=:compare` to print
  both side by side, or set the global default with `NetworkDynamics.set_mtkcompile!`.
  Models containing discrete variables now warn (still unsupported).
- **Symbolic expressions as a `guess`, or bound to an unknown, now error**
  ([#378](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/378))
  (the `@variables x(t) = <symbolic expr> [guess=<symbolic expr>]` pattern).
  They used to be substituted *once, at build time*, and frozen into a number — so they silently went stale
  when the values they referenced changed, and an expression that could not be resolved was
  quietly dropped, leaving the variable free. Since formulas are now tracked properly, write
  `@variables x(t) [initf = <expr>]` (or `[guessf = <expr>]`) instead; the error message
  names the rewrite. **Symbolic values on `@parameters` do not error**: since MTKv11 those create
  a so-called parameter binding, the bound parameter on the lhs is moved to observed thus a
  permanent runtime dependency is injected. This is in contrast to `initf`, which sets the
  parameter's numeric value once at init time.
- **`set_mtk_defaults!` → `set_mtk_defaults`, non-mutating**
  ([#378](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/378)): rebind the
  result, `sys = set_mtk_defaults(sys, ...)`. A symbolic value now becomes a parameter
  *binding* (as if written `@parameters K = K_e`) rather than a default; numeric values
  are unchanged.
- **`SciMLBase` v3 / `OrdinaryDiffEq` v7**
  ([#374](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/374)). Upstream changed
  the default `initializealg` to *check* inconsistent initial conditions rather than
  reinitialize them, so `ODEProblem(nw, ...)` now passes `initializealg=BrownFullBasicInit()`
  to keep the previous behavior. Override with `initializealg=...`.
  We deliberately chose to deviate from the DiffEq default here because for the kind of systems
  simulated with ND you mostly want DAE reinit at events and sim start.
- **`VectorContinuousComponentCallback` lost `affect_neg!`**
  ([#374](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/374)), matching DiffEq's
  `VectorContinuousCallback`. The affect now receives an `event_signs` vector (per output:
  `+1` upcrossing, `-1` downcrossing, `0` none) and resolves the direction itself.
- **`find_fixpoint` takes an `NWState`**
  ([#344](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/344)). The `Vector`,
  `NWParameter` and `(NWState, NWParameter)` forms are deprecated but still work.

### Initialization

- **Aliased names are interchangeable**
  ([#378](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/378)): it no longer
  matters which of several aliased symbols you attach metadata to. `:busbar.u` and
  `:terminal.u` are the same state, so defaults, guesses, bounds and formulas written
  against either are routed to the canonical one.
- **Backward-flow initialization**
  ([#378](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/378)): an `InitFormula`
  may now write an *observable*, "pinning" it as a value downstream formulas read as
  input. This lets you write purely component-local formulas — a parent states what a
  child's output must be, the child's formula inverts its own equation — and have them
  chain end to end, the way power system models are usually initialized. `GuessFormula`
  pins are hints: they seed the solver but are never consistency-checked, so an entire
  backward chain can be spelled as guesses.
- **New `initf` / `guessf` metadata**
  ([#378](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/378)):
  `@variables x(t) [initf = <expr>]` declares an initialization equation,
  `[guessf = <expr>]` a guess. Both also work on `@parameters`, and there they do something
  a binding cannot: the parameter stays a real, free parameter that the dynamics can use,
  it is merely *given its value* at initialization. (A binding would eliminate it into an
  observed equation instead.) That is what a setpoint back-computed from the operating point
  needs. A scalar `guess=0` and a `guessf=<expr>` can now coexist on one variable.
  `set_initf(sys, target => expr, ...)` and `set_guessf` attach the same thing at system
  level, for targets inside a subsystem (non-mutating, rebind the result).
- **More robust on badly scaled models**
  ([#344](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/344),
  [#378](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/378)): a failed init
  solve is retried on a rescaled problem, and the `tol`/`nwtol` residual check falls back
  to a Jacobian-scaled residual before giving up. Stiff equations — e.g. a shunt
  capacitor's `Dt(V_C) = (ω0/C)·Δi` — no longer fail on a roundoff-level mismatch. The
  fallback can only relax the check, never tighten it.
- **`NWState`** gains `guess`, `apply_formulas` and `verbose` keywords. With `default=true`
  values are filled in order: defaults/inits → `InitFormula`s → guesses (if `guess=true`)
  → `GuessFormula`s. `find_fixpoint`'s default start state now uses `guess=true`.
- `initialize_component` / `initialize_componentwise` gain `warn=false` to silence
  initialization warnings.

### Other

- New `copy(::Network)` ([#376](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/376)),
  much cheaper than `deepcopy`.
- `doctor` now smoketests each component's observable function.

## v0.10.17 Changelog
- **Open-loop linearization** ([#341](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/341)):
  - New `open_loop_linearization(s0)` decomposes the network into open-loop subsystems (`Ynw`, `Zbus`, `Yinj`) for bus/injector node analysis
  - New `linearize_component` for linearizing individual vertex/edge models in isolation
  - LTI algebra on `NetworkDescriptorSystem`: `append`, `feedback`, `*` (series/gain/matrix), `+` (parallel), `-` (subtraction/negation)
  - Injector node helpers: `injector_vidxs`, `is_injector`, `has_injector_nodes`
  - **Type parameter change (soft-breaking)**: `NetworkDescriptorSystem` now has 8 type parameters (added `ST` for `sym`) instead of 7
- [#342](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/342) default initialization problem solver chooses compatible `autodiff_vjp` now to prevent Enzyme errors in some nonlinear solve algorithms

## v0.10.16 Changelog
- **Linear analysis overhaul** ([#340](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/340)): Renamed `linear_stability.jl` to `linear_analysis.jl` and significantly expanded linear analysis capabilities:
  - New `NetworkDescriptorSystem` type for descriptor system representation (`M ẋ = Ax + Bu`, `y = Cx + Du`) with callable transfer function evaluation
  - New `linearize_network(s0; in, out)` for full ABCD state-space linearization with perturbation channel classification (vertex/edge inputs/outputs, parameters)
  - New `reduce_dae` to eliminate algebraic constraints from descriptor systems
  - New `participation_factors` and `show_participation_factors` for eigenmode participation analysis
  - New `eigenvalue_sensitivity` and `show_eigenvalue_sensitivity` for parameter sensitivity of eigenvalues via nested ForwardDiff
  - **API change (soft-breaking)**: `isfixpoint`, `jacobian_eigenvals`, `is_linear_stable` now take `s0::NWState` directly instead of `(nw, s0)`. Old signatures are deprecated with warnings.
- New `set_mtk_defaults!` helper for forwarding keyword defaults in `@component` definitions
- `initialize_component`: add `alg_kwargs` keyword, default `autodiff=AutoForwardDiff()` in solver
- New dependency: `ADTypes`
- `Base.copy` methods for `NWState` and `NWParameter`
- `NWState` constructor now validates `uflat` length
- PrettyTables v3 compatibility for benchmark code
- Coreloop: added `perturb`/`perturb_maps` kwargs for perturbation-based linearization

## v0.10.15 Changelog
- small fixes, mainly for PowerDynamics tests ([#339](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/339))

## v0.10.14 Changelog
- Add `assume_io_coupling` parameter to MTK `VertexModel` and `EdgeModel` constructors ([#332](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/332))
  - New optional parameter forces MTK to consider direct dependency chains from outputs to inputs
  - Helps resolve cases where MTK simplification results in derivatives of input variables
- Improved error handling for RHS differentials with new `RHSDifferentialsError` exception type that provides helpful guidance
- fix performance bottleneck in MTK model "compilation"
- much improved sparsity tracing [#334](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/334): no more manual dense/replaced_conditions keywords. Algorithm goes through network batch by batch (not component by component) and replaced incompatible component functions with fixed RGF or dense equivalent automatically.
- Add `LoopbackConnection` edge model for injector node pattern ([#334](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/334))
  - New special edge type enables direct connection of "injector nodes" (vertices with flipped input-output scheme) to hub nodes
  - Injector nodes take potential as input and output flow, allowing modular decomposition of complex vertex models
  - Particularly useful for large networks where splitting vertex models into smaller components improves performance and reduces compilation time
- Add experimental `with_mtk_model_cache` function ([#334](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/334)) to prevent repeated simplification and code gen for identical models.

## v0.10.13 Changelog
Multiple new features from [#331](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/331):
- Parallel component initialization: Add experimental `parallel=false` keyword to `initialize_componentwise` for multithreaded component initialization with visual progress indicators
- Better initialization defaults: Change default solver to `FastShortcutNLLSPolyalg(linsolve=QRFactorization())` for better handling of ill-conditioned initialization problems
- Handle duplicate symbols: Support initialization of components with duplicate state/output symbols (shadowing), with automatic validation that duplicates resolve to same values
- GPU compatibility for MTK models: MTK-generated models can now run on GPU via enhanced CUDA extension with proper handling of RuntimeGeneratedFunctions and function wrappers
- Network copy constructor enhancement: `Network(nw)` now preserves JAC prototype when network structure is unchanged, improving performance for repeated network construction
- Callback improvements: Support passing vectors/tuples of callbacks for a single component in `wrap_component_callbacks`

## v0.10.12 Changelog
Implemented in [#326](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/326):
- Add `ComponentPostprocessing` metadata mechanism for MTK models to attach postprocessing functions (like callbacks) at subcomponent level
- Enhance initialization system:
  - Add `alg` and `solve_kwargs` parameters to `initialize_component` and `initialize_componentwise` for better control over nonlinear solvers
  - Deprecate passing raw `kwargs` to initialization functions - use `alg` and `solve_kwargs` instead (old behavior still works with warning)
  - Support passing solver options as dictionaries mapping `VIndex`/`EIndex` to component-specific settings
  - Better error reporting for duplicate edge graphelements with detailed information about which edges conflict
  - Add warning when MTK models use vector variables/parameters (unsupported feature)

## v0.10.11 Changelog
- [#324](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/324): Add custom ODEProblem constructor which takes a `NWState` object rather than flat arrays.
  Also always generate Network callbacks automatically.
  If you've previously passed `callback=get_callbacks(nw)`, you'll get a deprecation note. For any other usage of the `callback` keyword on ODEProblem Constructor you'll get an error.

## v0.10.10 Changelog
- [#323](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/323) Add `GuessFormula` system for improving initial guesses in component initialization:
  - New `GuessFormula` type and `@guessformula` macro for defining guess refinement formulas
  - GuessFormulas operate after InitFormulas in the initialization pipeline
  - Unlike InitFormulas (which set defaults), GuessFormulas refine initial guesses for free variables
  - Add `has_guessformula`, `get_guessformulas`, `set_guessformula!`, `add_guessformula!`, `delete_guessformulas!` metadata functions
  - Add `additional_guessformula` keyword to `initialize_component`, `initialize_component!`, and `initialize_componentwise` functions
  - Improved initialization documentation with execution order details

## v0.10.9 Changelog
- [#317](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/317) Enhanced callback system with negative affect support and runtime callback injection:
  - Add `affect_neg!` parameter to `ContinuousComponentCallback` and `VectorContinuousComponentCallback` for handling downcrossing events
  - Add ability to inject additional callbacks at runtime via `get_callbacks(nw, additional_callbacks)` without storing them in component metadata
  - Add `NetworkDynamics.pretty_f()` debugging utility for pretty-printing MTK-generated functions
  - Improve MTK integration warnings for nested event systems
  - Better initialization error messages with specific variable information when NaN values are detected
- [#314](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/314) Consolidate deprecated functionality: all deprecated functionality moved to dedicated `src/deprecated.jl` file for easier maintenance

## v0.10.8 Changelog
- [#313](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/313) Fix FilteringProxy issues and improvements:
  - Fix bug with empty `getindex` operations on FilteringProxy
  - Add pattern highlighting in FilteringProxy display (matches shown in light red)
  - Fix method ambiguity issues in symbolic indexing
  - Improve callback error handling with early validation for wrong signatures
  - Allow name clash reconstruction when it was previously allowed

## v0.10.7 Changelog (PR #312)
- [#312](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/312) Major rework of symbolic indexing system:
  - New index types: Added `ParamIdx` and `StateIdx` for explicit parameter vs state numeric indexing
  - Enhanced proxy system: Replaced internal `VProxy`/`EProxy` with new `FilteringProxy` system that provides more powerful interactive filtering and inspection capabilities
  - Improved display system: Major enhancements to `show` methods with compact printing and matched name highlighting
  - New exports: `ParamIdx`, `StateIdx`, `generate_indices`, `FilteringProxy`
  - All user-facing API remains backward compatible - `.v` and `.e` properties work as before but are now more powerful

## v0.10.6 Changelog
- [#309](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/309) improve error handling in initialization system:
  - Add custom exception types: `NetworkInitError` and `ComponentInitError` with detailed error messages
  - Enhanced error detection for NaN values, time-dependent systems, and RHS evaluation failures
  - Improved `find_fixpoint` function with better input validation and time handling support (fixes [#308](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/308))
  - Add equality (`==`) and approximate equality (`isapprox`) methods for `NWState` and `NWParameter`
  - Minor documentation fixes and spelling corrections
  - fix [#310](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/310) (allow `VPIndex(i)` to index into network objects)
  - implement [#307](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/307), allow nw[VIndex(:)], nw[[VIndex(1),VIndex(2)]]

## v0.10.4 Changelog
- [#303](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/303) update for ModelingToolkit.jl v10 compatibility:
  - rename all `ODESystem` -> `System` (follows MTK v10 API)
  - MTK extension now uses `mtkcompile` instead of `structural_simplify` internally
  - Add new `implicit_output` function to handle fully implicit output variables in MTK models
  - Add documentation for handling fully implicit outputs in MTK integration
  - Update minimum ModelingToolkit.jl requirement from v9.67 to v10

## v0.10.3 Changelog
- [#301](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/301) improve callback system performance and flexibility:
  - Add callback batching for better DiscreteComponentCallback performance
  - Allow `EIndex(1=>2)` as standalone edge index with relaxed type constraints
  - Optimize CallbackSet construction to prevent performance bottlenecks
  - Add important documentation warning about parameter array copying in callbacks
  - **Fixed spelling**: `ContinousComponentCallback` → `ContinuousComponentCallback` and `VectorContinousComponentCallback` → `VectorContinuousComponentCallback` (old names maintained as deprecated aliases for backward compatibility)

## v0.10.2 Changelog
- [#299](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/299) enhance metadata system with pattern matching and utility functions:
  - Add String/Regex pattern matching for all metadata functions (`has_metadata`, `get_metadata`, `set_metadata!`, etc.)
  - Add `strip_*!` functions to remove all metadata of a specific type from components
  - Add `free_u()` and `free_p()` functions to identify variables/parameters without default values
  - Support removing metadata by passing `nothing` or `missing` to `set_*!` functions

## v0.10.1 Changelog
- [#294](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/294) add linear stability analysis functions: `isfixpoint`, `jacobian_eigenvals`, and `is_linear_stable` with support for both ODE and DAE systems
- [#283](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/283) add automatic sparsity detection using `get_jac_prototype` and `set_jac_prototype!`
- [#285](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/285) rename `delete_initconstraint!` -> `delete_initconstaints!` and `delete_initformula!` -> `delete_initformulas!`

## v0.10 Changelog
- **BREAKING**: the interface initialization of components has changed: it is now split up in two versions, mutating and non mutating version. Also it errors now if the tolerance bounds are violated. See docs on initialization for more details.

- new `get_graph(::Network)` method to extract graph object from nw
- **improved Initialization System**: Added comprehensive initialization formulas and constraints system:
  - added `@initformula` to add explicit algebraic init equations for specific variables
  - added `@initconstraint` to add additional constraints for the component initialization
- allow access edges via Pairs, i.e. `EIndex(1=>2,:a)` references variable `:a` in edge from vertex 1 to 2. Works also with unique names of vertices like `EIndex(:a=>:b)` [#281](https://github.com/JuliaDynamics/NetworkDynamics.jl/pull/281).

## v0.9 Changelog
### Main changes in this release
NetworkDynamics v0.9 is a complete overhaul of the previous releases of NetworkDynamics.
Users of the package should probably read the new documentation carefully.

The most important changes are:

- Explicit split in `f` and `g` function: There is no split into `ODE` and
  `Static` components anymore, everything is unified in component models with
  internal function `f` and output function `g`.
- Parameters handling: Parameters are allways stored in a flat array. The
  Symbolic Indexing Interfaces helps to set and retrieve parameters.
- Automatic aggregation: vertices no longer receive a list of all connected
  edges. This lead to inhomogeneous call signatures and was a performance
  bottleneck. Now, each `Network` has a `aggregation` function attached to it.
  The backaned will perform a reduction over all connected edges to calculate
  the input for a certain vertex. In practice, for typical flow networks you'll
  allways receive the sum of all flows rather than the individual flows.
- Symbolic Indexing: the order of the states in the state vector changed in
  non-trivial ways. But the old `idx_containing` and `syms_containing` functions
  have been replaced with a much more capable symbolic indexing framework.

### Limitations
- We dropped support for delay differential equations. If you've been using that
  feature please reach out to us.
- Due to the built aggregation, the vertices cannot explicitly handle the inputs
  from edges differently anymore. If you've been relying on those features reach
  out to us.
