"""
    eq_type(eq::Equation)

Checks the type of the equation. Returns:
- `(:explicit_diffeq, lhs_variable)` for explicit differential equations
- `(:implicit_diffeq, nothing)` for implicit differential equations
- `(:explicit_algebraic, lhs_variable)` for explicit algebraic equations
- `(:implicit_algebraic, nothing)` for implicit algebraic equations

"""
function eq_type(eq::Equation)
    rhs_differentials = _collect_differentials(eq.rhs)
    if !isempty(rhs_differentials)
        return (:implicit_diffeq, nothing)
    end

    if isdifferential(eq.lhs)
        return (:explicit_diffeq, only(eq.lhs.args))
    end

    lhsvars = get_variables(eq.lhs)
    rhsvars = get_variables(eq.rhs)
    commonvars = intersect(lhsvars, rhsvars)
    if isempty(commonvars) && length(lhsvars) == 1 && isequal(eq.lhs, only(lhsvars))
        return (:explicit_algebraic, eq.lhs)
    else
        return (:implicit_algebraic, nothing)
    end
end


function rhs_differentials(eqs::Vector{Equation})
    diffs = Set{ST}()
    for eq in eqs
        _collect_differentials!(diffs, eq.rhs)
    end
    return diffs
end
rhs_differentials(eq::Equation) = _collect_differentials!(Set{ST}(), eq.rhs)

_collect_differentials(ex) = _collect_differentials!(Set{ST}(), ex)
_collect_differentials(eq::Equation) = _collect_differentials!(Set{ST}(), eq.lhs+eq.rhs)

function _collect_differentials!(found, ex)
    if iscall(ex)
        if operation(ex) isa Differential
            push!(found, ex)
        else
            for arg in arguments(ex)
                _collect_differentials!(found, arg)
            end
        end
    end
    return found
end

"""
    getproperty_symbolic(sys, var; might_contain_toplevel_ns=true)

Like `getproperty` but works on a greater varaity of "var"
- var can be Num or Symbolic (resolved using genname)
- strip namespace of sys if present (don't strip if `might_contain_top_level_ns=false`)
- for nested variables (foo₊bar₊baz) resolve them one by one
"""
function getproperty_symbolic(sys, var; might_contain_toplevel_ns=true)
    ns = string(getname(sys))
    varname = string(getname(var))
    # split of the toplevel namespace if necessary
    if might_contain_toplevel_ns && startswith(varname, ns*"₊")
        if getname(sys) ∈ getname.(ModelingToolkitBase.get_systems(sys))
            @warn "Namespace :$ns appears multiple times, this might lead to unexpected, since it is not clear whether the namespace should be stripped or not."
        end
        varname = replace(varname, r"^"*ns*"₊" => "")
    end
    parts = split(varname, "₊")
    # Descend a `₊`-segment ONLY when it names an actual child subsystem of the
    # current node; the first segment that is not a subsystem starts a flat variable
    # name, so the remaining segments (re-joined by `₊`) are resolved as one variable.
    # This is necessary because a flattened/transpiled leaf can carry `₊` *inside* a
    # variable name (e.g. `washout₊derivative₊x` is a single unknown, not the chain
    # washout→derivative→x). Driven by `get_systems` (the real structure), so it is
    # not a try/catch guess. First level uses namespace=false (strip the toplevel),
    # subsequent levels namespace=true (accumulate the full name) — as before.
    r = sys
    i = 1
    while i <= length(parts)
        first = (i == 1)
        if r isa System && Symbol(parts[i]) in getname.(ModelingToolkitBase.get_systems(r))
            r = getproperty(r, Symbol(parts[i]); namespace = !first)
            i += 1
        else
            r = getproperty(r, Symbol(join(parts[i:end], "₊")); namespace = !first)
            break
        end
    end
    unwrap(r)
end

function generate_massmatrix(eqs::AbstractVector{Equation})
    V = map(eqs) do eq
        type = eq_type(eq)[1]
        if type === :explicit_diffeq
            1
        elseif type === :implicit_algebraic
            0
        else
            error("Cant build mass matrix entry for $(eq) of type $type")
        end
    end
    M = Diagonal(V)
    return M==I ? I : M
end

function check_missing_features(sys)
    cev = _collect_continuous_events(sys)
    dev = _collect_discrete_events(sys)
    if !isempty(cev) || !isempty(dev)
        @warn "MTK-Model $(nameof(sys)) contains events. They will be ignored by NetworkDynamics.jl. Use ComponentCallbacks on a component level for that!"
    end

    if !isempty(ModelingToolkitBase.initialization_equations(sys))
        @warn "Model has explicit init equation. Those are currently ignored by NetworkDynamics.jl."
    end

    # flattening is costly, so the variables of each level are checked first and the
    # flattened ones only collected to name the culprits
    _has_unsupported_variables(sys) || return
    vars = parameters(sys) ∪ unknowns(sys)
    vecvars = filter(_is_vector_variable, vars)
    if !isempty(vecvars)
        throw(ArgumentError("NetworkDynamics does not support vector variables or vector parameters \
            in MTK models. Detected: $(join(repr.(vecvars), ", ")). Declare them as separate \
            scalar variables instead."))
    end

    if any(_is_discrete, vars)
        @warn "Model contains variables defined via @discretes. This is not supported in NetworkDynamics. \
        For discretely changing variables use normal @parameters with callbacks on the component level."
    end
end
function _collect_continuous_events(sys)
    vcat(
        ModelingToolkitBase.get_continuous_events(sys),
        [_collect_continuous_events(sys) for sys in ModelingToolkitBase.get_systems(sys)]...
    )
end
function _collect_discrete_events(sys)
    vcat(
        ModelingToolkitBase.get_discrete_events(sys),
        [_collect_discrete_events(sys) for sys in ModelingToolkitBase.get_systems(sys)]...
    )
end
function _has_unsupported_variables(sys)
    found = false
    _foreach_level(sys) do s, _
        vars = Iterators.flatten((ModelingToolkitBase.get_unknowns(s), ModelingToolkitBase.get_ps(s)))
        found = found || any(v -> _is_vector_variable(v) || _is_discrete(v), vars)
    end
    found
end
# an array symbol like `x(t)[1:2]`, or one element of it once scalarized
_is_vector_variable(v) = Symbolics.isarraysymbolic(v) || (iscall(v) && operation(v) === Base.getindex)
# `@discretes` symbols land in `parameters` or `unknowns` depending on how the `System` was
# built, so both are checked. `VariableSource` is the macro that declared a symbol.
function _is_discrete(v)
    src = SymbolicUtils.getmetadata(v, Symbolics.VariableSource, nothing)
    src isa NTuple{2,Symbol} && first(src) === :discretes
end

function check_metadata(exprs)
    nometadata = []
    for ex in exprs
        if ex isa Equation
            _check_metadata!(nometadata, ex.rhs)
            _check_metadata!(nometadata, ex.lhs)
        else
            _check_metadata!(nometadata, ex)
        end
    end
    return unique!(nometadata)
end
function _check_metadata!(nometadata, expr)
    vars = get_variables_deriv(expr)
    for v in vars
        isnothing(Symbolics.metadata(v)) && push!(nometadata, v)
    end
end

function fix_metadata!(invalid_eqs, sys)
    missingmetadata = check_metadata(invalid_eqs)
    if isempty(missingmetadata)
        return invalid_eqs
    end

    metadatasubs = Dict()
    allsyms = ModelingToolkitBase.all_symbols(sys)
    filter!(s->!contains(repr(s), "Initial"), allsyms)
    allnames = string.(ModelingToolkitBase.getname.(allsyms))

    for invalids in missingmetadata
        invalidname = getname(invalids)
        valid = if hasproperty(sys, getname(invalidname))
            getproperty_symbolic(sys, invalids) # works on namespaced symbols foo₊bar directly
        else
            idxs = findall(contains(string(invalidname)), allnames)
            if length(idxs) == 1
                allsyms[only(idxs)]
            else
                @warn "Could not resolve invalid symbol $invalidname, options are $(allsyms[idxs])"
            end
        end
        metadatasubs[invalids] = valid
    end

    fixedeqs = [Symbolics.substitute(eq, metadatasubs) for eq in invalid_eqs]
    if !isempty(check_metadata(fixedeqs))
        @warn "Some transformation droped metadata ($missingmetadata)! Could NOT be fixed. $(check_metadata(fixedeqs))"
    else
        @warn "Some transformation droped metadata ($missingmetadata)! Could be fixed."
    end
    invalid_eqs .= fixedeqs
end

function remove_implicit_output_fn!(eqs)
    r = SymbolicUtils.@rule implicit_output(~~x) => 0
    chain = SymbolicUtils.Chain([r])
    rewriter = SymbolicUtils.Prewalk(chain)

    for i in eachindex(eqs)
        eq = eqs[i]
        eqs[i] = rewriter(eq.lhs) ~ rewriter(eq.rhs)
    end

    eqs
end

function collect_comp_metadata(sys, key)
    md = OrderedDict{String, Any}()
    _collect_comp_metadata!(md, sys, key, nothing)
    md
end
function _collect_comp_metadata!(md, sys, key, current_namespace)
    # get namespaced model name
    ns_modelname = if isnothing(current_namespace)
        "" # toplevel needs no name
    elseif isempty(current_namespace)
        string(getname(sys))
    else
        string(current_namespace, "₊", getname(sys))
    end

    # collect from subsystems first (children before parents)
    for s in ModelingToolkitBase.get_systems(sys)
        _collect_comp_metadata!(md, s, key, ns_modelname)
    end

    # collect from current system
    thismd = ModelingToolkitBase.get_metadata(sys)
    if haskey(thismd, key)
        if haskey(md, ns_modelname) && md[ns_modelname] != thismd[key]
            _modname = isempty(ns_modelname) ? "toplevel model" : ns_modelname
            @warn "Overwriting metadata $key for $_modname while collecting"
        end
        md[ns_modelname] = thismd[key]
    end
    nothing
end


function NetworkDynamics.apply_component_postprocessing!(cf)
    sys = cf.metadata[:odesystem]
    md = collect_comp_metadata(sys, ComponentPostprocessing)
    for (modelname, ppfs) in md
        if ppfs isa Union{AbstractVector, Tuple}
            for ppf in ppfs
                _check_symbol(ppf, modelname)
                ppf(cf, modelname)
            end
        else
            _check_symbol(ppfs, modelname)
            ppfs(cf, modelname)
        end
    end
end
_check_symbol(x, _) = nothing
function _check_symbol(ppf::Symbol, name)
    _name = isempty(name) ? "toplevel model" : "subsystem \"$name\""
    error(
        """
        The postprocessing function `$ppf` included in $_name could not be captured. \
        This is a limitation of the `@mtkmodel` macro. You need to make sure, that the function \
        $ppf is defined before the model definition! I.e. write

        function $ppf end
        @mtkmodel ModelUsedAs begin
            @metadata begin
                ComponentPostprocessing = $ppf
            end
        end

        or put the entire function above the model definition.
        """
    )
end

# docstring lives in utils.jl
function NetworkDynamics.set_mtk_defaults(sys::System, pairs)
    @nospecialize
    isempty(pairs) && return sys
    # plain vectors, so that the rest isn't compiled again for every type of `pairs`
    defs = collect(Any, values(pairs))
    names = collect(Symbol, keys(pairs))
    symbols = map(names) do name
        try
            getproperty_symbolic(sys, name; might_contain_toplevel_ns=false)
        catch e
            throw(ArgumentError("Could not resolve variable of name $name in system $(getname(sys))! None of the defaults have been set."))
        end
    end
    # both dicts are copies: `get_initial_conditions` hands back the live dict, and `sys`
    # must come out of here untouched — every change leaves on the returned system
    defdict = copy(ModelingToolkitBase.get_initial_conditions(sys))
    binddict = ModelingToolkitBase.SymmapT()
    for (k, v) in ModelingToolkitBase.get_bindings(sys)
        binddict[k] = v
    end

    # Mirror MTK's `collect_defaults!`, which routes a variable's `default` metadata to
    # either the initial conditions (numeric) or the bindings (symbolic) at `System`
    # construction. Values forwarded through this function arrive too late for that pass,
    # so they are classified here instead.
    bindings_changed = false
    for (name, s, v) in zip(names, symbols, defs)
        us = unwrap(s)
        v = NetworkDynamics.strip_default_unit(us, v)
        # like `@variables x(t)=nothing`, `nothing` means no default
        if isnothing(v)
            # a subsystem keeps its own default, which `initial_conditions` merges back in
            if occursin(ModelingToolkitBase.NAMESPACE_SEPARATOR, string(name))
                throw(ArgumentError("Cannot remove the default of $name with `nothing`, only defaults \
                    of the system's own variables can be removed."))
            end
            delete!(defdict, us)
            if haskey(binddict, us)
                delete!(binddict, us)
                bindings_changed = true
            end
        elseif SII.symbolic_type(v) === SII.NotSymbolic()
            defdict[s] = v
            if haskey(binddict, us)
                delete!(binddict, us)
                bindings_changed = true
            end
        else
            binddict[us] = unwrap(v)
            delete!(defdict, us)
            bindings_changed = true
        end
    end

    @reset sys.initial_conditions = defdict
    bindings_changed || return sys

    @reset sys.bindings = ModelingToolkitBase.ROSymmapT(binddict)
    ## a cached bindings graph (built by `complete`) would be stale now
    @reset sys.parameter_bindings_graph = nothing
    sys
end

# docstring lives in utils.jl
function NetworkDynamics.set_initf(sys::System, pairs::Pair...; weak::Bool=false, optional::Bool=false)
    isempty(pairs) && return sys
    _assert_single_variable_targets("set_initf", pairs)
    existing = SymbolicUtils.getmetadata(sys, NetworkDynamics.SystemInitFormulas, _sysformula_entries())
    combined = vcat(existing, [(; target=unwrap(t), expr=unwrap(e), weak, optional) for (t, e) in pairs])
    SymbolicUtils.setmetadata(sys, NetworkDynamics.SystemInitFormulas, combined)
end

# docstring lives in utils.jl
function NetworkDynamics.set_guessf(sys::System, pairs::Pair...)
    isempty(pairs) && return sys
    _assert_single_variable_targets("set_guessf", pairs)
    existing = SymbolicUtils.getmetadata(sys, NetworkDynamics.SystemGuessFormulas, _sysformula_entries())
    combined = vcat(existing, [(; target=unwrap(t), expr=unwrap(e), weak=false, optional=false) for (t, e) in pairs])
    SymbolicUtils.setmetadata(sys, NetworkDynamics.SystemGuessFormulas, combined)
end

# system-level init/guess formulas are stored as `(; target, expr, weak, optional)` entries so the
# formula flags ride alongside the recipe (see `_collect_formula_metadata`).
_sysformula_entries() = @NamedTuple{target::Any, expr::Any, weak::Bool, optional::Bool}[]

function _assert_single_variable_targets(fname, pairs)
    for (target, _) in pairs
        u = unwrap(target)
        vars = get_variables(u)
        if length(vars) != 1 || !isequal(only(vars), u)
            throw(ArgumentError("$fname target $target is not a single variable."))
        end
    end
end

"""
    match_diff_states(eqs, states::Set)

Match a set of unknowns to a vector of equations.
Returns a vector of states with diff states at the correct places
and non-diff states filled in arbitrarily.
"""
function match_diff_states(eqs, states)
    @assert length(eqs) == length(states) "Number of equations and states must match to be able to match them, got $(length(eqs)) equations and $(length(states)) states"
    states_new = Vector{eltype(states)}(undef, length(eqs))
    diff_state_set = Set(states) # for fast membership test
    for (i, eq) in pairs(eqs)
        type, var = eq_type(eq)
        if type == :explicit_diffeq
            states_new[i] = pop!(diff_state_set, var)
        elseif type == :implicit_algebraic
            # do nothing
        else
            error("Got equation $eq of type $type, which is not expected at that stage (only explicit diff eqs and implicit alg. eqs). Something went wrong.")
        end
    end
    # Fill algebraic slots in the order states appear in the input vector (not hash order).
    alg_states = [s for s in states if s ∈ diff_state_set]
    ai = 0
    for i in eachindex(states_new)
        if !isassigned(states_new, i)
            ai += 1
            states_new[i] = alg_states[ai]
        end
    end
    @assert ai == length(alg_states) "Not all states could be matched, something went wrong"
    @assert length(eqs) == length(states_new)
    states_new
end

# Like `get_variables` but replaces any `D(x)` terms with the inner variable `x`.
# `get_variables` intentionally treats `D(x)` as an atomic symbol (expected behavior),
# but we often need the bare variable to check dependencies in the equation graph.
function get_variables_deriv(ex)
    set = get_variables(ex)
    for s in set
        @match s begin
            SymbolicUtils.BSImpl.Term(; f=Differential(_, 1), args=symvec) => begin
                pop!(set, s)
                push!(set, only(symvec))
            end
            _ => nothing
        end
    end
    set
end

# A value is a *symbolic constant* iff it has no free variables: a plain `Number`, or a
# `BasicSymbolic` that folds to one (e.g. an MTKv11 literal `0.0`, or `sqrt(2)`). A value that
# references other variables/parameters is NOT constant; only constants are stored as plain
# `:guess` metadata. A non-constant `:guess` is rejected by `symbol_metadata_cache` — the `guessf`
# variable option (or `set_guessf`) is the way to spell a symbolic guess.
is_symbolic_constant(x) = (u = unwrap(x); u isa Number || isempty(get_variables(u)))

# Numeric value of a symbolic constant; only meaningful when `is_symbolic_constant(x)`.
symbolic_constant_value(x) = (u = unwrap(x); u isa Number ? u : Float64(Symbolics.value(u)))

vigformula_docstring = raw"""
    VariableInitFormula
    VariableGuessFormula

Metadata types behind the `initf` / `guessf` variable options. A symbol carrying

    @variables x(t) [initf  = <expression>]     # VariableInitFormula
    @variables x(t) [guessf = <expression>]     # VariableGuessFormula

declares "at initialization, set (`initf`) / guess (`guessf`) `x` from `<expression>`". The
expression may reference any unknown, parameter or observable of the system; it is lowered to
an [`InitFormula`](@ref) / [`GuessFormula`](@ref) at compile time, with the names exactly as
written — classification and observable expansion happen at init time. Valid on unknowns and
parameters alike; on a variable which simplification turns into a non-alias observable, the
formula *pins* that observable (see the initialization docs).

`initf` is a constraint (lands in defaults, consistency-checked); `guessf` is only a hint
(lands in guesses, never checked, skipped when its inputs cannot be resolved — leaving any
scalar `guess` as the fallback). For targets belonging to a subsystem use [`set_initf`](@ref)
/ [`set_guessf`](@ref).
"""


@doc vigformula_docstring
struct VariableInitFormula end

@doc vigformula_docstring
struct VariableGuessFormula end

"""
    VariableInitFormulaWeak

Metadata type behind the `initf_weak` variable option: `@variables x(t) [initf_weak = <expr>]`
declares a *weak* [`InitFormula`](@ref) — identical to `initf`, except it yields to a value the
user already set (it is dropped at init time if `x` carries a `default`). This is the
variable-level spelling of the `weak=true` keyword on `@initformula`/[`set_initf`](@ref); the
core API's `weak` kwarg is preferred where it applies.
"""
struct VariableInitFormulaWeak end

"""
    VariableInitFormulaOptional

Metadata type behind the `initf_optional` variable option:
`@variables x(t) [initf_optional = <expr>]` declares an *optional* [`InitFormula`](@ref) —
identical to `initf`, except that failing to resolve its inputs is not an error, the formula is
simply skipped. A block can therefore ship both directions of a relation and let whichever one
the surrounding model anchors do the work.

Weak and optional are independent (`weak` yields to a value that is already there, `optional`
gives up when the inputs never arrive); combine them through [`set_initf`](@ref).
"""
struct VariableInitFormulaOptional end

Symbolics.option_to_metadata_type(::Val{:initf})          = VariableInitFormula
Symbolics.option_to_metadata_type(::Val{:initf_weak})     = VariableInitFormulaWeak
Symbolics.option_to_metadata_type(::Val{:initf_optional}) = VariableInitFormulaOptional
Symbolics.option_to_metadata_type(::Val{:guessf})         = VariableGuessFormula

"""
    ParameterBoundTo

Symbolic metadata type backing `@parameters S_b [bound_to = :busbar₊S_b]`. Declares that a
parameter is a structural alias of another symbol in the *same* component. Realized as a real
MTK binding in the `VertexModel`/`EdgeModel` constructor, before compilation (see
[`resolve_bound_to`](@ref)): the bound parameter is demoted to an observable of its target and
leaves `psym`, so there is exactly one true parameter for the quantity. The observable keeps the
target's name as `:bound_to` symbol metadata.

The metadata value is the target's full (namespaced with `₊`) symbol name. `bound_to` is
component-local — the structural binding can only be injected before compilation, so the target
must live in the same component; cross-component defaulting is `default_from` instead. An
explicit default on a `bound_to` parameter, or an unresolvable target, is an error.
"""
struct ParameterBoundTo end

Symbolics.option_to_metadata_type(::Val{:bound_to}) = ParameterBoundTo

"""
    ParameterDefaultFrom

Symbolic metadata type backing `@parameters S_b [default_from = (:src, :busbar₊S_b)]`. Declares
that a parameter takes its *default* value by copying it from a parameter of a *neighboring*
component. Resolved as a pre-pass at network initialization time (see `resolve_default_from`) by
baking the copied value into a *weak* [`InitFormula`](@ref), so the copy yields to a user-set
default and stays independently settable (unlike [`ParameterBoundTo`](@ref), which eliminates the
parameter structurally).

The metadata value is a `(scope, srcsym)` tuple, where `scope` is one of

  - `:src` / `:dst` — a parameter of the src/dst vertex of an edge, and
  - `:hub` — a parameter of the hub vertex an injector node is attached to via a
    `LoopbackConnection`.

`srcsym` is the *full* (namespaced with `₊`) parameter name, exactly as it appears in the source
component's `psym`. `default_from` is always cross-component; there is no same-component spelling
(use [`ParameterBoundTo`](@ref) for that).
"""
struct ParameterDefaultFrom end

Symbolics.option_to_metadata_type(::Val{:default_from}) = ParameterDefaultFrom

# Normalize raw `default_from` metadata as it arrives from `@mtkmodel`/`@component`, where
# `(:src, :sym)` is stored as a tuple of QuoteNodes. `default_from` is only ever cross-component,
# so the top-level value must be a `(scope, srcsym)` tuple — a bare symbol is rejected.
normalize_default_from(x::Tuple) = map(_unquote_sym, x)
normalize_default_from(x) = throw(ArgumentError(
    "default_from must be a `(scope, srcsym)` tuple with scope ∈ (:src, :dst, :hub), got \
     $(repr(x)). `default_from` is always cross-component — use `bound_to` for a same-component \
     alias."))
_unquote_sym(x::QuoteNode) = x.value
_unquote_sym(x::Symbol) = x

"""
    symbol_metadata_cache(sys) -> OrderedDict{Symbol, Dict{Symbol,Any}}

The metadata `VertexModel`/`EdgeModel` attach to each symbol of `sys`, keyed by its full name.
Defaults and guesses come from MTK's merged `initial_conditions` and `guesses`. Everything else
(bounds, description, `default_from`, `bound_to`) is read off each variable on its own level,
which saves MTK's costly renaming of every variable.
"""
function symbol_metadata_cache(sys)
    mdcache = OrderedDict{Symbol, Dict{Symbol,Any}}()
    _foreach_level(sys) do s, path
        for v in ModelingToolkitBase.get_unknowns(s)
            _add_symbol_metadata!(mdcache, sys, path, v, false)
        end
        for v in ModelingToolkitBase.get_ps(s)
            _add_symbol_metadata!(mdcache, sys, path, v, true)
        end
        for eq in ModelingToolkitBase.get_observed(s)
            _add_symbol_metadata!(mdcache, sys, path, eq.lhs, false)
        end
    end
    for (k, v) in initial_conditions(sys)
        md = get(mdcache, getname(k), nothing)
        isnothing(md) || (md[:default] = unwrap_const(v))
    end
    for (k, v) in ModelingToolkitBase.guesses(sys)
        md = get(mdcache, getname(k), nothing)
        isnothing(md) && continue
        guess = unwrap_const(v)
        is_symbolic_constant(guess) || throw(ArgumentError(
            "Symbolic guess `$(getname(k)) => $guess` is not supported: the `guess` option only \
             takes constant values. Use the `guessf` variable option \
             (`@variables $(getname(k)) [guessf = $guess]`) or `set_guessf` to declare a guess \
             formula instead."))
        md[:guess] = symbolic_constant_value(guess)
    end
    mdcache
end
function _add_symbol_metadata!(mdcache, sys, path, v, isparam)
    v = unwrap(v)
    # e.g. the `Initial(x)` parameters of an already compiled system
    ModelingToolkitBase.hasname(v) || return
    name = _full_name(path, v)
    # levels are visited parents first, so a ParentScope copy from below doesn't win
    haskey(mdcache, name) && return

    md = Dict{Symbol,Any}()
    if ModelingToolkitBase.hasbounds(v)
        md[:bounds] = ModelingToolkitBase.getbounds(v)
    end
    if ModelingToolkitBase.hasdescription(v)
        md[:description] = ModelingToolkitBase.getdescription(v)
    end
    default_from = Symbolics.getmetadata(v, ParameterDefaultFrom, nothing)
    if !isnothing(default_from)
        md[:default_from] = normalize_default_from(default_from)
    end
    bound_to = Symbolics.getmetadata(v, ParameterBoundTo, nothing)
    if !isnothing(bound_to)
        isparam || throw(ArgumentError(
            "`bound_to` on `$name` is invalid: it only applies to parameters, but `$name` is \
             not a parameter of component `$(getname(sys))`."))
        md[:bound_to] = _unquote_sym(bound_to)
    end
    mdcache[name] = md
end
# The name `unknowns(sys)` would give a variable declared on the level at the end of `path`.
# Each level on the way up adds its name, unless a ParentScope skips it or a GlobalScope stops.
function _full_name(path, v)
    MTKB = ModelingToolkitBase
    name::Symbol = getname(v)
    scope = Symbolics.getmetadata(v, MTKB.SymScope, MTKB.LocalScope())
    for level in Iterators.reverse(path)
        if scope isa MTKB.LocalScope
            name = Symbol(level, "₊", name)
        elseif scope isa MTKB.ParentScope
            scope = scope.parent
        elseif scope isa MTKB.GlobalScope
            break
        else
            error()
        end
    end
    name
end

# Calls `f(s, path)` for `sys` and all its subsystems, parents first. `path` holds the names of
# the subsystems from below the top down to `s`.
function _foreach_level(f, sys, path=Symbol[])
    f(sys, path)
    for s in ModelingToolkitBase.get_systems(sys)
        _foreach_level(f, s, [path; nameof(s)])
    end
    nothing
end

# The entries of the `symbol_metadata_cache` which belong to the component built from `gen`,
# with its unused parameters marked.
function component_symmetadata(mdcache, gen, ins, outs)
    symmetadata = Dict{Symbol,Dict{Symbol,Any}}()
    for s in Iterators.flatten((gen.states, gen.params, gen.obsstates, ins..., outs...))
        sname = getname(s)
        if haskey(mdcache, sname)
            symmetadata[sname] = mdcache[sname]
        end
    end
    for p in gen.unused_params
        mdforp = get!(symmetadata, getname(p), Dict{Symbol,Any}())
        mdforp[:unused] = true
    end
    symmetadata
end

"""
    resolve_bound_to(sys, mdcache) -> System

Turn `bound_to` parameter metadata into MTK bindings before compilation. For each parameter
`@parameters p [bound_to = :target]`, inject the binding `p = target` (via
[`set_mtk_defaults`](@ref)), so that `complete`/`mtkcompile` demotes `p` to an observable while
`target` stays the parameter. Returns `sys` unchanged if no parameter carries `bound_to`.
The parameters are found in `mdcache`, the [`symbol_metadata_cache`](@ref) of `sys`.

Errors if a `bound_to` parameter also has an explicit default (contradictory intent) or if the
target cannot be resolved in the component. See [`ParameterBoundTo`](@ref).
"""
function resolve_bound_to(sys, mdcache)
    bindings = Pair{Symbol,Any}[]
    for (name, md) in mdcache
        haskey(md, :bound_to) || continue
        tname = md[:bound_to]
        if haskey(md, :default)
            throw(ArgumentError(
                "Parameter `$name` has both an explicit default (`$(md[:default])`) and \
                 `bound_to = $tname`. These are contradictory: a `bound_to` parameter is \
                 eliminated from the parameters. Remove the default or the binding."))
        end
        tsym = try
            getproperty_symbolic(sys, tname; might_contain_toplevel_ns=false)
        catch
            throw(ArgumentError(
                "`bound_to = $tname` on parameter `$name` could not be resolved in \
                 component `$(getname(sys))`. Available parameters: \
                 $(sort(getname.(parameters(sys))))."))
        end
        push!(bindings, name => tsym)
    end
    isempty(bindings) && return sys
    NetworkDynamics.set_mtk_defaults(sys, (; bindings...))
end

"""
    collect_initf(sys)
    collect_guessf(sys)

Collect the `initf`/`initf_weak`/`initf_optional`/`guessf` variable metadata and the
[`set_initf`](@ref)/[`set_guessf`](@ref) system metadata of `sys` and all its subsystems into a
list of `(; target, expr, weak, optional)` entries, namespaced to the level of `sys` (both flags
are always `false` for guesses). Deliberately a list, not a dict: a target carrying both a variable-level
and a system-level recipe must surface as two entries, so `_dedupe_resolved` can dedupe them
when identical — never silently prefer one.

Must be called on the **hierarchical** (pre-flattening) system: `renamespace` renames a
symbol but does not descend into the expressions stored in its metadata, so the formula of a
subsystem symbol read off a flattened system still refers to the subsystem's own symbols by
their bare names. Recursing here and namespacing each collected pair with `namespace_expr`
(which honors `ParentScope`, so expressions passed in from the parent survive untouched) is
the same strategy MTK's own `bindings`/`guesses` accessors use. `set_initf`/`set_guessf` pairs
are written in the local names of the system they were attached to, so the same recursion
namespaces them correctly too.
"""
# `flag_var_types` maps a flag of the collected formulas to the metadata type spelling it
# (`initf_weak`, `initf_optional`); empty for guesses, which have no such variants.
collect_initf(sys)  = _collect_formula_metadata(sys, VariableInitFormula,  NetworkDynamics.SystemInitFormulas;
                                                flag_var_types=(; weak=VariableInitFormulaWeak, optional=VariableInitFormulaOptional))
collect_guessf(sys) = _collect_formula_metadata(sys, VariableGuessFormula, NetworkDynamics.SystemGuessFormulas)

function _collect_formula_metadata(sys, VarMetaType, SysMetaKey; flag_var_types=(;))
    entries = _sysformula_entries()
    # a subsystem variable referenced in this level's equations shows up in this level's
    # unknowns too, still carrying its metadata — but with the expression in the *subsystem's*
    # local names. Only the recursion below sees it in the right namespace, so it must be
    # skipped here. Most variables carry no formula, so the set is only built when needed.
    subvars = nothing
    _localvars = Dict{Symbol,Any}() # cache to store potentail roots (for mtkmodel bug recorvery)
    for v in vcat(ModelingToolkitBase.get_unknowns(sys), ModelingToolkitBase.get_ps(sys))
        u = unwrap(v)
        _has_formula_metadata(u, VarMetaType, flag_var_types) || continue
        if isnothing(subvars)
            subvars = _namespaced_subsystem_vars(sys)
        end
        u ∈ subvars && continue
        if SymbolicUtils.hasmetadata(u, VarMetaType)
            expr = _fix_mtkmodel_formula(sys, SymbolicUtils.getmetadata(u, VarMetaType), u, _localvars)
            push!(entries, (; target=u, expr, weak=false, optional=false))
        end
        for (flag, VarFlagType) in pairs(flag_var_types)
            SymbolicUtils.hasmetadata(u, VarFlagType) || continue
            expr = _fix_mtkmodel_formula(sys, SymbolicUtils.getmetadata(u, VarFlagType), u, _localvars)
            push!(entries, (; target=u, expr, weak=(flag === :weak), optional=(flag === :optional)))
        end
    end
    for e in SymbolicUtils.getmetadata(sys, SysMetaKey, _sysformula_entries())
        push!(entries, (; target=unwrap(e.target), expr=unwrap(e.expr), weak=e.weak, optional=e.optional))
    end
    for subsys in ModelingToolkitBase.get_systems(sys)
        for e in _collect_formula_metadata(subsys, VarMetaType, SysMetaKey; flag_var_types)
            push!(entries, (; target=ModelingToolkitBase.namespace_expr(e.target, subsys),
                              expr=ModelingToolkitBase.namespace_expr(e.expr, subsys),
                              weak=e.weak, optional=e.optional))
        end
    end
    entries
end

_has_formula_metadata(u, VarMetaType, flag_var_types) =
    SymbolicUtils.hasmetadata(u, VarMetaType) || any(T -> SymbolicUtils.hasmetadata(u, T), flag_var_types)

function _namespaced_subsystem_vars(sys)
    subvars = Set{ST}()
    for subsys in ModelingToolkitBase.get_systems(sys)
        for v in vcat(ModelingToolkitBase.get_unknowns(subsys), ModelingToolkitBase.get_ps(subsys))
            push!(subvars, unwrap(ModelingToolkitBase.namespace_expr(v, subsys)))
        end
    end
    subvars
end

# Recover from the `@mtkmodel` footgun: a metadata option written as a *bare identifier*
# (`[initf = x]`) is parsed and stored as a plain `Symbol` (`:x`), not the symbolic variable, so it
# carries no free variables and would lower to an input-less constant formula that fails at init
# with `x not defined`. `@component`/`@parameters` (which evaluate metadata) and any *compound*
# expression (`[initf = 1*x]`) already capture the variable correctly — a bare symbol is thus the
# *only* mangled shape, and it can only ever name a same-level variable. So resolve it by name
# against this level's own variables (`localvars`); an unresolvable name is a genuine error.
function _fix_mtkmodel_formula(sys, raw, target, localvars)
    if raw isa Symbol || raw isa QuoteNode
        if isempty(localvars)
            # if not yet init we need to find all possibel roots now
            for v in vcat(ModelingToolkitBase.get_unknowns(sys), ModelingToolkitBase.get_ps(sys))
                localvars[getname(unwrap(v))] = unwrap(v)
            end
        end

        name = raw isa QuoteNode ? raw.value : raw
        haskey(localvars, name) && return localvars[name]
        avail = join(sort(string.(keys(localvars))), ", ")
        throw(ArgumentError("initf/guessf on :$(getname(target)) references `$name`, which is not a \
            variable of this model. `@mtkmodel` stores a bare identifier literally (not as a \
            variable reference), so it is resolved by name against the model's own \
            unknowns/parameters — available: $avail. Check the spelling, write the RHS as an \
            expression (e.g. `1*$name`), or use `set_initf`/`set_guessf`."))
    end
    unwrap(raw)
end

"""
    initf_to_initformulas(pairs)
    guessf_to_guessformulas(pairs)

Turn the `(; target, expr, weak)` entries collected by
[`collect_initf`](@ref)/[`collect_guessf`](@ref) into InitFormulas/GuessFormulas. Targets may
be unknowns, parameters, inputs — or observables, in which case the formula *pins* the
observable as an init-time dataflow node.

Several differing InitFormulas for the same raw target are all kept; the initialization decides
which one fires, and reports a disagreement between them. Differing GuessFormulas for one target
are only hints, so just one of them is kept, with a warning.
"""
initf_to_initformulas(entries)   = _metadata_to_formulas(entries, InitFormula;  conflict=:keep, kind="initf")
guessf_to_guessformulas(entries) = _metadata_to_formulas(entries, GuessFormula; conflict=:warn, kind="guessf")

function _metadata_to_formulas(entries, ::Type{FT}; conflict::Symbol, kind::String) where {FT}
    (isnothing(entries) || isempty(entries)) && return nothing

    resolved = Any[]
    for e in entries
        r = _resolve_formula(e.target, e.expr; kind, weak=e.weak, optional=e.optional)
        r === nothing && continue
        push!(resolved, r)
    end

    resolved = _dedupe_resolved(resolved; conflict, kind=string(nameof(FT)))
    isempty(resolved) ? nothing : [_build_formula(FT, r) for r in resolved]
end

"""
    assert_no_state_bindings(sys)

Throw if `sys` binds any unknown to an expression, i.e. if it was built with
`bindings = [x => expr]` or, equivalently, `@variables x(t) = expr` for a symbolic `expr`.

Parameter bindings are fine and are left alone: for a parameter, a symbolic default is a
genuine runtime dependency which MTK lowers to an observed equation, removing the parameter
from the compiled model. Only for an unknown is the intent ambiguous, and there it is spelled
`initf`.

Runs on the **hierarchical** system, so it reports only bindings the user actually wrote
(`mtkcompile` emits bindings of its own). Note this rules out `bound_parameters` for telling
the two kinds apart — that one needs a completed system — hence the `isparameter` check.
"""
function assert_no_state_bindings(sys)
    bindings = ModelingToolkitBase.bindings(sys)
    isempty(bindings) && return nothing

    offenders = [target => expr for (target, expr) in bindings
                 if !ismissing(unwrap_const(expr)) &&
                    !ModelingToolkitBase.isparameter(unwrap(target))]
    isempty(offenders) && return nothing

    list = join(("  $target = $expr" for (target, expr) in offenders), "\n")
    rewrite = join(("  @variables $target [initf = $expr]" for (target, expr) in offenders), "\n")
    throw(ArgumentError(
        """
        System :$(getname(sys)) binds unknown(s) to an expression:
        $list
        A binding on an unknown (`bindings = [x => expr]`, or `@variables x(t) = expr` with a \
        symbolic `expr`) does not say when the expression should hold. Declare it as an explicit \
        initialization equation instead:
        $rewrite
        which sets the target once, during initialization, and leaves the dynamics alone.

        Note this does not apply to *parameters*: a symbolic default on a parameter is a runtime \
        dependency which MTK lowers to an observed equation, shadowing the parameter away. That \
        keeps working and is often what you want.
        """))
end

# ── shared helpers for _metadata_to_formulas (initf and guessf) ──
#
# Both an InitFormula and a GuessFormula are "set `target := f(inputs)`" objects, so the
# resolution, conflict-deduplication and function-building are identical; only the conflict
# policy (`conflict`: keep all for initf, warn for guessf) differs between the two.

# Shape one `lhs => rhs` pair into a `(target, rhs, inputs)` form, or skip it (with a
# warning) when it structurally cannot become a formula. Deliberately *raw*: target and
# inputs keep the names the user wrote and the resolution graph sorts them out at init time,
# the same way it does for hand-attached formulas.
# Existence of the raw names is checked at attach time (`add_initformula_lenient!` etc.).
function _resolve_formula(lhs_sym, rhs_expr; kind, weak::Bool=false, optional::Bool=false)
    lhs_vars = get_variables(lhs_sym)
    if length(lhs_vars) != 1 || !isequal(only(lhs_vars), unwrap(lhs_sym))
        @warn "$kind target $lhs_sym is not a single variable. Skip."
        return nothing
    end
    target = getname(lhs_sym)

    input_symbolic = collect(get_variables(rhs_expr))
    input_names    = Symbol[getname(s) for s in input_symbolic]
    # no raw self-dependency (the formula constructors throw on it); a dependency hidden
    # behind an observable only shows up at init time, as a rule that never fires
    if target ∈ input_names
        @warn "$kind for $lhs_sym depends on its own target. Skip."
        return nothing
    end

    (; src=lhs_sym, target, rhs=unwrap(rhs_expr), input_symbolic, input_names, weak, optional)
end

"""
    add_initformula_lenient!(c, formula; symbolcache=nothing)
    add_guessformula_lenient!(c, formula; symbolcache=nothing)

Attach an MTK-lowered formula to a compiled component, demoting the compatibility check to a
warn-and-skip. Lowering is best effort: a recipe whose target or inputs did not survive
simplification (or which references the independent variable directly) must not fail
compilation — the model works without it, the initialization just knows less. Only the
compatibility check is caught; the attach itself runs unchecked, having already been
validated. When attaching many formulas, pass one `NetworkDynamics.formula_symbolcache(c)`.
"""
function add_initformula_lenient!(c, formula; symbolcache=nothing)
    try
        assert_initformula_compat(c, formula; symbolcache)
    catch e
        e isa ArgumentError || rethrow()
        @warn "Skipping an InitFormula which does not fit the compiled component :$(c.name): $(e.msg)" formula
        return nothing
    end
    add_initformula!(c, formula; check=false)  # already validated
    nothing
end
function add_guessformula_lenient!(c, formula; symbolcache=nothing)
    try
        assert_guessformula_compat(c, formula; symbolcache)
    catch e
        e isa ArgumentError || rethrow()
        @warn "Skipping a GuessFormula which does not fit the compiled component :$(c.name): $(e.msg)" formula
        return nothing
    end
    add_guessformula!(c, formula; check=false)  # already validated
    nothing
end

# Merge entries with the same raw target and an identical rhs into one; the merged entry is
# weak (or optional) only if all of them were. Entries with differing rhs are a real choice.
# For initf all of them are kept (`conflict=:keep`): which one fires, yields or disagrees is
# decided at init time, once values exist. Guesses keep just one and warn (`conflict=:warn`).
function _dedupe_resolved(resolved; conflict::Symbol, kind)
    by_target = OrderedDict{Symbol,Vector{Any}}()
    for r in resolved
        push!(get!(() -> Any[], by_target, r.target), r)
    end
    kept = Any[]
    for (target, group) in by_target
        # like `unique` by rhs, but a duplicate upgrades the kept entry: strong beats weak,
        # required beats optional
        variants = Any[]
        for g in group
            i = findfirst(v -> isequal(v.rhs, g.rhs), variants)
            if isnothing(i)
                push!(variants, g)
            else
                v = variants[i]
                variants[i] = merge(v, (; weak = v.weak && g.weak, optional = v.optional && g.optional))
                @debug "$kind: identical definitions for $target; keeping one."
            end
        end
        if length(variants) > 1 && conflict === :warn
            chosen = first(sort(variants; by = v -> repr(v.rhs)))
            @warn "$kind: conflicting definitions target $target (differing right-hand \
                   sides). Keeping $(repr(chosen.rhs)); dropping the rest."
            push!(kept, chosen)
        else
            append!(kept, variants)
        end
    end
    kept
end

# Build the actual Init/GuessFormula from a resolved entry. Identical for both formula types
# apart from the type name. The prettyprint mirrors the macro form a hand-written formula
# prints as (see `_macro_source_string`), even though these come from `initf`/guess metadata
# rather than an `@initformula` call — it reads nicer and keeps the two origins consistent.
function _build_formula(::Type{FT}, r) where {FT}
    macroname = "@" * lowercase(string(nameof(FT)))
    f = Symbolics.build_function([r.rhs], r.input_symbolic; expression=Val(false))[2]

    # spell the inputs as the `:sym` the macro form uses, in place of the symbolic variables
    rhsstring = repr(r.rhs)
    for input in r.input_symbolic
        rhsstring = replace(rhsstring, repr(input) => repr(getname(input)))
    end
    # `repr` prints a numeric coefficient times a variable as juxtaposition (`3x`); with the
    # variable now a `:sym` that would read as a range (`3:x`), so restore the explicit `*`.
    rhsstring = replace(rhsstring, r"(?<=[0-9.]):(?=[A-Za-z_])" => " * :")
    # bake the (resolved, post-dedupe) flags straight into the header so `prettyprint`
    # is the complete copy-pasteable recipe — see `_show_recipe`. guessf has no such variants.
    opts = FT === InitFormula ? [o for (o, on) in (("weak=true", r.weak), ("optional=true", r.optional)) if on] : String[]
    header = isempty(opts) ? macroname : "$macroname $(join(opts, " "))"
    prettyprint = "$header begin\n    $(repr(r.target)) = $(rhsstring)\nend"
    label = "$(r.target) = $(replace(repr(r.rhs), r"\(t\)" => ""))"
    FT === InitFormula ? FT(f, [r.target], r.input_names, prettyprint; weak=r.weak, optional=r.optional, label) :
                         FT(f, [r.target], r.input_names, prettyprint; label)
end

# Match `ex` against `factor * var` with a numeric, nonzero `factor` and a single variable.
# Returns `(factor, varname)` or `nothing`. Accepts exactly the shape `linear_expansion`
# reports as `factor*v + offset` with a single variable, numeric nonzero factor and zero
# offset; everything else (multi-variable, nonlinear, symbolic/affine, `0*x`) is rejected by
# the guards below. `linear_expansion` returns MTKv11 symbolic literals, so factor and offset
# go through `unwrap_const` and must land on a `Number` to count as numeric.
# Differentials need no handling: `generate_io_function` rejects rhs differentials upfront.
function _match_scaled_var(ex)
    vars = get_variables(ex)
    length(vars) == 1 || return nothing
    v = only(vars)

    _factor, _offset, islinear = Symbolics.linear_expansion(ex, v)
    islinear || return nothing
    factor = unwrap_const(_factor)
    offset = unwrap_const(_offset)
    (factor isa Number && offset isa Number) || return nothing
    iszero(offset) || return nothing
    (isfinite(factor) && !iszero(factor)) || return nothing

    (Float64(factor), getname(v))
end

"""
    build_obsrules(obseqs, outputeqs, eqs, am::AliasMap, iv) -> Vector{ResolutionRule}

Turns the symbolic equations of a compiled component into the `:derived` rules of the resolution
graph: one per observed and per output equation, plus the inverse of every relation `y ~ k*x`,
plus both directions of every algebraic equation `0 ~ a*x + b*y`.

Both directions are kept because which end of `i_r ~ -term_i_r` determines the other depends on
the query, not on the model. Time is never inverted onto, it is an argument of the model.

This is a separate view of `:observed`/`:outputeqs`/`:equations` and never rewrites them.
"""
function build_obsrules(obseqs, outputeqs, eqs, am::AliasMap, iv)
    ivname = getname(iv)
    rules = ResolutionRule[]
    for eq in Iterators.flatten((obseqs, outputeqs))
        haskey(am, getname(eq.lhs)) && continue # the re-inserted `alias ~ main` observation
        _push_eq_rules!(rules, eq, ivname)
    end
    for eq in eqs
        _push_constraint_rules!(rules, eq, ivname)
    end
    rules
end

# The symbols an equation reads as it is written, so an observable shows up under its own name.
# This is how the rules see the equation. The lhs of a differential equation is not one of them.
function equation_symbols(eq)
    vars = collect(get_variables(eq.rhs))
    isdifferential(eq.lhs) || append!(vars, get_variables(eq.lhs))
    sort!(unique!(getname.(vars)))
end

function _push_eq_rules!(rules, eq, ivname)
    lhsname = getname(eq.lhs)

    m = _match_scaled_var(eq.rhs)
    if !isnothing(m)
        factor, varname = m
        if varname == lhsname
            # `out ~ out` may appear -> skip
            isone(factor) && return rules
            _self_reference_error(eq)
        end
        push!(rules, _derived_rule(_scaled_payload(factor), lhsname, [varname]))
        # `ramp ~ 2t` must not invert
        if varname != ivname
            push!(rules, _derived_rule(_scaled_payload(inv(factor)), varname, [lhsname];
                                       label="inverse of :$lhsname"))
        end
        return rules
    end

    vars = collect(get_variables(eq.rhs))
    if isempty(vars)
        val = unwrap_const(Symbolics.value(eq.rhs))
        if val isa Number
            # `Float64` so all constant payloads share one closure type, see `_const_payload`
            push!(rules, _derived_rule(_const_payload(Float64(val)), lhsname, Symbol[]))
        end
        return rules
    end

    syms = getname.(vars)
    lhsname ∈ syms && _self_reference_error(eq)

    f = build_function([eq.rhs], vars; expression=Val(false))[2]
    push!(rules, _derived_rule(f, lhsname, syms))
end

# An algebraic equation relating exactly two symbols determines either one from the other, so
# both directions become rules. Everything wider is left alone: with two unknowns still in the
# equation there is nothing a rule could compute, and that is the multi-injector bus case.
function _push_constraint_rules!(rules, eq, ivname)
    m = _match_binary_relation(eq)
    isnothing(m) && return rules
    (a, x), (b, y) = m
    x == ivname || push!(rules, _derived_rule(_scaled_payload(-b / a), x, [y];
                                              label="constraint on :$x"))
    y == ivname || push!(rules, _derived_rule(_scaled_payload(-a / b), y, [x];
                                              label="constraint on :$y"))
    rules
end

# Match an equation against `0 ~ a*x + b*y` with numeric, nonzero `a`/`b` and exactly two
# variables; returns `((a, xname), (b, yname))` or `nothing`. Coefficients built from parameters
# are deliberately not accepted — same line `_match_scaled_var` draws.
# Differential rows never match: their lhs is `D(x)` rather than 0.
function _match_binary_relation(eq)
    isequal(unwrap_const(eq.lhs), 0) || return nothing
    vars = get_variables(eq.rhs)
    length(vars) == 2 || return nothing
    x, y = vars

    _a, rest, islinear = Symbolics.linear_expansion(eq.rhs, x)
    islinear || return nothing
    _b, _offset, islinear = Symbolics.linear_expansion(rest, y)
    islinear || return nothing

    a, b, offset = unwrap_const(_a), unwrap_const(_b), unwrap_const(_offset)
    (a isa Number && b isa Number && offset isa Number) || return nothing
    iszero(offset) || return nothing
    (isfinite(a) && !iszero(a) && isfinite(b) && !iszero(b)) || return nothing

    ((Float64(a), getname(x)), (Float64(b), getname(y)))
end

_self_reference_error(eq) =
    error("Equation $eq is self-referential: its lhs appears in its rhs. Such an equation \
           constrains its lhs rather than defining it and must not be an observed or output \
           equation; the lhs has to be defined in terms of other variables/parameters/observables.")

# most observed equations have one of these two shapes, so give them a hand-written closure
# instead of a compiled one. One closure each means one type each, however many rules there are.
_scaled_payload(factor) = (out, u) -> (out[1] = factor * u[1]; nothing)
_const_payload(value) = (out, _) -> (out[1] = value; nothing)

_derived_rule(f, out, syms; label=nothing) =
    ResolutionRule(f, [out], syms; provenance=:derived, optional=true, label)

function NetworkDynamics._multiline_repr(eqs::Vector{Equation}; prefix="")
    lines = map(eqs) do eq
        prefix * repr(eq.lhs) * " &~ " * repr(eq.rhs)
    end
    join(NetworkDynamics._align_strings(lines), "\n")
end

function _compare_mtkcompile(VEModel, args, kwargs)
    m1 = VEModel(args...; mtkcompile=true, kwargs...)
    m2 = VEModel(args...; mtkcompile=false, kwargs...)

    # bench for .5 second
    maxiter = 5
    t1min = typemax(Float64)
    iter = 0
    start = time()
    while time() - start < 1 && iter < maxiter
        t = @elapsed VEModel(args...; mtkcompile=true, kwargs..., verbose=false)
        t1min = min(t1min, t)
        iter += 1
    end
    t2min = typemax(Float64)
    iter = 0
    start = time()
    while time() - start < 1 && iter < maxiter
        t = @elapsed VEModel(args...; mtkcompile=false, kwargs..., verbose=false)
        t2min = min(t2min, t)
        iter += 1
    end

    printstyled("Timings:", color=:blue, bold=true)
    print("\n  with mtk:        ", NetworkDynamics.str_significant(t1min; sigdigits=4), " seconds")
    print("\n  witout mtk:      ", NetworkDynamics.str_significant(t2min; sigdigits=4), " seconds")
    print("\n  speedup without: ")
    printstyled(NetworkDynamics.str_significant(t2min/t1min; sigdigits=3)*"x", color=(t2min<t1min) ? :green : :red, bold=true)
    println()

    printstyled("States:", color=:blue, bold=true)
    if NetworkDynamics.insym(m1) == NetworkDynamics.insym(m2)
        printstyled("\n  Insym match! ", color=:green, bold=true)
    else
        printstyled("\n  Insym dont match! ", color=:red, bold=true)
    end
    if NetworkDynamics.outsym(m1) == NetworkDynamics.outsym(m2)
        printstyled("\n  Outsym match! ", color=:green, bold=true)
    else
        printstyled("\n  Outsym dont match! ", color=:red, bold=true)
    end
    samesym = Set(NetworkDynamics.sym(m1)) == Set(NetworkDynamics.sym(m2))
    if samesym
        printstyled("\n  Syms match! ", color=:green, bold=true)
    else
        printstyled("\n  Syms dont match! ", color=:red, bold=true)
        dim1 = NetworkDynamics.dim(m1)
        dim2 = NetworkDynamics.dim(m2)
        if dim1 == dim2
            println("\n  Both have $(dim1) states")
        else
            print("\n    with MTK:    ")
            printstyled("$(dim1) states", color=(dim2>dim1) ? :green : :red)
            print("\n    without MTK: ")
            printstyled("$(dim2) states", color=(dim1>dim2) ? :green : :red)
        end
        identical = collect(NetworkDynamics.sym(m1) ∩ NetworkDynamics.sym(m2))
        print("\n    Identical syms:  ", inline_repr(identical))
        m1_specific = collect(setdiff(NetworkDynamics.sym(m1), identical))
        print("\n    Only with mtk:   ", inline_repr(m1_specific))
        m2_specific = collect(setdiff(NetworkDynamics.sym(m2), identical))
        print("\n    Only witout mtk: ", inline_repr(m2_specific))
    end
    samepsyms =  Set(NetworkDynamics.psym(m1)) == Set(NetworkDynamics.psym(m2))
    if samepsyms
        printstyled("\n  Psyms match! ", color=:green, bold=true)
    else
        printstyled("\n  Psyms dont match! ", color=:red, bold=true)
    end
    !isnothing(m1.extin) || !isnothing(m2.extin) && error("Comparison for extin not supported.")

    # Numerical comparison: seed the model with more states from rand inputs,
    # then reconstruct the smaller model's inputs using m_big's state + observed values.
    printstyled("\nComparison of f & g outputs with random inputs: ", color=:blue, bold=true)
    if !samepsyms
        printstyled("\n  Skipped: psyms don't match", color=:yellow, bold=true)
    else
        m_big, m_small = NetworkDynamics.dim(m1) >= NetworkDynamics.dim(m2) ? (m1, m2) : (m2, m1)
        psym_perm = [findfirst(==(p), NetworkDynamics.psym(m_small)) for p in NetworkDynamics.psym(m_big)]

        # Seed from m_small: its states are all "real" (no algebraically lifted extras),
        # so the result is consistent without any post-hoc fixup.
        outs_small, du_small, u_small, ins, p_small, t = NetworkDynamics.rand_inputs_fg(m_small)
        NetworkDynamics.compfg(m_small)(outs_small, du_small, u_small, ins, p_small, t)

        # collect m_small's observed and output values for filling m_big
        obsout_small = zeros(length(NetworkDynamics.obssym(m_small)))
        if !isempty(obsout_small) && !isnothing(m_small.obsf)
            m_small.obsf(obsout_small, u_small, ins..., p_small, t)
        end
        outs_small_flat  = reduce(vcat, outs_small)
        outsym_small_flat = reduce(vcat, NetworkDynamics.outsym(m_small))

        # for each state of m_big: look it up in m_small.sym, obssym, then outsym
        u_big_raw = map(NetworkDynamics.sym(m_big)) do s
            idx = findfirst(==(s), NetworkDynamics.sym(m_small))
            !isnothing(idx) && return u_small[idx]
            idx = findfirst(==(s), NetworkDynamics.obssym(m_small))
            !isnothing(idx) && return obsout_small[idx]
            idx = findfirst(==(s), outsym_small_flat)
            !isnothing(idx) && return outs_small_flat[idx]
            return nothing
        end

        n_missing = count(isnothing, u_big_raw)
        if n_missing > 0 || any(isnothing, psym_perm)
            missing_syms = NetworkDynamics.sym(m_big)[findall(isnothing, u_big_raw)]
            printstyled("\n  Skipped: $n_missing state(s) of larger model could not be seeded: $(inline_repr(missing_syms))",
                        color=:yellow, bold=true)
        else
            u_big  = Float64[x for x in u_big_raw]
            p_big  = p_small[psym_perm]
            outs_big = copy.(outs_small)
            du_big   = zeros(NetworkDynamics.dim(m_big))

            NetworkDynamics.compfg(m_big)(outs_big, du_big, u_big, ins, p_big, t)

            _mm_diag(m) = begin
                mm = m.mass_matrix
                mm isa UniformScaling ? fill(Int(mm.λ), NetworkDynamics.dim(m)) : LinearAlgebra.diag(mm)
            end
            sym_big   = NetworkDynamics.sym(m_big)
            sym_small = NetworkDynamics.sym(m_small)
            diff_idx_big = findall(!=(0), _mm_diag(m_big))
            alg_idx_big  = findall(==(0), _mm_diag(m_big))
            diff_idx_s   = findall(!=(0), _mm_diag(m_small))
            alg_idx_s    = findall(==(0), _mm_diag(m_small))

            # named diff-state pairs: same symbol name in both models
            named_diff_pairs = Tuple{Int,Int}[]
            matched_big_diff = Set{Int}()
            unmatched_small_diff = Int[]
            for j in diff_idx_s
                idx = findfirst(==(sym_small[j]), sym_big)
                if !isnothing(idx) && idx ∈ diff_idx_big && idx ∉ matched_big_diff
                    push!(named_diff_pairs, (idx, j))
                    push!(matched_big_diff, idx)
                else
                    push!(unmatched_small_diff, j)
                end
            end

            # greedy matching for remaining alg + unmatched diff states
            remaining_big   = [filter(i -> i ∉ matched_big_diff, diff_idx_big); alg_idx_big]
            remaining_small = [unmatched_small_diff; alg_idx_s]
            greedy_matched = 0
            greedy_total   = length(remaining_small)
            if !isempty(remaining_small) && !isempty(remaining_big)
                cost = [min(abs(du_big[i] - du_small[j]), abs(du_big[i] + du_small[j]))
                        for i in remaining_big, j in remaining_small]
                used_big   = falses(length(remaining_big))
                used_small = falses(greedy_total)
                for _ in 1:greedy_total
                    best = Inf; bi = bj = 0
                    for i in eachindex(remaining_big), j in 1:greedy_total
                        !used_big[i] && !used_small[j] && cost[i,j] < best &&
                            (best = cost[i,j]; bi = i; bj = j)
                    end
                    bi == 0 && break
                    used_big[bi] = used_small[bj] = true
                    best < 1e-6 && (greedy_matched += 1)
                end
            end

            maxodiff = maximum(abs.(reduce(vcat, outs_big) .- reduce(vcat, outs_small)), init=0.0)
            maxdiff_diff = isempty(named_diff_pairs) ? 0.0 :
                maximum(abs(du_big[i] - du_small[j]) for (i, j) in named_diff_pairs)

            alg_syms_big   = Set(sym_big[alg_idx_big])
            alg_syms_small = Set(sym_small[alg_idx_s])
            alg_sets_differ = alg_syms_big != alg_syms_small
            if alg_sets_differ
                printstyled("\n  (!) Alg state sets differ — output & remaining-state comparison",
                            color=:yellow)
                printstyled("\n      may be unreliable (models not on a shared constraint manifold)",
                            color=:yellow)
            end
            if maxodiff < 1e-6
                printstyled("\n  Outputs match!         ", color=:green, bold=true)
            else
                c = alg_sets_differ ? :yellow : :red
                printstyled("\n  Outputs dont match!    ", color=c, bold=true)
            end
            print("max diff: ", NetworkDynamics.str_significant(maxodiff; sigdigits=3))
            if isempty(named_diff_pairs)
                printstyled("\n  No named diff states   ", color=:yellow, bold=true)
            elseif maxdiff_diff < 1e-6
                printstyled("\n  Diff states match!     ", color=:green, bold=true)
            else
                printstyled("\n  Diff states dont match!", color=:red, bold=true)
            end
            !isempty(named_diff_pairs) &&
                print("max diff: ", NetworkDynamics.str_significant(maxdiff_diff; sigdigits=3))
            if greedy_total == 0
                # nothing to report
            elseif greedy_matched == greedy_total
                printstyled("\n  Remaining states match! ($greedy_matched/$greedy_total)", color=:green, bold=true)
            else
                c = alg_sets_differ ? :yellow : (greedy_matched == 0 ? :red : :yellow)
                printstyled("\n  Remaining states: $greedy_matched/$greedy_total matched", color=c, bold=true)
            end
        end
    end
    println()

    # return based on default
    return_mtkcompile = MTKCOMPILE_DEFAULT[] === :compare ? false : MTKCOMPILE_DEFAULT[]
    if return_mtkcompile
        return m1 # return the one with mtkcompile
    else
        return m2 # return the one without mtkcompile
    end
end
