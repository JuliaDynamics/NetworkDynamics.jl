####
#### NWParameter and NWState objects as value provider
####

"""
    NWParameter(nw_or_nw_wrapper, pflat)

Indexable wrapper for flat parameter array `pflat`. Needs Network or wrapper of
Network, e.g. `ODEProblem`.

```
p = NWParameter(nw)
p.v[idx, :sym]               # get parameter :sym of vertex idx
p.e[idx, :sym]               # get parameter :sym of edge idx
p[VIndex(idx, :sym)]         # get parameter using VIndex
p[VIndex(idx, ParamIdx(1))]  # get first parameter by numeric index
```

Using the special `.v` and `.e` properties, you get a [`FilteringProxy`](@ref) object which allows
for interactive filtering, inspection and changing of parameters. See [`FilteringProxy`](@ref) for details.

Get flat array representation using [`pflat`](@ref). The order of parameters in the flat
representation corresponds to the order given by [`parameter_symbols`](@ref).

See also: [`NWState`](@ref), [`VIndex`](@ref), [`EIndex`](@ref), [`generate_indices`](@ref), [`FilteringProxy`](@ref)
"""
struct NWParameter{P,NW<:Network}
    nw::NW
    pflat::P
    function NWParameter(thing, pflat)
        nw = extract_nw(thing)
        new{typeof(pflat),typeof(nw)}(nw, pflat)
    end
end

Base.eltype(p::NWParameter) = eltype(p.pflat)
Base.length(s::NWParameter) = length(s.pflat)

"""
    NWParameter(nw::Network; kwargs...)

Returns the parameters of `NWState(nw; kwargs...)`, with the same keywords, see [`NWState`](@ref).
"""
NWParameter(nw::Network; kwargs...) = NWState(nw; kwargs...).p

"""
    NWParameter(p::NWParameter; ptype=typeof(p.pflat))

Create `NWParameter` based on other parameter object, just convert type.
"""
function NWParameter(p::NWParameter; ptype=typeof(p.pflat))
    NWParameter(p.nw, _convertorcopy(ptype,pflat(p)))
end

"""
    NWParameter(int::SciMLBase.DEIntegrator)

Create `NWParameter` object from `integrator`.
"""
function NWParameter(int::SciMLBase.DEIntegrator; kwargs...)
    _no_integrator_kwargs(kwargs)
    NWParameter(int, int.p)
end

"""
    NWParameter(prob::SciMLBase.ODEProblem; ptype=typeof(prob.p))

Create `NWParameter` object from a copy of the parameters of `prob`.
"""
function NWParameter(prob::SciMLBase.ODEProblem; ptype=typeof(prob.p))
    NWParameter(prob, _convertorcopy(ptype, prob.p))
end

# the integrator constructors share the arrays of the integrator, so there is nothing to convert
function _no_integrator_kwargs(kwargs)
    isempty(kwargs) && return
    throw(ArgumentError("Constructing NWState/NWParameter from an integrator takes no keyword \
                         arguments, got $(join(keys(kwargs), ", "))."))
end


"""
    NWState(nw_or_nw_wrapper, uflat, [pflat], [t])

Indexable wrapper for flat state & parameter array. Needs Network or wrapper of
Network, e.g. `ODEProblem`.

```
s = NWState(nw)
s.v[idx, :sym]                   # get state :sym of vertex idx
s.e[idx, :sym]                   # get state :sym of edge idx
s.p.v[idx, :sym]                 # get parameter :sym of vertex idx
s.p.e[idx, :sym]                 # get parameter :sym of edge idx
s[VIndex(idx, :sym)]             # get state using VIndex
s[VIndex(idx, StateIdx(1))]      # get first state by numeric index
s[VIndex(idx, ParamIdx(1))]      # get first parameter by numeric index
```

Using the special `.v` and `.e` properties, you get a [`FilteringProxy`](@ref) object which allows
for interactive filtering, inspection and changing of states. See [`FilteringProxy`](@ref) for details.

Get flat array representation using [`uflat`](@ref) and [`pflat`](@ref). The order of states in the flat
representation corresponds to the order given by [`variable_symbols`](@ref), and the order of parameters
corresponds to [`parameter_symbols`](@ref).

See also: [`NWParameter`](@ref), [`VIndex`](@ref), [`EIndex`](@ref), [`generate_indices`](@ref), [`FilteringProxy`](@ref)
"""
struct NWState{U,P,T,NW<:Network}
    nw::NW
    uflat::U
    p::P
    t::T
    function NWState(thing, uflat::AbstractVector, p=nothing, t=nothing)
        nw = extract_nw(thing)
        @argcheck length(uflat) == dim(nw) "Length of uflat ($(length(uflat))) does not match number of states in network ($(dim(nw)))."
        _p = p isa Union{NWParameter,Nothing} ? p : NWParameter(nw, p)
        s = new{typeof(uflat),typeof(_p),typeof(t),typeof(nw)}(nw,uflat,_p,t)
        @argcheck isnothing(p) || s.nw === s.p.nw
        return s
    end
end

"""
    NWState(p::NWParameter, uflat)

Wrap `uflat` together with the parameter object `p` (not copied).
"""
NWState(p::NWParameter, uflat::AbstractVector) = NWState(p.nw, uflat, p)

"""
    NWState(nw::Network;
            utype=Vector{Float64}, ufill=filltype(utype),
            ptype=Vector{Float64}, pfill=filltype(ptype),
            default=true, guess=false, apply_formulas=true,
            verbose=false)

Creates "empty" `NWState` object for the Network `nw` with flat types
`utype` & `ptype`. The arrays will be prefilled with `ufill` and `pfill`
respectively (defaults to NaN).

If `default=true` the state & parameter values are filled in the following order.
A component with an init snapshot (from `writeback=:snapshot`, see
[`initialize_component!`](@ref)) is filled from the snapshot alone, without the steps below.
 1. `default` metadata values, falling back to `init` metadata values.
 2. If `apply_formulas=true`: [`InitFormula`](@ref)s whose inputs are all
    non-`NaN` are evaluated (in topological order). Formulas always overwrite
    existing values. Formulas whose inputs are undefined are skipped.
 3. If `guess=true`: `guess` metadata values for any remaining `NaN` symbols.
 4. If `guess=true` and `apply_formulas=true`: [`GuessFormula`](@ref)s are applied
    to fill remaining symbols. Inputs are looked up from defaults first, then
    guesses. Formulas whose inputs are still undefined are skipped.

`guess=:states` does the same as `guess=true`, but the guesses only fill states. Parameters
keep their default or formula value, or stay `NaN`.

Values and formulas are canonicalized first, so it does not matter which member of an
alias class a `default`/`guess` was written against, nor whether a formula targets an alias
or reads an observable. Note that no time is available here: a formula reading an
observable which depends explicitly on time is skipped like any other unresolvable one.

If `verbose=true`, print information about which formulas are applied and which
values are set or skipped.
"""
function NWState(nw::Network;
                 utype=Vector{Float64}, ufill=filltype(utype),
                 ptype=Vector{Float64}, pfill=filltype(ptype),
                 default=true, guess=false, apply_formulas=true,
                 verbose=false)
    uflat = _init_flat(utype, dim(nw), ufill)
    p = NWParameter(nw, _init_flat(ptype, pdim(nw), pfill))
    s = NWState(nw, uflat, p, nothing)
    default || return s

    # resolve `default_from` metadata into per-component weak InitFormulas
    add_initf = apply_formulas ? resolve_default_from(nw, nothing, nothing; verbose) : nothing

    for (i, cm) in pairs(nw.im.vertexm)
        addf = isnothing(add_initf) ? nothing : get(add_initf, VIndex(i), nothing)
        for (k, v) in _get_appropriate_dict(VIndex(i), cm; guess, apply_formulas, verbose, additional_initformula=addf)
            nwidx = VIndex(i, k)
            setindex!(s, v, nwidx)
        end
    end
    for (i, cm) in pairs(nw.im.edgem)
        addf = isnothing(add_initf) ? nothing : get(add_initf, EIndex(i), nothing)
        for (k, v) in _get_appropriate_dict(EIndex(i), cm; guess, apply_formulas, verbose, additional_initformula=addf)
            nwidx = EIndex(i, k)
            setindex!(s, v, nwidx)
        end
    end

    return s
end
# Values are canonicalized here, like in `initialize_component`: which member of an alias
# class a value was written against should not decide whether it survives the `valid_keys`
# filter below. Does nothing without an aliasmap.
function _get_appropriate_dict(cidx, cm; guess, apply_formulas, verbose, additional_initformula=nothing)
    if !(guess isa Bool || guess === :states)
        throw(ArgumentError("guess must be true, false or :states, got $(repr(guess))."))
    end
    am = get_aliasmap(cm)
    # states and parameters: all an `NWState` can hold, hence both what the passes below aim at
    # and what survives the filter at the end
    valid_keys = Set(vcat(sym(cm), psym(cm)))

    # the init snapshot is the complete state, nothing to derive
    snapshot = init_snapshot(cm)
    isnothing(snapshot) || return filter(p -> p.first ∈ valid_keys, snapshot)

    defaults = canonicalize_valuedict(am, get_defaults_or_inits_dict(cm); what=:default, verbose)
    # fold the network-resolved `default_from` weak formulas (passed per component by the
    # constructor) into the component's own init formulas, so a `default_from` copy also
    # materializes on reconstruction — same combined set `initialize_component` uses.
    if apply_formulas
        metadata_initf = has_initformula(cm) ? get_initformulas(cm) : nothing
        combined_initf = collect_as(InitFormula, metadata_initf, additional_initformula)
        verbose && !isempty(combined_initf) && println("Applying InitFormulas for $(cidx) ($(cm.name))...")
        # called even without InitFormulas: the obsrules can carry a default on an observable
        # over to a state or parameter (e.g. θ = 0.5 with θ ~ -u_r gives u_r), and that has to
        # happen before `valid_keys` drops the observable
        extend_knowns_by_formulas!(defaults, cm, combined_initf;
                                   am, targets=valid_keys, error_unresolvable=false, verbose)
    end
    if guess !== false
        guesses = canonicalize_valuedict(am, get_guesses_dict(cm); what=:guess, on_conflict=:keepfirst, verbose)
        if apply_formulas
            guessf = has_guessformula(cm) ? get_guessformulas(cm) : GuessFormula[]
            verbose && !isempty(guessf) && println("Applying GuessFormulas for $(cidx) ($(cm.name))...")
            # unconditional for the same reason as the init pass above
            extend_guesses_by_formulas!(guesses, defaults, cm, guessf;
                                        am, targets=valid_keys, error_unresolvable=false, verbose)
        end
        # guesses of parameters may feed the formulas above, but never land in the state
        guess === :states && filter!(p -> p.first ∈ sym(cm), guesses)
        defaults = merge(guesses, defaults) # defaults overwrite guesses
    end
    # this filter is also what discards the init-time scratch values of pinned observables
    filter!(p -> p.first ∈ valid_keys, defaults)
end

"""
    NWState(s::NWState; utype=typeof(uflat(s)), ptype=typeof(pflat(s)))

Create `NWState` based on other state object, just convert types.
"""
function NWState(s::NWState;
                 utype=typeof(uflat(s)),
                 ptype=typeof(pflat(s)))
    p = NWParameter(s.p; ptype)
    NWState(s.nw, _convertorcopy(utype,uflat(s)), p, s.t)
end

"""
    NWParameter(s::NWState; ptype=typeof(pflat(s)))

Copy the parameters of state `s`.
"""
function NWParameter(s::NWState; kwargs...)
    isnothing(s.p) && throw(ArgumentError("NWState has no parameters attached."))
    NWParameter(s.p; kwargs...)
end

"""
    NWState(int::SciMLBase.DEIntegrator)

Create `NWState` object from `integrator`.
"""
function NWState(int::SciMLBase.DEIntegrator; kwargs...)
    _no_integrator_kwargs(kwargs)
    NWState(int, int.u, int.p, int.t)
end

"""
    NWState(prob::SciMLBase.ODEProblem; utype=typeof(prob.u0), ptype=typeof(prob.p))

Create `NWState` object from copies of `u0` and `p` of `prob`, at the first time of `tspan`.
"""
function NWState(prob::SciMLBase.ODEProblem; utype=typeof(prob.u0), ptype=typeof(prob.p))
    NWState(prob, _convertorcopy(utype, prob.u0), _convertorcopy(ptype, prob.p), prob.tspan[1])
end

"""
    NWState(sol::SciMLBase.AbstractODESolution, t)

Create `NWState` object from solution object `sol` for timepoint `t`.

Copies both u and p objects so you cannot mess with the solution through NWState object.
"""
function NWState(sol::SciMLBase.AbstractODESolution, t::Number)
    u = sol(t)
    discs = RecursiveArrayTools.get_discretes(sol)
    para_ts = discs[DEFAULT_PARA_TS_IDX]

    tidx = findfirst(_t -> _t > t, para_ts.t)
    p = if isnothing(tidx)
        para_ts.u[end]
    else
        para_ts.u[tidx-1]
    end

    NWState(sol, copy(u), copy(p), t)
end

# init flat array of type T with length N. Init with nothing if possible, else with zeros
function _init_flat(T, N, fill)
    vec = T(undef, N)
    fill!(vec, fill)
end

"""
    filltype(T)

Return a value which will be used to fill an abstract array of type `T`.

- `nothing` if eltype(T) allows nothing
- `missing` if eltype(T) allows missing
- `NaN` if eltype(T) is a `AbstractFloat
- `zero(eltype(T))` else.
"""
function filltype(T::Type{<:AbstractVector})
    elT = eltype(T)
    if Nothing <: elT
        nothing
    elseif Missing <: elT
        missing
    elseif elT <: AbstractFloat
        NaN
    else
        zero(elT)
    end
end

_convertorcopy(::Type{T}, x::T) where {T} = copy(x)
_convertorcopy(T, x) = convert(T, x)

Base.eltype(s::NWState) = eltype(s.uflat)
Base.length(s::NWState) = length(s.uflat)
"""
    uflat(s::NWState)

Retrieve the wrapped flat array representation of the state. The order of states in this
flat representation corresponds exactly to the order given by [`variable_symbols`](@ref).
"""
uflat(s::NWState) = s.uflat
"""
    pflat(p::NWParameter)
    pflat(s::NWState)

Retrieve the wrapped flat array representation of the parameters. The order of parameters in this
flat representation corresponds exactly to the order given by [`parameter_symbols`](@ref).
"""
pflat(s::NWState) = pflat(s.p)
pflat(p::NWParameter) = p.pflat

Base.broadcastable(s::NWState) = Ref(s)

SII.symbolic_container(s::NWState) = s.nw
SII.symbolic_container(s::NWParameter) = s.nw
SII.state_values(s::NWState) = s.uflat
SII.state_values(s::NWParameter) = error("Parameter type does not hold State values.")
SII.parameter_values(s::NWState) = s.p isa NWParameter ? SII.parameter_values(s.p) : s.p
SII.parameter_values(p::NWParameter) = p.pflat
SII.current_time(s::NWState) = s.t
SII.current_time(s::NWParameter) = error("Parameter type does not holde time value.")

# NWParameter: getindex
Base.getindex(p::NWParameter, ::Colon) = pflat(p)
# HACK: _expand_and_collect to workaround https://github.com/SciML/SymbolicIndexingInterface.jl/issues/94
function Base.getindex(p::NWParameter, idx::Union{SymbolicIndex, AbstractVector, Tuple})
    SII.getp(p, _expand_and_collect(p, idx))(p)
end

# NWParameter: setindex!
function Base.setindex!(p::NWParameter, val, idx)
    setter = SII.setp(p, idx)
    _chk_dimensions(setter, val)
    setter(p, val)
end

# NWState: getindex
Base.getindex(s::NWState, ::Colon) = uflat(s)
function Base.getindex(s::NWState, idx::Union{SymbolicIndex, AbstractVector, Tuple})
    # for non-vector we can use getu regardless
    # for vector, SII will dispatch to getp when all are parameters, which requires _exapand_and_collect
    if SII.symbolic_type(idx) != SII.ScalarSymbolic() && SII.is_parameter(s, idx)
        getindex(s.p, idx) # this will expand and collect
    else
        SII.getu(s, idx)(s)
    end
end

# NWState: setindex!
function Base.setindex!(s::NWState, val, idx)
    setter = SII.setu(s, idx)
    _chk_dimensions(setter, val)
    setter(s, val)
end

function _chk_dimensions(::Union{SII.SetParameterIndex,SII.SetStateIndex}, val)
    length(val) == 1 || throw(DimensionMismatch("Cannot set a single index to multiple values $val."))
end
_chk_dimensions(s::SII.ParameterHookWrapper, val) = _chk_dimensions(s.setter, val)
function _chk_dimensions(ms::SII.MultipleSetters, val)
    if length(ms.setters) != length(val)
        msg = if length(val) == 1
            "Cannot set multiple indices ($(length(ms.setters))) to single value $val. Consider using broadcasted .= syntax."
        else
            "Cannot set multiple indices ($(length(ms.setters))) to $(length(val)) values $val."
        end
        throw(DimensionMismatch(msg))
    end
end


####
#### Comparison of states/parameters
####
function Base.:(==)(s1::NWState, s2::NWState)
    s1 === s2 && return true
    SII.variable_symbols(s1) == SII.variable_symbols(s2) || return false
    uflat(s1) == uflat(s2) || return false
    s1.p == s2.p
end
function Base.:(==)(p1::NWParameter, p2::NWParameter)
    p1 === p2 && return true
    SII.parameter_symbols(p1) == SII.parameter_symbols(p2) || return false
    pflat(p1) == pflat(p2)
end
function Base.isapprox(s1::NWState, s2::NWState; kwargs...)
    s1 === s2 && return true
    SII.variable_symbols(s1) == SII.variable_symbols(s2) || return false
    isapprox(uflat(s1), uflat(s2); kwargs...) || return false
    isapprox(s1.p, s2.p; kwargs...)
end
function Base.isapprox(p1::NWParameter, p2::NWParameter; kwargs...)
    p1 === p2 && return true
    SII.parameter_symbols(p1) == SII.parameter_symbols(p2) || return false
    isapprox(pflat(p1), pflat(p2); kwargs...)
end


####
#### enable broadcasted setindex
#### https://discourse.julialang.org/t/broadcasting-setindex-is-a-noobtrap/94700
####
Base.dotview(s::Union{NWParameter, NWState}, idxs...) = view(s, idxs...)

# NWParameter: view
Base.view(s::NWParameter, ::Colon) = s.pflat
function Base.view(p::NWParameter, idx::SymbolicIndex)
    if !SII.is_parameter(p, idx)
        throw(ArgumentError("Cannot create view into NWParameter: Index $idx is not a valid \
            parameter index (states and observables are not allowed)."))
    end
    view(p.pflat, SII.parameter_index(p, idx))
end
function Base.view(p::NWParameter, idxs)
    if !(all(i -> SII.is_parameter(p, i), idxs))
        throw(ArgumentError("Cannot create view into NWParameter: Index $idxs is not a valid \
            parameter index collection (states and observables are not allowed)."))
    end
    view(p.pflat, map(i -> SII.parameter_index(p, i), idxs))
end

# NWState: view
Base.view(s::NWState, ::Colon) = s.uflat
function Base.view(s::NWState, idx::SymbolicIndex)
    if SII.is_variable(s, idx)
        return view(uflat(s), SII.variable_index(s, idx))
    elseif SII.is_parameter(s, idx)
        isnothing(s.p) && throw(ArgumentError("Cannot create view into NWState: No parameter array present."))
        return view(pflat(s), SII.parameter_index(s, idx))
    else
        throw(ArgumentError("Cannot create view into NWState: Index $idx is neither state \
            nor parameter index (observables are not allowed)."))
    end
    view(uflat(s), SII.variable_index(s, idx))
end
function Base.view(s::NWState, idxs)
    if isnothing(s.p) && any(i -> SII.is_parameter(s, i), idxs)
        throw(ArgumentError("Cannot create view into NWState: No parameter array present."))
    end
    if all(i -> SII.is_variable(s, i), idxs)
        _viewidx =  map(i -> SII.variable_index(s, i), idxs)
        return view(uflat(s), _viewidx)
    elseif all(i -> SII.is_parameter(s, i), idxs)
        _viewidx =  map(i -> SII.parameter_index(s, i), idxs)
        return view(pflat(s), _viewidx)
    else
        throw(ArgumentError("Cannot create view into NWState: Index $idxs is neither a valid \
            parameter nor state index collection (observables are not allowed)."))
    end
end

###
### Indexing generation
###
struct AllVertices end
struct AllEdges end

"""
    generate_indices(inpr, compfilter=nothing, varfilter=nothing;
                    s=true, p=true, out=true, obs=true, in=true, just_count=false)

Generate collections of valid symbolic indices with flexible filtering criteria.

## Arguments
- `inpr`: Index provider - Network or Network wrapper like `NWState`, `NWParameter`, `sol`, etc.
- `compfilter`
  - `nothing` - matches all components (default)
  - `VIndex(1)` - matches component by number
  - `VIndex(:name)` - matches by exact component name
  - `VIndex("pattern")` or `VIndex(r"pattern")` - matches by `contains(name, pattern)`
  - Vector-like: `VIndex(1:10)` matches vertices 1-10, `[VIndex(:), EIndex(:)]` matches all vertices and edges
  - `EIndex(src=>dst)` - matches edges where src and dst vertices match (can be Int, Symbol, Regex, ...)
- `varfilter`
  - `nothing` - matches all variables (default)
  - `:name` - matches variable `:name` exactly
  - `"namepart"` or `r"namepart"` - matches by `contains(variable_name, pattern)`
  - `StateIdx(1)` or `ParamIdx(1)` - matches by numeric position
  - Vector-like: `[:foo, StateIdx(1), r"part"]` looks up one filter after the other

Lists (`compfilter` and `varfilter`) are resolved entry by entry, so the indices come in the written
order. Entries without a match are skipped. Within a component every symbol appears only once, but a
component which is matched by two entries appears twice.

## Keyword Arguments
- `s=true` - include states
- `p=true` - include parameters
- `out=true` - include outputs
- `obs=true` - include observables
- `in=true` - include inputs
- `just_count=false` - return count instead of indices

## Examples
```julia
# All vertex states and parameters
generate_indices(nw, VIndex(:))

# Parameters of vertex with name :generator
generate_indices(nw, VIndex(:generator); s=false, p=true, out=false)

# All variables containing "voltage" in vertices 1-5
generate_indices(nw, VIndex(1:5), "voltage")

# First parameter of all vertices using numeric indexing
generate_indices(nw, VIndex(:), ParamIdx(1); s=false, out=false)
```

See also: [`FilteringProxy`](@ref), [`vidxs`](@ref), [`eidxs`](@ref), [`vpidxs`](@ref), [`epidxs`](@ref)
"""
function generate_indices(inpr, compfilter=nothing, varfilter=nothing; s=true, p=true, out=true, obs=true, in=true,
    return_types=false, just_count=false)
    nw = extract_nw(inpr)
    indices = !just_count ? SymbolicIndex[] : nothing
    types = return_types ? Symbol[] : nothing

    switches = (; s, p, out, obs, in)
    varfilter = _normalize_varfilter(varfilter, switches)
    count = _collect_indices!(nw, indices, types, compfilter, varfilter, switches)
    @assert isnothing(indices) || count == length(indices)

    if just_count
        return count
    elseif return_types
        return indices, types
    else
        return indices
    end
end
generate_indices(inpr, s::SymbolicIndex; kwargs...) = generate_indices(inpr, idxtype(s)(s.compidx), s.subidx; kwargs...)
# plain numbers become StateIdx or ParamIdx, lists become lists of single filters
function _normalize_varfilter(varfilter, switches)
    if varfilter isa Union{AbstractVector, Tuple, ITERATABLE_NUMERIC_SUB_IDX}
        [_normalize_varfilter(entry, switches) for entry in varfilter]
    elseif !(varfilter isa Union{Int, Colon})
        varfilter
    elseif switches.s
        StateIdx(varfilter)
    elseif switches.p
        ParamIdx(varfilter)
    else
        throw(ArgumentError("varfilter as Int or collection of Ints only makes sense if either s or p is true."))
    end
end
# Finds the components for the compfilter and collects the matching symbols of each one. A list
# calls the function again for every entry, which is what keeps the written order.
# Pushes to `indices` and `types` (unless they are nothing) and returns the number of matches.
function _collect_indices!(nw, indices, types, compfilter, varfilter, switches)
    collect_entry(entry) = _collect_indices!(nw, indices, types, entry, varfilter, switches)
    collect_component(cidx) = _collect_symbols!(nw, indices, types, cidx, varfilter, switches)

    if compfilter isa Union{AbstractVector, Tuple}
        # apply over each entry of filter
        sum(collect_entry, compfilter; init=0)
    elseif compfilter isa SymbolicIndex{<:Union{AbstractVector, Tuple}}
        # filter is vec wrapped in VIndex/EIndex, apply over each "child"
        sum(c -> collect_entry(idxtype(compfilter)(c)), compfilter.compidx; init=0)
    elseif compfilter isa SymbolicIndex{Int}
        # filter is expliict component, no need to search
        ncomps = compfilter isa VIndex ? nv(nw) : ne(nw)
        compfilter.compidx in 1:ncomps ? collect_component(compfilter) : 0
    else
        # else: run full VIndex/EIndex list against filter
        ismatch(cidx) = match_compfilter(nw, compfilter, cidx)
        count_v = sum(collect_component, Iterators.filter(ismatch, VIndex(1:nv(nw))); init=0)
        count_e = sum(collect_component, Iterators.filter(ismatch, EIndex(1:ne(nw))); init=0)
        count_v + count_e
    end
end
# Collects the symbols of the single component `cidx` which match the varfilter. Goes through states,
# parameters, outputs, inputs and observables, as far as they are switched on.
# Lists are handled like above, one entry after the other. A symbol matched by several entries is
# only taken once.
function _collect_symbols!(nw, indices, types, cidx, varfilter::AbstractVector, switches)
    newindices, newtypes = SymbolicIndex[], Symbol[]
    for entry in varfilter
        _collect_symbols!(nw, newindices, newtypes, cidx, entry, switches)
    end

    repeated = [i for (i, idx) in enumerate(newindices) if idx in view(newindices, 1:i-1)]
    deleteat!(newindices, repeated)
    deleteat!(newtypes, repeated)

    isnothing(indices) || append!(indices, newindices)
    isnothing(types) || append!(types, newtypes)
    length(newindices)
end
function _collect_symbols!(nw, indices, types, cidx, varfilter, switches)
    counter = 0
    comp = getcomp(nw, cidx)
    if switches.s
        for (i, s) in enumerate(sym(comp))
            if match_varfilter(comp, varfilter, s, StateIdx(i))
                !isnothing(indices) && push!(indices, idxtype(cidx)(cidx.compidx, s))
                !isnothing(types) && push!(types, :states)
                counter += 1
            end
        end
    end
    if switches.p
        for (i, s) in enumerate(psym(comp))
            if match_varfilter(comp, varfilter, s, ParamIdx(i))
                !isnothing(indices) && push!(indices, idxtype(cidx)(cidx.compidx, s))
                !isnothing(types) && push!(types, :parameters)
                counter += 1
            end
        end
    end
    if switches.out
        # symmetric edges have the same output name on both ends
        for s in unique(outsym_flat(comp))
            switches.s && s ∈ sym(comp) && continue
            if match_varfilter(comp, varfilter, s)
                !isnothing(indices) && push!(indices, idxtype(cidx)(cidx.compidx, s))
                !isnothing(types) && push!(types, :outputs)
                counter += 1
            end
        end
    end
    # insym slighly unstable for unknown comp, tried with function barrier but didnt help
    if switches.in && hasinsym(comp)
        for s::Symbol in insym_all(comp)
            if match_varfilter(comp, varfilter, s)
                !isnothing(indices) && push!(indices, idxtype(cidx)(cidx.compidx, s))
                !isnothing(types) && push!(types, :inputs)
                counter += 1
            end
        end
    end
    if switches.obs
        for s in obssym(comp)
            if match_varfilter(comp, varfilter, s)
                !isnothing(indices) && push!(indices, idxtype(cidx)(cidx.compidx, s))
                !isnothing(types) && push!(types, :observables)
                counter += 1
            end
        end
    end
    counter
end

match_compfilter(nw, filter::Nothing, idx) = true
# only for lists inside of a pair, all other lists are resolved entry by entry
function match_compfilter(nw, filter::SymbolicIndex{<:Union{AbstractVector, Tuple}}, idx)
    _comptypematch(idx, filter) && any(f -> match_compfilter(nw, f, idx), filter)
end
match_compfilter(nw, filter::AllVertices, idx) = idx isa VIndex
match_compfilter(nw, filter::AllEdges, idx) = idx isa EIndex
match_compfilter(nw, filter::SymbolicIndex{Colon}, idx) = _comptypematch(idx, filter)
match_compfilter(nw, filter::SymbolicIndex{Int}, idx) = _comptypematch(idx, filter) && idx.compidx == filter.compidx
match_compfilter(nw, filter::SymbolicIndex{Symbol}, idx) = _comptypematch(idx, filter) && getcomp(nw, idx).name == filter.compidx
function match_compfilter(nw, filter::SymbolicIndex{<:Union{AbstractString,Regex}}, idx)
    _comptypematch(idx, filter) && occursin(filter.compidx, string(getcomp(nw, idx).name))
end
function match_compfilter(nw, filter::EIndex{<:Pair}, idx)
    _comptypematch(idx, filter) || return false
    src_idx_filter = VIndex(filter.compidx.first)
    dst_idx_filter = VIndex(filter.compidx.second)

    simpleedge = nw.im.edgevec[idx.compidx]
    src_match = match_compfilter(nw, src_idx_filter, VIndex(simpleedge.src))
    dst_match = match_compfilter(nw, dst_idx_filter, VIndex(simpleedge.dst))
    src_match && dst_match
end
match_compfilter(nw, filter, idx) = throw(ArgumentError("$filter is not a valid component filter."))
_comptypematch(idx, filter) = idxtype(idx) == idxtype(filter)

match_varfilter(comp, filter, sym) = match_varfilter(comp, filter, sym, nothing)
match_varfilter(comp, filter, sym, _) = throw(ArgumentError("$filter is not a valid variable filter."))
match_varfilter(comp, filter::Nothing, sym, _) = true
match_varfilter(comp, filter::Symbol, sym, _) = sym == filter
match_varfilter(comp, filter::Union{AbstractString,Regex}, sym, _) = occursin(filter, string(sym))
# matching for ParamIdx/StateIdx
match_varfilter(comp, filter::NumericSubIndex, _, ::Nothing) = false
function match_varfilter(comp, filter::NumericSubIndex, _, idx)
    idxtype(idx) == idxtype(filter) && (filter.idx == Colon() || idx.idx ∈ filter.idx)
end


# shortcuts
"""
    vidxs(nw, cf=:, vf=nothing; kwargs...)

Generate vertex indices for states, parameters, inputs, outputs, and observables.
Equivalent to `generate_indices(nw, VIndex(cf), vf; s=true, p=true, in=true, out=true, obs=true, kwargs...)`.

See also: [`generate_indices`](@ref)
"""
function vidxs(nw, cf=:, vf=nothing; kwargs...)
    generate_indices(nw, VIndex(cf), vf; s=true, p=true, in=true, out=true, obs=true, kwargs...)
end

"""
    eidxs(nw, cf=:, vf=nothing; kwargs...)

Generate edge indices for states, parameters, inputs, outputs, and observables.
Equivalent to `generate_indices(nw, EIndex(cf), vf; s=true, p=true, in=true, out=true, obs=true, kwargs...)`.

See also: [`generate_indices`](@ref)
"""
function eidxs(nw, cf=:, vf=nothing; kwargs...)
    generate_indices(nw, EIndex(cf), vf; s=true, p=true, in=true, out=true, obs=true, kwargs...)
end

"""
    vpidxs(nw, cf=:, vf=nothing; kwargs...)

Generate vertex parameter indices.
Equivalent to `generate_indices(nw, VIndex(cf), vf; s=false, p=true, in=false, out=false, obs=false, kwargs...)`.

See also: [`generate_indices`](@ref)
"""
function vpidxs(nw, cf=:, vf=nothing; kwargs...)
    generate_indices(nw, VIndex(cf), vf; s=false, p=true, in=false, out=false, obs=false, kwargs...)
end

"""
    epidxs(nw, cf=:, vf=nothing; kwargs...)

Generate edge parameter indices.
Equivalent to `generate_indices(nw, EIndex(cf), vf; s=false, p=true, in=false, out=false, obs=false, kwargs...)`.

See also: [`generate_indices`](@ref)
"""
function epidxs(nw, cf=:, vf=nothing; kwargs...)
    generate_indices(nw, EIndex(cf), vf; s=false, p=true, in=false, out=false, obs=false, kwargs...)
end



####
#### Frozen state
####
"""
    FrozenNWState(s::NWState)

Read only snapshot of `s` on which reading observables is cheap.

Reading an observable from an `NWState` might evaluate the whole network. The snapshot
does that once: it copies states, parameters and time of `s` together with the network buffers
filled for them. Every read afterwards only evaluates the observed function of the requested
components.

Supports `getindex` with symbolic indices like `NWState`, including the `.v` and `.e` proxies.
There is no `NWParameter` inside: `s.p` is the proxy filtered down to parameters, so `s.p.v[1, :param]`
and `s.p[idx]` read as usual.
"""
struct FrozenNWState{U,P,T,NW<:Network,B}
    nw::NW
    uflat::U
    pflat::P
    t::T
    "output, aggregation and external input buffer for (uflat, pflat, t)"
    buffers::B
end
function FrozenNWState(s::NWState)
    isnothing(s.p) && throw(ArgumentError("Cannot freeze an NWState without parameters."))
    nw = extract_nw(s)
    u = copy(uflat(s))
    p = copy(pflat(s))
    outbuf, aggbuf, extbuf = get_buffers(nw, u, p, s.t)
    buffers = (copy(outbuf), copy(aggbuf), isnothing(extbuf) ? nothing : copy(extbuf))
    FrozenNWState(nw, u, p, s.t, buffers)
end

Base.broadcastable(s::FrozenNWState) = Ref(s)

# The observed function resolves every kind of index. Building it costs microseconds though,
# so single states and parameters are read directly.
function Base.getindex(s::FrozenNWState, idx::Union{SymbolicIndex, AbstractVector, Tuple})
    if SII.is_variable(s.nw, idx)
        s.uflat[SII.variable_index(s.nw, idx)]
    elseif SII.is_parameter(s.nw, idx)
        s.pflat[SII.parameter_index(s.nw, idx)]
    else
        obsf = SII.observed(s.nw, idx)
        vals = obsf(s.uflat, s.pflat, s.t; buffers=s.buffers)
        idx isa Tuple ? Tuple(vals) : vals
    end
end

function Base.setindex!(::FrozenNWState, val, idx)
    throw(ArgumentError("Cannot change a FrozenNWState, it is a read only snapshot."))
end
function Base.view(::FrozenNWState, idx)
    throw(ArgumentError("Cannot create a view into a FrozenNWState, it is a read only snapshot."))
end
# without this `s[idx] .= val` would silently write into a temporary
Base.dotview(s::FrozenNWState, idxs...) = view(s, idxs...)

####
#### Indexing proxys
####
function Base.getproperty(s::Union{NWParameter, NWState}, sym::Symbol)
    if sym === :v
        return FilteringProxy(s).v
    elseif sym === :e
        return FilteringProxy(s).e
    else
        return getfield(s, sym)
    end
end
# a frozen state holds no NWParameter, `s.p` is the proxy filtered down to parameters
function Base.getproperty(s::FrozenNWState, sym::Symbol)
    if sym === :v
        return FilteringProxy(s).v
    elseif sym === :e
        return FilteringProxy(s).e
    elseif sym === :p
        return FilteringProxy(s).p
    else
        return getfield(s, sym)
    end
end

abstract type IndexingProxy{S} end

"""
    FilteringProxy{S,CF,VF} <: IndexingProxy{S}
    FilteringProxy(s::NWState)
    FilteringProxy(p::NWParameter)
    (s::NWState).v # creates a FilteringProxy

Interactive filtering proxy for exploring and accessing states/parameters in NetworkDynamics objects.

`FilteringProxy` provides a flexible, interactive way to filter and access network variables through
a progressive refinement system. It acts as a "proxy" that changes indexing rules while operating
on the same underlying data, allowing both exploration and modification of network states/parameters.

## Core Concept

The proxy uses a filter refinement approach where each indexing operation either:
- Returns a more refined `FilteringProxy` (if the filter needs more specificity)
- Returns the actual values (if the filter is fully specified)

All filtering operations translate to equivalent [`generate_indices`](@ref) calls under the hood.

## Stage 1: Component Filtering

Access vertices and edges using `.v` and `.e` properties:
```julia
s = NWState(nw)
s.v          # FilteringProxy for all vertices
s.e          # FilteringProxy for all edges
s.v[1]       # Refine to vertex 1
s.v[:gen]    # Refine to vertices named :gen
s.v[r"load"] # Refine to vertices matching pattern
FilteringProxy(s)[[VIndex(1), EIndex(2)]] # filter down to the first vertex and second edge
```

## Stage 2: Variable Filtering
Once the component filter is set, the next indexing operation will refine the variable filter.

```julia
s.v[1][:voltage]          # value of Vertex(1) + variable called :voltage
s.v[:][r"δ"]              # value of all variables containing "δ" of all vertices
s.e[1=>2].s[StateIdx(1)]  # First state of edge from vertex 1 to 2
```

## What an Index Returns
Every index is a filter and may match any number of variables. Lists are resolved entry by entry, so
the result has the order of the list.

```julia
s.v[:, :voltage]     # vector, only of those vertices which have a :voltage
s.v[1, [:b, :a]]     # value of :b, then value of :a
s.v[1, "voltage"]    # a single match is a plain value and not a vector
s.v[1, :voltage]     # component number + single variable: throws if it does not exist
```

The same indices are used for writing states and parameters:
```julia
s.v[1, [:b, :a]] = [1, 2] # one value per match
s.v[:, :voltage] .= 1     # same value for all matches
s.v[1].p .= 0             # all parameters of vertex 1
```

## Variable Type Filtering

Use type switches to select specific variable categories:
```julia
s.v.p        # Parameters only
s.v.s        # States only
s.v.out      # Outputs only
s.v.obs      # Observables only
s.v.in       # Inputs only
s.v.all      # All variable types
s.v(; p=true, s=true) # fine grade filter update using function call syntax
```

## Function Call Syntax

Use function call syntax `proxy(args...)` to refine without collapsing to values:
```julia
proxy = s.v(1)(:voltage)  # Build filter without accessing values
value = proxy[]           # Access value when ready
```
The function call syntax can also be used to refine any other properties.
The properties match the argument names of [`generate_indices`](@ref)
```julia
s.v[1](; p=true)            # equivalent to s.v[1].p
s.v(; compfilter=EIndex(:)) # resets the compfilter and now matches all edges
```

## Utility Methods

- `keys(proxy)` - Get matching symbolic indices via `generate_indices`
- `values(proxy) / proxy[]` - Get actual values for all matching indices

See also: [`generate_indices`](@ref), [`NWState`](@ref), [`NWParameter`](@ref), [`VIndex`](@ref), [`EIndex`](@ref)
"""
struct FilteringProxy{S,CF,VF} <: IndexingProxy{S}
    data::S # the underlying state/parameter object
    compfilter::CF
    varfilter::VF
    states::Bool
    parameters::Bool
    outputs::Bool
    inputs::Bool
    observables::Bool
end

function (f::FilteringProxy)(args...; kwargs...)
    if !isempty(args)
        f = refine_filter(f, args...)
    end
    if !isempty(kwargs)
        f = FilteringProxy(f; kwargs...)
    end
    return f
end
Base.keys(f::FilteringProxy) = generate_indices(f)
Base.values(f::FilteringProxy) = f.data[generate_indices(f)]

# "copy" constructor
function FilteringProxy(
    f::FilteringProxy;
    compfilter=f.compfilter, varfilter=f.varfilter,
    s=f.states, p=f.parameters, out=f.outputs,
    in=f.inputs, obs=f.observables
)
    FilteringProxy(f.data, compfilter, varfilter, s, p, out, in, obs)
end
FilteringProxy(s::NWState) = FilteringProxy(s, nothing, nothing, true, !isnothing(s.p), true, true, true)
FilteringProxy(s::NWParameter) = FilteringProxy(s, nothing, nothing, false, true, false, false, false)
FilteringProxy(s::FrozenNWState) = FilteringProxy(s, nothing, nothing, true, true, true, true, true)
function generate_indices(f::FilteringProxy; kwargs...)
    generate_indices(f.data, f.compfilter, f.varfilter;
        s=f.states,
        p=f.parameters,
        out=f.outputs,
        in=f.inputs,
        obs=f.observables,
        kwargs...)
end
# A numbered component with a single variable name or number has to exist. Everything else is a
# filter, which may match nothing. A single match is returned as a plain index.
function resolve_to_index(f::FilteringProxy)
    idxs = generate_indices(f)
    if is_exact(f)
        isempty(idxs) && throw_no_match(f)
        only(idxs)
    elseif length(idxs) == 1
        only(idxs)
    else
        idxs
    end
end
resolve_to_value(f::FilteringProxy) = f.data[resolve_to_index(f)]

function is_exact(f::FilteringProxy)
    f.compfilter isa SymbolicIndex{Int} && f.varfilter isa Union{Int, CONCRETE_SUBIDX}
end
function throw_no_match(f::FilteringProxy)
    vars = isnothing(f.varfilter) ? "variables" : _explain_varfilter(f.varfilter)
    throw(ArgumentError("No such index! No $vars within $(_explain_compfilter(f.compfilter))."))
end

function is_fully_refined(f::FilteringProxy)
    f.compfilter isa SymbolicIndex && !isnothing(f.varfilter)
end

# acessing the underlying data directly with concrete index
Base.getindex(f::FilteringProxy) = resolve_to_value(f)
function Base.getindex(f::FilteringProxy, idx::SymbolicIndex)
    if !isnothing(idx.subidx)
        getindex(f.data, idx)
    else # if idx.subidx is nothing its just a refinement
        new_filter = refine_filter(f, idx)
        is_fully_refined(new_filter) ? resolve_to_value(new_filter) : new_filter
    end
end
function Base.getindex(f::FilteringProxy, ref)
    new_filter = refine_filter(f, ref)
    is_fully_refined(new_filter) ? resolve_to_value(new_filter) : new_filter
end
Base.getindex(f::FilteringProxy, a, b) = refine_filter(f, a)[b]
# vector valued things
function Base.getindex(f::FilteringProxy, idxs::Union{AbstractVector,Tuple})
    if all(i -> i isa SymbolicIndex && !isnothing(i.subidx), idxs)
        return getindex(f.data, idxs)
    else
        new_filter = refine_filter(f, idxs)
        return is_fully_refined(new_filter) ? resolve_to_value(new_filter) : new_filter
    end
end

function Base.getproperty(f::FilteringProxy, sym::Symbol)
    if sym === :v
        if f.compfilter == nothing
            FilteringProxy(f; compfilter=AllVertices())
        else
            throw(ArgumentError("Cannot apply filter \".v\": already filtering for $(f.compfilter)."))
        end
    elseif sym === :e
        if f.compfilter == nothing
            FilteringProxy(f; compfilter=AllEdges())
        else
            throw(ArgumentError("Cannot apply filter \".e\": already filtering for $(f.compfilter)."))
        end
    elseif sym === :p
        FilteringProxy(f; p=true, s=false, out=false, in=false, obs=false)
    elseif sym === :s
        FilteringProxy(f; p=false, s=true, out=false, in=false, obs=false)
    elseif sym === :out
        FilteringProxy(f; p=false, s=false, out=true, in=false, obs=false)
    elseif sym === :in
        FilteringProxy(f; p=false, s=false, out=false, in=true, obs=false)
    elseif sym === :obs
        FilteringProxy(f; p=false, s=false, out=false, in=false, obs=true)
    elseif sym === :all
        FilteringProxy(f; p=true, s=true, out=true, in=true, obs=true)
    else
        getfield(f, sym)
    end
end

refine_filter(f::FilteringProxy) = f # nothing to refine
refine_filter(f::FilteringProxy, a, b) = refine_filter(refine_filter(f, a), b)

function refine_filter(f::FilteringProxy{<:Any, <:AllVertices}, idxs::Union{AbstractVector,Tuple})
    return FilteringProxy(f, compfilter=VIndex(idxs))
end
function refine_filter(f::FilteringProxy{<:Any, <:AllEdges}, idxs::Union{AbstractVector,Tuple})
    return FilteringProxy(f, compfilter=EIndex(idxs))
end
function refine_filter(f::FilteringProxy{<:Any, <:Nothing}, idxs::Union{AbstractVector,Tuple})
    if all(i -> i isa SymbolicIndex && isnothing(i.subidx), idxs)
        # all are just component refinements
        return FilteringProxy(f; compfilter=idxs)
    else
        throw(ArgumentError("Don't know how to handle filter refinment $idxs in this contex (compfilter $(f.compfilter), varfilter $(f.varfilter))."))
    end
end
function refine_filter(f::FilteringProxy{<:Any, <:SymbolicIndex}, idxs::Union{AbstractVector,Tuple})
    if all(i -> i isa SymbolicIndex && isnothing(i.subidx), idxs)
        # all are just component refinements
        return FilteringProxy(f; compfilter=idxs)
    else
        return FilteringProxy(f, varfilter=idxs)
    end
end

####
#### refinement by SymbolicIndex(something, nothing) is allways compfilter update
#### refinement by SymolicIndex(something, something) is allways comp + varfilter update
####
function refine_filter(f::FilteringProxy{<:Any}, s::SymbolicIndex{<:Any, <:Any})
    isnothing(s.compidx) && error("Index $s has component nothing, which is not a valid refinement")
    if isnothing(s.subidx)
        FilteringProxy(f; compfilter=s)
    else
        FilteringProxy(f; compfilter=idxtype(s)(s.compidx), varfilter=s.subidx)
    end
end
####
#### if unspecific compfilter is set (i.e. AllVertices/AllEdges by .v .e property)
#### we refine the comfilter by that type
####
function refine_filter(f::FilteringProxy{<:Any, AllVertices}, idx::Union{Colon,Int,Symbol,Pair,String,Regex})
    FilteringProxy(f; compfilter=VIndex(idx))
end
function refine_filter(f::FilteringProxy{<:Any, AllEdges}, idx::Union{Colon,Int,Symbol,Pair,String,Regex})
    FilteringProxy(f; compfilter=EIndex(idx))
end
####
#### From a specific compfilter we can only refine the varfilter
####
function refine_filter(f::FilteringProxy{<:Any, <:SymbolicIndex}, varfilter)
    if varfilter isa Union{StateIdx, ParamIdx, Symbol, String, Regex,
                           Colon, Int, AbstractVector{Int}, NTuple{<:Any,<:Int}}
        FilteringProxy(f; varfilter=varfilter)
    else
        msg = "Index $varfilter is not a valid variable refinement on $(f.compfilter)."
        throw(ArgumentError(msg))
    end
end

function Base.setindex!(f::FilteringProxy, val, idx...)
    refined_f = refine_filter(f, idx...)
    allindices = resolve_to_index(refined_f)
    allindices isa AbstractVector && isempty(allindices) && throw_no_match(refined_f)
    if allindices isa SymbolicIndex && !is_exact(refined_f) && val isa Union{AbstractArray, Tuple}
        # a filter with a single match also takes a collection with a single value
        allindices = [allindices]
    end
    f.data[allindices] = val
end

#### enable broadcasted setindex
#### https://discourse.julialang.org/t/broadcasting-setindex-is-a-noobtrap/94700
function Base.dotview(f::FilteringProxy, idxs...)
    refined_f = refine_filter(f, idxs...)
    allindices = resolve_to_index(refined_f)
    view(f.data, allindices)
end

# methods below are used to allow for s.v[1].p .= 1.0 style broadcasting
# which his not covered by "dotview" becaus it is a full proxy object
Base.size(f::FilteringProxy) = (generate_indices(f; just_count=true),)
Base.ndims(::Type{<:FilteringProxy}) = 1
Base.broadcastable(f::FilteringProxy) = values(f)
function Base.copyto!(f::FilteringProxy, bc::Broadcast.Broadcasted{<:Base.Broadcast.DefaultArrayStyle})
    allindices = resolve_to_index(f)
    if allindices isa SymbolicIndex
        allindices = [allindices] # the proxy is a vector, also with a single match
    end
    v = view(f.data, allindices)
    Base.copyto!(v, bc)
    return f
end



"""
    extract_nw(thing)

Try to extract the `Network` object from thing.

Thing can be many things, e.g. `ODEProblem`, `ODESolution`, `Integrator`, `NWState`, `NWParameter`, ...
"""
function extract_nw(inpr)
    sc = SII.symbolic_container(inpr)
    if sc === inpr
       throw(ArgumentError("Cannot extract Network from $(typeof(sc))"))
    end
    extract_nw(sc)
end
extract_nw(nw::Network) = nw
extract_nw(sol::SciMLBase.AbstractSolution) = extract_nw(sol.prob)
extract_nw(prob::SciMLBase.ODEProblem) = extract_nw(prob.f)
extract_nw(f::SciMLBase.ODEFunction) = extract_nw(f.sys)
extract_nw(int::SciMLBase.DEIntegrator) = extract_nw(int.f)
extract_nw(s::NWState) = s.nw
extract_nw(p::NWParameter) = p.nw
extract_nw(s::FrozenNWState) = s.nw
extract_nw(p::IndexingProxy) = extract_nw(p.data)
function extract_nw(::Nothing)
    throw(ArgumentError("Needs system context to generate matching indices. Pass Network, sol, prob, ..."))
end

####
#### Observable Expressions
####
struct ObservableExpression{VT,F,Ex,N}
    inputs::Vector{VT}
    f::F
    ex::Ex
    name::N
end
function Base.show(io::IO, mime::MIME"text/plain", obsex::ObservableExpression)
    print(io, "ObservableExpression(")
    isnothing(obsex.name) || print(io, obsex.name, " = ")
    show(io, mime, obsex.ex)
    print(io, ")")
end

"""
    @obsex([name =] expression)

Define observable expressions, which are simple combinations of known
states/parameters/observables. `@obsex(...)` returns an `ObservableExpression`
which can be used as an symbolic index. This is mainly intended for quick
plotting or export of common "derived" variables, such as the argument of a
2-component complex state. For example:

    sol(t; idxs=@obsex(arg = atan(VIndex(1,:u_i), VIndex(1,:u_r))))
    sol(t; idxs=@obsex(δrel = VIndex(1,:δ) - VIndex(2,:δ)))

"""
macro obsex(ex)
    generate_observable_expression(ex)
end

function generate_observable_expression(::Any)
    error("@obsex can only be used when Symbolics.jl is loaded.")
end

# define function stub to overload in SymbolicsExt
function collect_symbol! end

function SII.is_observed(nw::Network, obsex::ObservableExpression)
    true
end

SII.symbolic_type(::Type{<:ObservableExpression}) = SII.ScalarSymbolic()
SII.hasname(::ObservableExpression) = true
function SII.getname(obsex::ObservableExpression)
    if obsex.name isa Symbol
        return obsex.name
    else
        io = IOBuffer()
        show(io, MIME"text/plain"(), obsex.ex)
        str = String(take!(io))
        return Symbol(replace(str, " "=>""))
    end
end

function SII.observed(nw::Network, obsex::ObservableExpression)
    inputf = SII.observed(nw, obsex.inputs)
    (u, p, t; kwargs...) -> begin
        input = inputf(u, p, t; kwargs...)
        obsex.f(input)
    end
end
function SII.observed(nw::Network, obsexs::AbstractVector{<:ObservableExpression})
    inputfs = map(obsex -> SII.observed(nw, obsex.inputs), obsexs)
    (u, p, t; kwargs...) -> begin
        map(obsexs, inputfs) do obsex, inputf
            input = inputf(u, p, t; kwargs...)
            obsex.f(input)
        end
    end
end

Base.getindex(s::NWState, idx::ObservableExpression) = SII.getu(s, idx)(s)
Base.getindex(s::NWParameter, idx::ObservableExpression) = SII.getp(s, idx)(s)
function Base.getindex(s::FrozenNWState, idx::ObservableExpression)
    obsf = SII.observed(s.nw, idx)
    obsf(s.uflat, s.pflat, s.t; buffers=s.buffers)
end

# using getindex to access component models
function Base.getindex(nw::Network, i::EIndex{<:CONCRETE_COMPIDX, Nothing})
    return getcomp(nw, i)
end
function Base.getindex(nw::Network, i::VIndex{<:Union{Symbol,Int}, Nothing})
    return getcomp(nw, i)
end
function Base.getindex(nw::Network, i::EIndex{Colon, Nothing})
    return copy(nw.im.edgem)
end
function Base.getindex(nw::Network, i::VIndex{Colon, Nothing})
    return copy(nw.im.vertexm)
end
function Base.getindex(nw::Network, collection::Union{AbstractArray,Tuple})
    getindex.(Ref(nw), collection)
end

# shallow copy of NWState/NWParameter
Base.copy(nws::NWState) = NWState(nws.nw, copy(nws.uflat), copy(nws.p), nws.t)
Base.copy(nwp::NWParameter) = NWParameter(nwp.nw, copy(nwp.pflat))
