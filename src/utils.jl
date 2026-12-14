struct BatchStride{T}
    first::Int
    strides::T # either StaticInt, Tuple or NamedTuple of StaticInt
end
stridesT(::BatchStride{T}) where {T} = T
function BatchStride(first::Int, strides::Union{Tuple,NamedTuple})
    strides = map(Static.static, strides)
    BatchStride{typeof(strides)}(first, strides)
end
BatchStride(first::Int, stride::Int) = BatchStride(first, Static.static(stride))

# get full stride length (all substrides)
_fullstride(bs::BatchStride) = sum(bs.strides)

# full range for N elements with this stride
@inline function _fullrange(bs::BatchStride, N)
    (bs.first):(bs.first+N*_fullstride(bs)-1)
end

# range of i-th element
@inline function _range(bs::BatchStride{<:StaticInt}, i)
    start = bs.first + (i - 1) * _fullstride(bs)
    start:start+_fullstride(bs)-1
end
# subrange j of i-th element
@inline function _range(bs::BatchStride{<:Union{Tuple, NamedTuple}}, i, j)
    start = bs.first + (i - 1) * _fullstride(bs) + _sum_upto_dim(bs.strides, j)
    start:start+bs.strides[j]-1
end
@inline _sum_upto_dim(t::Tuple, idx, init=0) = sum(t[1:idx-1], init=0)
@inline _sum_upto_dim(t::NamedTuple, idx::Int) = _sum_upto_dim(values(t), idx)
@inline function _sum_upto_dim(t::NamedTuple, name::Symbol)
    idx = findfirst(isequal(name), keys(t))
    _sum_upto_dim(values(t), idx)
end

flatrange(r::AbstractRange) = r
function flatrange(rs::@NamedTuple{src::UnitRange{Int}, dst::UnitRange{Int}})
    @assert last(rs.src) + step(rs.src) == first(rs.dst)
    @assert step(rs.src) == step(rs.dst)
    UnitRange(first(rs.src), last(rs.dst))
end

subscript(N) = String(_subscript.(reverse(digits(N))))
_subscript(i) = Char(0x02080 + i)

# Trailing `args` are forwarded to `f` instead of being captured by it. Callers that
# differentiate through `f` need this: a closure capturing constant and active data
# together is opaque to Enzyme's activity analysis, while arguments are tracked one
# by one. Pass no args to get the plain `f(element)` form.
@inline function unrolled_foreach(f::F1, filter::F2, t::Tuple, args::Vararg{Any,K}) where {F1,F2,K}
    filter(first(t)) && f(first(t), args...)
    @inline unrolled_foreach(f, filter, Base.tail(t), args...)
end
@inline unrolled_foreach(f::F1, filter::F2, t::Tuple{}, args::Vararg{Any,K}) where {F1,F2,K} = nothing
# Abstract Vector, no unrolling. The element type is unknown here, so calling `f` is a
# dynamic dispatch and every argument has to be a heap object. `args` therefore travels
# as one `Ref` built before the loop: splatting it into the call instead would box the
# non-pointer parts (`t`, the buffer tuple) once per element.
@inline function unrolled_foreach(f::F1, filter::F2, t::AbstractVector, args::Vararg{Any,K}) where {F1,F2,K}
    boxed = Ref(args)
    for el in t
        filter(el) && _apply_boxed(f, el, boxed) # function barrier for unknown batch type
    end
    nothing
end
@noinline function _apply_boxed(f::F, el, boxed::Base.RefValue) where {F}
    f(el, boxed[]...)
    nothing
end
# no filter
@inline unrolled_foreach(f, t) = unrolled_foreach(f, nofilt, t)

@inline function unrolled_map(f::F, t::Tuple) where {F}
    (f(first(t)), unrolled_map(f, Base.tail(t))...)
end
@inline unrolled_map(f::F, t::Tuple{}) where {F} = ()

nofilt(_) = true

####
#### Determine output cachetype
####

"""
    cachetype(args...) -> Type

Determine the element type to use for an output cache buffer, given one or more
inputs (states, parameters, time, etc.). `Nothing` and `SciMLBase.NullParameters`
are ignored; all other arguments contribute their element type and the results are
promoted together with `promote_type`.
"""
cachetype(n::Number) = eltype(n)
cachetype(v::AbstractArray{T}) where T = T
cachetype(u::UniformScaling) = eltype(u)
cachetype(::Nothing) = Nothing
cachetype(::SciMLBase.NullParameters) = Nothing
function cachetype(args...)
    _reduce_cachetype(Nothing, args)
end

@inline function _reduce_cachetype(c::Type, types::Tuple)
    cnew = _lpromote_cachetype(c, Base.first(types))
    _reduce_cachetype(cnew, Base.tail(types))
end
@inline _reduce_cachetype(c::Type, ::Tuple{}) = c
# left promote of cachetype, skips Nothing and NullParameters
@inline _lpromote_cachetype(a::Type, ::Nothing) = a
@inline _lpromote_cachetype(a::Type, ::SciMLBase.NullParameters) = a
@inline _lpromote_cachetype(::Type{Nothing}, b) = cachetype(b)
# tie-breaking: both sides are "empty" → stay Nothing
@inline _lpromote_cachetype(::Type{Nothing}, ::Nothing) = Nothing
@inline _lpromote_cachetype(::Type{Nothing}, ::SciMLBase.NullParameters) = Nothing
@inline _lpromote_cachetype(a::Type, b) = promote_type(a, cachetype(b))

"""
    unique_mappings([f=identity], from, to)

Given two vectors `from` and `to`, find all keys in `from` which exist only once.
For those unique keys, return a dict maping `from_unique => f(to)`
"""
unique_mappings(from, to) = unique_mappings(identity, from, to)
function unique_mappings(f, from, to)
    counts = Dict{eltype(from),Int}()
    for k in from
        counts[k] = get(counts, k, 0) + 1
    end
    unique = Dict{eltype(from),eltype(to)}()
    for (k, v) in zip(from, to)
        if get(counts, k, 0) == 1
            unique[k] = f(v)
        end
    end
    unique
end


"""
    hash_fields(obj::T, h)

This is @generated helper function which unrolls all fields of a struct `obj` and
recursively hashes them.
"""
@generated function hash_fields(obj::T, h::UInt) where {T}
    fields = fieldnames(obj)
    subhashes = Expr(:block, (:(h = hash(obj.$field, h)) for field in fields)...)

    quote
        h = hash(T, h)
        $subhashes
        h
    end
end

"""
    equal_fields(a::T, b::T) where {T}

Thise @generated helper function unrolls all fields of two structs `a` and `b` and
compares them.
"""
@generated function equal_fields(a::T, b::T) where {T}
    fields = fieldnames(T)
    subequals = Expr(:block, (:(a.$field == b.$field || return false) for field in fields)...)

    quote
        $subequals
        return true
    end
end

function rand_inputs_fg(rng, cf)
    @argcheck hasindim(cf) "ComponentModel has no specified input dimensions/syms"
    du = [NaN for _ in 1:dim(cf)]
    u = rand(rng, dim(cf))
    p = rand(rng, pdim(cf))
    ins = Tuple(rand(rng, l) for l in values(indim(cf)))
    if has_external_input(cf)
        ext = rand(rng, extdim(cf))
        ins = (ins..., ext)
    end
    outs = Tuple([NaN for _ in 1:l] for l in values(outdim(cf)))
    t = NaN
    (outs, du, u, ins, p, t) # fg extrancs outs and ints internally!
end
rand_inputs_fg(cf) = rand_inputs_fg(Random.default_rng(), cf)

function rand_inputs_obsf(rng, cf)
    (_, u, p, ins, p, t) = rand_inputs_fg(rng, cf)
    N = length(cf.obssym)
    outs = [NaN for _ in 1:N]
    (outs, u, ins..., p, t)
end
rand_inputs_obsf(cf) = rand_inputs_obsf(Random.default_rng(), cf)


# abstract symbolic index types
abstract type SymbolicIndex{C,S} end

flatten_sym(v::NamedTuple) = reduce(vcat, values(v))
flatten_sym(v::AbstractVector{Symbol}) = v
flatten_sym(v::AbstractVector) = Symbol.(v)

"""
    find_identical(v::Vector;; equality)

Find identical elements in a vector `v` using the `equality` function.
Returns a vector of vectors where each vector contains the indices of identical elements.
"""
function find_identical(v::Vector{T}; equality=isequal) where {T}
    indices = eachindex(v)
    idxs_per_type = Vector{Int}[]
    unique_comp = T[]
    for i in eachindex(v)
        found = false
        for j in eachindex(unique_comp)
            if equality(v[i], unique_comp[j])
                found = true
                push!(idxs_per_type[j], indices[i])
                break
            end
        end
        if !found
            push!(unique_comp, v[i])
            push!(idxs_per_type, [indices[i]])
        end
    end
    @assert length(unique_comp) == length(idxs_per_type)
    return idxs_per_type
end

####
#### SymbolicView helper type
####
"""
    SymbolicView{N,VT} <: AbstractVector{VT}

Is a (smallish) fixed size vector type with named dimensions.
Its main purpose is to allow named access to variables in
[`ComponentCondition`](@ref) and [`ComponentAffect`](@ref) functions.

I.e. when the `ComponentAffect` declares `sym=[:x, :y]`, you can
access `u[:x]` and `u[:y]` inside the affect function.
"""
struct SymbolicView{N,VT} <: AbstractVector{VT}
    v::VT
    syms::NTuple{N,Symbol}
    allow_int_indexing::Bool
end

struct IllegalIntIndexingError <: Exception end

SymbolicView(v, syms) = SymbolicView(v, syms, true)
SymbolicView(v, syms::Vector, allow) = SymbolicView(v, Tuple(syms), allow)
Base.IteratorSize(::Type{SymbolicView}) = IteratorSize(x.v)
Base.IteratorEltype(::Type{SymbolicView}) = IteratorEltype(x.v)
Base.eltype(::Type{SymbolicView}) = eltype(x.v)
Base.size(x::SymbolicView) = size(x.v)
Base.firstindex(x::SymbolicView) = firstindex(x.v)
Base.lastindex(x::SymbolicView) = lastindex(x.v)
Base.iterate(x::SymbolicView) = iterate(x.v)
Base.iterate(x::SymbolicView, state) = iterate(x.v, state)
Base.length(x::SymbolicView{N}) where {N} = N
Base.IndexStyle(::Type{SymbolicView}) = IndexLinear()
Base.getindex(x::SymbolicView, index) = x.v[_sym_to_int(x, index)]
Base.setindex!(x::SymbolicView, value, index) = x.v[_sym_to_int(x, index)] = value
function _sym_to_int(x::SymbolicView, sym::Symbol)
    idx = findfirst(isequal(sym), x.syms)
    isnothing(idx) && throw(ArgumentError("SymbolError: try to access SymbolicView($(x.syms)) with symbol $sym"))
    idx
end
function _sym_to_int(x::SymbolicView, idx::Int)
    x.allow_int_indexing || throw(IllegalIntIndexingError())
    idx
end
_sym_to_int(x::SymbolicView, idx::Union{Tuple,AbstractVector}) = _sym_to_int.(Ref(x), idx)
function _sym_to_int(x::SymbolicView, idx)
    throw(ArgumentError("Invalid index $idx for SymbolicView($(x.syms))"))
end

"""
    WriteThrough(buf, u, p, uidx, pidx, syms, changed)

Backing vector for the `u` of a callback affect. Reads come from the snapshot `buf`, a write to
slot `i` additionally lands in `u[uidx[i]]` or `p[pidx[i]]`. Slots with neither (observed, inputs,
outputs) are read only. `changed` is a two-element flag vector recording whether a state or a
parameter was written; it is preallocated by the caller so the view itself stays immutable.
"""
struct WriteThrough{T,B,U,P,I,N} <: AbstractVector{T}
    buf::B
    u::U
    p::P
    uidx::I
    pidx::I
    syms::NTuple{N,Symbol}
    changed::Vector{Bool}
end
function WriteThrough(buf, u, p, uidx, pidx, syms::NTuple{N,Symbol}, changed) where {N}
    WriteThrough{eltype(buf),typeof(buf),typeof(u),typeof(p),typeof(uidx),N}(
        buf, u, p, uidx, pidx, syms, changed)
end
uchanged(w::WriteThrough) = w.changed[1]
pchanged(w::WriteThrough) = w.changed[2]
Base.size(w::WriteThrough) = size(w.buf)
Base.IndexStyle(::Type{<:WriteThrough}) = IndexLinear()
Base.getindex(w::WriteThrough, i::Int) = w.buf[i]
function Base.setindex!(w::WriteThrough, val, i::Int)
    ui = w.uidx[i]
    pj = w.pidx[i]
    if ui > 0
        w.changed[1] |= w.buf[i] != val
        w.u[ui] = val
    elseif pj > 0
        w.changed[2] |= w.buf[i] != val
        w.p[pj] = val
    else
        throw(ArgumentError("Cannot set $(w.syms[i]) in affect: only states and parameters are \
            writable, inputs, outputs and observed are read only."))
    end
    w.buf[i] = val
end

# temp variable to splice docstring into ArgumentError in MTK Ext
const implicit_output_docstring = """
This is a helper function to define MTK models with **fully implicit outputs**.
It is sort of a barrier for `Symbolics` to not descend into the equation. When added to
an equation, it does nothing (defined as 0), but it tricks MTK/Symbolics into believing the
equation depends on `x`. This can be necessary to define a model with fully implicit outputs.

    @component function ImplicitForcing(; name)
        vars = @variables begin
            u(t), [description = "Input Variable", input=true]
            y(t), [description = "fully implicit output", output=true]
        end
        eqs = [
            # 0 ~ u  # WRONG!
            0 ~ u + implicit_output(y) # CORRECT!
        ]
        System(eqs, t, vars, []; name)
    end
    VertexModel(ImplicitForcing(name=:implicit), [:u], [:y])
"""
"""
    implicit_output(x) = 0
    Symbolics.@register_symbolic implicit_output(x)

$implicit_output_docstring

For more information see the NetworkDynamics docs on [fully implicit outputs](@ref Fully-Implicit-Outputs).
"""
implicit_output(x) = 0


"""
    NetworkDynamics.pretty_f(v::VertexModel)

For debugging vertex models based off MTK, this function pretty prints the
underlying generated function `f(du, u, in, p, t)` in a more readable way.
"""
function pretty_f(v)
    contains(repr(typeof(v.f)), "RuntimeGeneratedFunction") || throw(ArgumentError("pretty_mtk_function only works for MTK based functions"))
    rgf = v.f

    renamings = Dict(
        :ˍ₋out => :du,
        :ˍ₋arg1 => :u,
        :ˍ₋arg2 => :in,
        :ˍ₋arg3 => :p,
        :ˍ₋arg4 => :t,
    )

    body = Base.remove_linenums!(rgf.body)
    # some line number nodes are still there, lets remove them
    body = postwalk(x -> x isa LineNumberNode ? nothing : x, body)

    allinbound = body.head == :macrocall && body.args[1] == Symbol("@inbounds")

    inboundpass = if allinbound
        postwalk(body) do x
            if @capture(x, @inbounds xs_)
                xs
            else
                x
            end
        end
    else
        body
    end

    # expand infix symbols
    infix = [+, *, ^, /, <, >, ≤, ≥]
    expand_infix = postwalk(inboundpass) do x
        if x ∈ infix
            Symbol(x)
        else
            x
        end
    end

    regex = r"^(.*)\(t\)$"
    diffregex = r"^Differential\(t\)\((.*)\(t\)\)$"
    renamed = postwalk(expand_infix) do x
        if x isa Symbol && haskey(renamings, x)
            renamings[x]
        elseif x isa Symbol && contains(string(x), regex)
            m = match(regex, string(x))
            Symbol(m.captures[1])
        elseif x isa Symbol && contains(string(x), diffregex)
            m = match(diffregex, string(x))
            Symbol("∂ₜ" * m.captures[1])
        else
            x
        end
    end

    improve_juxtaposition = postwalk(renamed) do x
        if @capture(x, -1a_)
            :(- $a)
        else
            x
        end
    end

    # now we want to expand our p names
    # p1, p2, ... = p
    uassigment = Expr(:(=), Expr(:tuple, sym(v)...), :u)
    inassigment = Expr(:(=), Expr(:tuple, insym(v)...), :in)
    passigment = Expr(:(=), Expr(:tuple, psym(v)...), :p)
    pushfirst!(improve_juxtaposition.args, uassigment)
    pushfirst!(improve_juxtaposition.args, inassigment)
    pushfirst!(improve_juxtaposition.args, passigment)
    resolved_uip = postwalk(improve_juxtaposition) do x
        if @capture(x, p[i_])
            psym(v)[i]
        elseif @capture(x, in[i_])
            insym(v)[i]
        elseif @capture(x, u[i_])
            sym(v)[i]
        else
            x
        end
    end

    functionex = quote
        function $(Symbol("vmodel_"*string(v.name)))(du, u, in, p, t)
            $(resolved_uip)
        end
    end
    Base.remove_linenums!(functionex)

    #no lets get rid of empty blocsk
    noblocks = postwalk(functionex) do x
        if x isa Expr && x.head == :block && length(x.args) == 1
            x.args[1]
        else
            x
        end
    end

    pretty = sprint(show, MIME"text/plain"(), noblocks)
    noquote = replace(pretty, r"^:\(" => "")
    noend = replace(noquote, r"\)$" => "")
    noindent = replace(noend, r"^  "m => "")

    if allinbound
        noindent = "@inbounds " * noindent
    end

    print(noindent)
end

# metadata utilities for MTK extensions
"""
    ComponentPostprocessing

Custom MTK metadata type, you can add it to register a postprocessing function `f` for your model

    function my_postproc(cm::Union{VertexModel, EdgeModel}, namespace)
        # alter the cm as needed, for example add callbacks
    end
    @component function MyModel(; name)
        ...
        sys = System(eqs, t, vars, params; name)
        setmetadata(sys, ComponentPostprocessing, my_postproc)
    end

The postprocessing function will be called at the end of the `VertexModel`/`EdgeModel` construction
after the model compilation.
You can use it to add custom callbacks or init functions/metadata to the generated component.
The function gets both the component model to *modify* and the namespace (as string) of the model.
"""
struct ComponentPostprocessing end

# Runs the `ComponentPostprocessing` functions of the system a component was built from. The MTK
# constructors call it; the method lives in the MTK extension.
function apply_component_postprocessing! end

# is defined here to allow for adaption in CUDAExt
"""
    MultipleOutputWrapper{FF, N, G}

Wrapper type to wrap a g-output function which works on a single output, a stacked
vector of all outputs.

Used by MTK generated component functions. In the coreloop the outputs are back-to-back views
into the same vector, and the stacked vector is a single view over them. Outputs of other types
(e.g. separate vectors) are stacked as an `ArrayPartition`.
"""
struct MultipleOutputWrapper{FF, N, G} <: Function
    g::G
end
hasfftype(::MultipleOutputWrapper) = true
fftype(::MultipleOutputWrapper{FF}) where {FF} = FF

@inline function (g::MultipleOutputWrapper{FF, 1})(out, args...) where {FF}
    g.g(out, args...)
    nothing
end
@inline function (g::MultipleOutputWrapper{FF, N})(args::Vararg{Any, M}) where {FF, N, M}
    _outs = ntuple(i -> args[i], Val(N))
    _args = ntuple(i -> args[N + i], Val(M - N))
    g.g(_stacked_outputs(_outs), _args...)
    nothing
end

# The return type depends only on the type of `outs`, so the call above stays type stable.
@inline function _stacked_outputs(outs::Tuple{S,Vararg{S}}) where {S<:SubArray{<:Any,1,<:Any,Tuple{UnitRange{Int}},true}}
    p = parent(first(outs))
    r = only(parentindices(first(outs)))
    for k in 2:length(outs)
        rk = only(parentindices(outs[k]))
        if parent(outs[k]) !== p || first(rk) != last(r) + 1
            throw(ArgumentError("MultipleOutputWrapper: output views must be back-to-back slices of the same vector"))
        end
        r = first(r):last(rk)
    end
    view(p, r)
end
_stacked_outputs(outs) = RecursiveArrayTools.ArrayPartition(outs)


struct RHSDifferentialsError <: Exception
    diffs::Vector{String}
end
function Base.showerror(io::IO, e::RHSDifferentialsError)
    println(io, "RHSDifferentialsError: The RHS of the reduced system contains derivatives for the following symbols:")
    for d in e.diffs
        println(io, " - ", d)
    end
    print(io, "This may hint at a higher order DAE. If you build the component with `mtkcompile=true` consider \
               passing `assume_io_coupling=true` to the component constructor! If not, pass `verbose=true` \
               to see where simplification fails.")
end

# needs to be defined befor coreloop
# rest in post utils
function LOOPOBACK_G end

# cache stubs
function set_mtk_cache! end
function wipe_mtk_cache! end
function with_mtk_cache end
function mtk_cache_stats end
function mtk_cache_mode end

"""
    NetworkDynamics.structural_hash(sys::System, h::UInt=zero(UInt))

Hash of everything in the MTK system `sys` that the component build depends on, mixed into
`h`. Two systems with the same hash build to the same component. They may still differ in
default values, guesses and the name of `sys` itself, none of which is hashed.

Not part of the public API.
"""
function structural_hash end

# Replaced as a whole on every change, so lookups can read it without the lock.
const CACHE_CONTEXTS = Ref(Pair{Symbol,Any}[])
const CACHE_CONTEXTS_LOCK = ReentrantLock()

"""
    NetworkDynamics.register_cache_context!(name::Symbol, f)
    NetworkDynamics.register_cache_context!(name::Symbol, nothing)

Make global state part of the key of the component cache. The cache calls `f()` for every
lookup and hashes the result into the key, so a cached component built under one value is not
reused under another.

Use it for package-wide settings that change how models are built, like a global per-unit
base or a switch between two realizations of a block, which component bodies read instead of
taking them as keyword arguments. A package typically registers its settings in `__init__`.
Registering again under the same `name` replaces `f`, `nothing` removes it. Every change
empties the cache.

`f` must be cheap, and its result must hash by value.

```julia
const MY_BASE = Ref(100.0)
function __init__()
    NetworkDynamics.register_cache_context!(:MyPackage_base, () -> MY_BASE[])
end
```
"""
function register_cache_context!(name::Symbol, f)
    @lock CACHE_CONTEXTS_LOCK begin
        contexts = filter(c -> first(c) !== name, CACHE_CONTEXTS[])
        isnothing(f) || push!(contexts, name => f)
        CACHE_CONTEXTS[] = contexts
    end
    # no methods means the MTK extension isn't loaded, so there is no cache to empty
    hasmethod(wipe_mtk_cache!, Tuple{}) && wipe_mtk_cache!()
    nothing
end

function context_hash(h::UInt)
    for (name, f) in CACHE_CONTEXTS[]
        v = f()
        h = hash(v, hash(typeof(v), hash(name, h)))
    end
    h
end

"""
    set_mtk_defaults(sys::System, pairs) -> System

Set default values for variables and parameters in a ModelingToolkit `System`.

This function is intended for use inside `@component` definitions to forward
keyword arguments (`defaults...`) to the underlying `System`. Variable and parameter
names are resolved symbolically, including namespaced names for subsystem variables
(e.g. `sub₊x`).

Values are routed exactly like MTK routes `default` metadata at `System` construction, so
that forwarded keywords behave like values written directly onto the declaration:

  * a **numeric** value becomes an ordinary default (initial condition), while
  * a **symbolic** value becomes a parameter *binding* — `set_mtk_defaults(sys, (; K = K_e))`
    is equivalent to declaring `@parameters K = K_e` inside `sys`. `mtkcompile` resolves
    bindings into observed equations: the bound parameter is demoted to an observable and
    the "true" parameter is the one it is bound to.

The function is **non-mutating** (a `System`'s bindings are immutable), so the result must
be rebound:

    sys = set_mtk_defaults(sys, defaults)

A value with DynamicQuantities units is converted to the `unit` of its symbol and stripped,
like `@mtkmodel` does for its keyword arguments.

Does nothing if `pairs` is empty. A value of `nothing` removes the default, as in
`@variables x(t)=nothing`, but only for the system's own variables. Throws an `ArgumentError` if
a name cannot be resolved in the system.

Requires the `ModelingToolkit` extension to be loaded.

# Example
```julia
@component function mymodel(; name, defaults...)
    vars = @variables z(t)
    pars = @parameters K
    @named sub = SubModel(K_sub = K)   # binding: `sub₊K_sub` becomes an observable
    eqs = [z ~ sub.x]
    sys = System(eqs, t, vars, pars; name, systems=[sub])
    set_mtk_defaults(sys, defaults)
end
@named m = mymodel(; z=1.0, sub₊x=2.0)
```

See also: [`set_initf`](@ref), which follows the same non-mutating convention.
"""
function set_mtk_defaults end

# Turns a value with units into a plain number in the unit of `sym`. The DynamicQuantities
# extension implements it for quantities, everything else passes through.
strip_default_unit(sym, value) = value

"""
    @cached_component function Model(; name, structural_args...)
        @structural ...   # optional
        ...
        return sys
    end

Define a component constructor whose systems are cached, an opt-in feature controlled by
[`NetworkDynamics.set_mtk_cache!`](@ref). With the cache on, the first call with a given
set of structural arguments builds the system and caches it. Every later call with the same
structural arguments reuses it, only renaming it and applying its own defaults. Constructors
that are expensive to build, for example because they call `simplify`, become cheap to call
many times.

The constructor takes one extra keyword argument, `cache`, which defaults to the global mode.
It overrides the mode for a single call: `cache=:off` builds from scratch, and `cache=:check`
builds from scratch and compares with the cached system. It doesn't reach cached components
called inside the body.

```julia
@cached_component function Lag(; name, T=1.0)
    @structural iszero(T)
    @variables u(t) y(t)
    if iszero(T)
        System([y ~ u], t; name)
    else
        @parameters T = T
        System([Dt(y) ~ (u - y) / T], t; name)
    end
end

NetworkDynamics.set_mtk_cache!(:on)
Lag(; name=:lag1, T=0.5, y=1.0)  # builds the system
Lag(; name=:lag2, T=0.2)         # reused, with T = 0.2
```

# Structural arguments and defaults

The keyword arguments in the signature are the structural arguments. Every distinct value
(including its type, so `1` and `1.0` differ) gets its own cached system.

The constructor created by `@cached_component` also takes arbitrary additional keyword
arguments. Those are applied to the system as defaults using [`set_mtk_defaults`](@ref), so
defaults of subsystems use their namespaced name, like `machine₊M=2`. They cannot structurally
influence the system.

Sometimes a structural argument is also a default, for example the `T` in the lag above.
Whenever a structural argument matches the name of a symbol of the system, it is applied after
the body, as all other defaults are. Unlike the other defaults, one that names no symbol of the
built system is dropped silently instead of raising an error.

# Projecting with `@structural`

Often only part of an argument's value is structural. For the lag above, only "is `T` zero"
changes the system. The optional `@structural` line, the first in the body, says that: an
argument used in a `@structural` expression enters the cache key only through that
expression. A bare name, like `@structural pss`, keys on the full value, which is the same as
leaving it out.

The `@structural` line is a promise that the system's structure depends on nothing else
about these arguments. If a projected argument names a symbol, its value still arrives through
the rule above. Any other use of a projected value, like `K = 1/T` or passing `T` on to a
subsystem, breaks the promise: reused systems keep the value of the first call.

# Checking

In `:check` mode, every reused system is also built from scratch and compared, which catches
broken promises. Set it for a whole build with [`NetworkDynamics.with_mtk_cache`](@ref),
or for a single call with `cache=:check`.

# Rules

- `name` may only be used as the name of the returned system.
- Cached systems are shared, so they must not be mutated in place. Out-of-place changes like
  [`set_initf`](@ref) are fine.
- The body must not depend on global state, unless that state is registered with
  [`NetworkDynamics.register_cache_context!`](@ref).
- After editing the code that a cached component calls, for example with Revise, call
  [`NetworkDynamics.wipe_mtk_cache!`](@ref). Editing the cached component itself is
  detected automatically.
"""
macro cached_component(fdef)
    if isnothing(Base.get_extension(@__MODULE__, :NetworkDynamicsMTKExt))
        error("@cached_component needs the ModelingToolkit extension, load ModelingToolkit first.")
    end
    esc(cached_component_expr(__module__, fdef))
end

# both implemented in the MTK extension
function cached_component_expr end
function load_cached_component end

"""
    SystemInitFormulas

Custom MTK metadata type holding the `(; target, expr, weak, optional)` initialization entries
attached to a `System` via [`set_initf`](@ref). Advanced usage only — prefer `set_initf` over
touching the metadata directly.
"""
struct SystemInitFormulas end

"""
    set_initf(sys::System, pairs::Pair...; weak=false, optional=false) -> System

Attach initialization equations to a ModelingToolkit `System` at the *system* level, as
`target => expression` pairs. Each pair declares "at initialization, set `target` to
`expression`" and is lowered to an [`InitFormula`](@ref) when the model is compiled —
exactly like the `initf` variable option, which is preferred whenever the target is the
system's own variable:

    @variables x(t) [initf = <expression>]

Pass `weak=true` to attach *weak* formulas: they yield to a value the user already set (a
target carrying a `default` at init time drops the formula), the system-level counterpart of
`@variables x(t) [initf_weak = <expression>]` and of the `weak=true` keyword on `@initformula`.

Pass `optional=true` for formulas that may fail to resolve: unknown inputs skip the formula
instead of failing the initialization, which is how a block ships both directions of a relation
and lets the surrounding model decide which one runs (`initf_optional` as a variable option).
Several formulas may target the same symbol; if more than one fires, their values must agree.

`set_initf` exists for the case the variable option cannot express: the target belongs to a
*subsystem*. Most importantly, a parent can set the init value of a child variable which
alias elimination turns into an observable — the formula then *pins* that observable as an
init-time dataflow node, from which the child's own `initf` recipes can continue backwards.
See the initialization docs on pinned observables.

The function is **non-mutating** (system metadata is immutable), so the result must be
rebound:

    @named pi = PIBlock()
    eqs = [...]
    sys = System(eqs, t; name, systems=[pi])
    sys = set_initf(sys, pi.y => K_e * v_f)

Requires the `ModelingToolkit` extension to be loaded.
"""
function set_initf end

"""
    SystemGuessFormulas

Custom MTK metadata type holding the `target => expression` guess pairs attached to a
`System` via [`set_guessf`](@ref). Advanced usage only — prefer `set_guessf` over touching
the metadata directly. The guess-side counterpart of [`SystemInitFormulas`](@ref).
"""
struct SystemGuessFormulas end

"""
    set_guessf(sys::System, pairs::Pair...) -> System

Attach guess equations to a ModelingToolkit `System` at the *system* level, as
`target => expression` pairs. Each pair declares "at initialization, *guess* `target` from
`expression`" and is lowered to a [`GuessFormula`](@ref) when the model is compiled —
exactly like the `guessf` variable option, which is preferred whenever the target is the
system's own variable:

    @variables x(t) [guessf = <expression>]

`set_guessf` is the guess-side counterpart of [`set_initf`](@ref) and exists for the same
reason: the variable option cannot express a target that belongs to a *subsystem*, or an
observable a parent wants to seed. A guess is only a *hint* — it lands among the guesses,
seeds the solver, and is never consistency-checked — so of several differing definitions for
one target only one is kept (with a warning), and a formula whose inputs cannot be resolved is
silently skipped (leaving any scalar `guess` as the fallback).

The function is **non-mutating** (system metadata is immutable), so the result must be
rebound:

    @named pi = PIBlock()
    eqs = [...]
    sys = System(eqs, t; name, systems=[pi])
    sys = set_guessf(sys, pi.y => K_e * v_f)

Requires the `ModelingToolkit` extension to be loaded.
"""
function set_guessf end

function set_mtkcompile! end
