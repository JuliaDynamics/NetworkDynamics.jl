# to account for both _metadata(::ComponentModel, ::Symbol) and _metadata(::Network, ::SymbolicIndex)
const Comp_or_NW = Union{ComponentModel, Network}
# types for for referencing a single component
# not union to resolve dispatch ambiguity
const VCIndex = VIndex{<:Any, Nothing}
const ECIndex = EIndex{<:Any, Nothing}

####
#### per sym metadata
####
function _assert_symbol_exists(c::ComponentModel, s::Symbol)
    contains = s ∈ sym(c) ||
               s ∈ psym(c) ||
               (hasinsym(c) && s ∈ insym_all(c)) ||
               s ∈ outsym_flat(c) ||
               s ∈ obssym(c)
    contains || throw(ArgumentError("Symbol $s does not exist in component model."))
    return nothing
end

function _match_symbol_name(c::ComponentModel, pattern)
    allsym = Symbol[]
    append!(allsym, sym(c))
    append!(allsym, psym(c))
    hasinsym(c) && append!(allsym, insym_all(c))
    append!(allsym, outsym_flat(c))
    append!(allsym, obssym(c))
    allssym = unique!(allsym)

    fidx = findall(sym -> contains(string(sym), pattern), allsym)
    if isempty(fidx)
        throw(ArgumentError("No symbol matching pattern $pattern found in component model."))
    elseif length(fidx) > 1
        throw(ArgumentError("Multiple symbols matching pattern $pattern found in component model: $(allsym[fidx]). Please use a more specific pattern."))
    end
    return Symbol(allsym[only(fidx)])
end

"""
    has_metadata(c::ComponentModel, sym::Symbol, key::Symbol)
    has_metadata(nw::Network, sni::SymbolicIndex, key::Symbol)

Checks if symbol metadata `key` is present for symbol `sym` in a component model,
or for a symbol referenced by `sni` in a network.

`sym` can also be a String or Regex, to address the only symbol containing the pattern, see [`set_metadata!`](@ref) for details.

Throws an error if the symbol does not exist in the component model.
"""
function has_metadata(c::ComponentModel, sym::Symbol, key::Symbol)
    _assert_symbol_exists(c, sym)
    sym = _maybe_canonicalize_sym(c, sym, key)
    md = symmetadata(c)
    haskey(md, sym) && haskey(md[sym], key)
end
function has_metadata(c::ComponentModel, pattern::Union{String,Regex}, key::Symbol)
    sym = _match_symbol_name(c, pattern)
    has_metadata(c, sym, key)
end
function has_metadata(nw::Network, sym::SymbolicIndex, key::Symbol)
    has_metadata(getcomp(nw, sym), sym.subidx, key)
end

"""
    get_metadata(c::ComponentModel, sym::Symbol, key::Symbol)
    get_metadata(nw::Network, sni::SymbolicIndex, key::Symbol)

Retrieves the metadata `key` for symbol `sym` in a component model,
or for a symbol referenced by `sni` in a network.

`sym` can also be a String or Regex, to address the only symbol containing the pattern, see [`set_metadata!`](@ref) for details.

Throws an error if the symbol does not exist in the component model.
"""
function get_metadata(c::ComponentModel, sym::Symbol, key::Symbol)
    key === :init && _assert_no_snapshot_style(c)
    _assert_symbol_exists(c, sym)
    sym = _maybe_canonicalize_sym(c, sym, key)
    symmetadata(c)[sym][key]
end
function get_metadata(c::ComponentModel, pattern::Union{String,Regex}, key::Symbol)
    sym = _match_symbol_name(c, pattern)
    get_metadata(c, sym, key)
end
function get_metadata(nw::Network, sym::SymbolicIndex, key::Symbol)
    get_metadata(getcomp(nw, sym), sym.subidx, key)
end

"""
    set_metadata!(c::ComponentModel, sym::Symbol, key::Symbol, value)
    set_metadata!(nw::Network, sni::SymbolicIndex, key::Symbol, value)
    set_metadata!(c::ComponentModel, sym::Symbol, pair::Pair)
    set_metadata!(nw::Network, sni::SymbolicIndex, pair::Pair)

Sets the metadata `key` for symbol `sym` to `value` in a component model,
or for a symbol referenced by `sni` in a network.

The keys `:default`, `:guess`, `:init`, `:bounds` and `:default_from` are stored on the
canonical symbol when `sym` is an alias (see `NetworkDynamics.AliasMap`), and are read from
there too.

For component models, you can also use a `String` or `Regex` pattern to match symbol names:
- String patterns use substring matching (e.g., `"δ"` matches `machine₊δ`)
- Regex patterns use full regex matching (e.g., `r"P\$"` matches symbols ending with "P")

If the pattern matches multiple symbols, an error is thrown. Use a more specific pattern.
Throws an error if the symbol does not exist in the component model.
"""
function set_metadata!(c::ComponentModel, sym::Symbol, key::Symbol, value)
    key === :init && _assert_no_snapshot_style(c)
    _assert_symbol_exists(c, sym)
    sym = _maybe_canonicalize_sym(c, sym, key)
    d = get!(symmetadata(c), sym, Dict{Symbol,Any}())

    # a default which differs from the snapshot's value changes the init problem
    if key === :default
        snapshot = init_snapshot(c)
        if !isnothing(snapshot) && !isequal(get(snapshot, sym, nothing), value)
            invalidate_snapshot!(c)
        end
    end
    # default_from acts like an init formula, a new source changes the problem
    if key === :default_from && !(haskey(d, key) && isequal(d[key], value))
        invalidate_snapshot!(c)
    end

    d[key] = value
end
function set_metadata!(c::ComponentModel, pattern::Union{String,Regex}, key::Symbol, value)
    sym = _match_symbol_name(c, pattern)
    set_metadata!(c, sym, key, value)
end
function set_metadata!(nw::Network, sym::SymbolicIndex, key::Symbol, value)
    set_metadata!(getcomp(nw, sym), sym.subidx, key, value)
end

function set_metadata!(c::ComponentModel, sym::Symbol, pair::Pair)
    set_metadata!(c, sym, pair.first, pair.second)
end
function set_metadata!(nw::Network, sym::SymbolicIndex, pair::Pair)
    set_metadata!(getcomp(nw, sym), sym.subidx, pair)
end

"""
    delete_metadata!(c::ComponentModel, sym::Symbol, key::Symbol)
    delete_metadata!(nw::Network, sni::SymbolicIndex, key::Symbol)

Removes the metadata `key` for symbol `sym` in a component model,
or for a symbol referenced by `sni` in a network.

`sym` can also be a String or Regex, to address the only symbol containing the pattern, see [`set_metadata!`](@ref) for details.

Returns `true` if the metadata existed and was removed, `false` otherwise.
Throws an error if the symbol does not exist in the component model.
"""
function delete_metadata!(c::ComponentModel, sym::Symbol, key::Symbol)
    key === :init && _assert_no_snapshot_style(c)
    _assert_symbol_exists(c, sym)
    sym = _maybe_canonicalize_sym(c, sym, key)
    md = symmetadata(c)
    if haskey(md, sym) && haskey(md[sym], key)
        # a removed default or source changes the init problem
        key ∈ (:default, :default_from) && invalidate_snapshot!(c)
        delete!(md[sym], key)
        if isempty(md[sym])
            delete!(md, sym)
        end
        return true
    end
    return false
end
function delete_metadata!(c::ComponentModel, pattern::Union{String,Regex}, key::Symbol)
    sym = _match_symbol_name(c, pattern)
    delete_metadata!(c, sym, key)
end
delete_metadata!(nw::Network, sym::SymbolicIndex, key::Symbol) = delete_metadata!(getcomp(nw, sym), sym.subidx, key)

function _maybe_canonicalize_sym(c::ComponentModel, sym::Symbol, key::Symbol)
    key ∈ ALIASED_METADATA ? canonicalize(get_aliasmap(c), sym) : sym
end

"""
    writeback_style(c::ComponentModel)

The writeback style of `c`: `:traditional`, `:snapshot`, or `nothing` if it was neither
declared with [`NetworkDynamics.set_writeback_style!`](@ref) nor initialized with [`initialize_component!`](@ref)
yet. The style is sticky: a mutating init without `writeback` keyword uses it.

A `:snapshot` style component stores its init result as one snapshot (see
`init_snapshot`) and has no per-symbol `init` metadata, so the `*_init` accessors throw
on it.
"""
writeback_style(c::ComponentModel) = get(metadata(c), :writeback, nothing)

"""
    set_writeback_style!(c::ComponentModel, style)

Declare the writeback style of `c` (`:traditional` or `:snapshot`) before its first mutating init.

Going `:snapshot` removes the per-symbol `init` metadata, going `:traditional` drops the init
snapshot.
"""
function set_writeback_style!(c::ComponentModel, style)
    if style ∉ (:traditional, :snapshot)
        throw(ArgumentError("The writeback style has to be :traditional or :snapshot, got $(repr(style))."))
    end
    if style === :snapshot
        # a snapshot style component holds no per-symbol init values
        for smd in values(symmetadata(c))
            delete!(smd, :init)
        end
    else
        invalidate_snapshot!(c)
    end
    metadata(c)[:writeback] = style
    c
end

"""
    delete_writeback_style!(c::ComponentModel)

Removes the writeback style of `c` together with the init results it stored (the snapshot as
well as the per-symbol `init` values).
"""
function delete_writeback_style!(c::ComponentModel)
    invalidate_snapshot!(c)
    delete!(metadata(c), :writeback)
    # only now, strip_inits! refuses a snapshot style component
    strip_inits!(c)
end

"""
    init_snapshot(c::ComponentModel)

The result of the last snapshot style [`initialize_component!`](@ref) of `c`, as a dict from
canonical symbols to values, or `nothing` if there is none.

[`get_initial_state`](@ref), [`dump_initial_state`](@ref) and `NWState(nw)` read it ahead of
the defaults.
"""
init_snapshot(c::ComponentModel) = get(metadata(c), :init_snapshot, nothing)

"""
    delete_init_snapshot!(c::ComponentModel)
    delete_init_snapshot!(nw::Network, idx::Union{VIndex,EIndex})

Removes the init snapshot which a mutating init with `writeback=:snapshot` stored in the
component. Its style stays `:snapshot`, so the next mutating init stores a new snapshot.
Returns `true` if there was a snapshot, `false` otherwise.

See also [`initialize_component!`](@ref).
"""
delete_init_snapshot!(c::ComponentModel) = delete_metadata!(c, :init_snapshot)
delete_init_snapshot!(nw::Network, idx::VCIndex) = delete_init_snapshot!(getcomp(nw, idx))
delete_init_snapshot!(nw::Network, idx::ECIndex) = delete_init_snapshot!(getcomp(nw, idx))

# drops the snapshot when the init problem of `c` changes
function invalidate_snapshot!(c::ComponentModel)
    delete!(metadata(c), :init_snapshot)
    c
end

function _assert_no_snapshot_style(c::ComponentModel)
    if writeback_style(c) === :snapshot
        throw(ArgumentError("Component $(c.name) stores its init result as a snapshot and has no \
                             init metadata. Use get_initial_state to read the initialized state \
                             and NetworkDynamics.delete_init_snapshot! to wipe it."))
    end
    nothing
end

"""
    strip_metadata!(c::ComponentModel, key::Symbol)

Remove all metadata of type `key` from the component.
"""
function strip_metadata!(c::ComponentModel, key::Symbol)
    key === :init && _assert_no_snapshot_style(c)
    key ∈ (:default, :default_from) && invalidate_snapshot!(c)
    md_dict = symmetadata(c)
    for (sym, sym_md) in md_dict
        delete!(sym_md, key)
    end
    return c
end
strip_metadata!(nw::Network, sym::SymbolicIndex, key::Symbol) = strip_metadata!(getcomp(nw, sym), key)

# generate default methods for some per-symbol metadata fields
for md in ALIASED_METADATA
    fname_has = Symbol(:has_, md)
    fname_get = Symbol(:get_, md)
    fname_set = Symbol(:set_, md, :!)
    fname_del = Symbol(:delete_, md, :!)
    fname_strip = if md == :guess
        :strip_guesses!
    elseif md == :bounds
        :strip_bounds!
    elseif md == :default_from
        :strip_default_from!
    else
        Symbol(:strip_, string(md)*"s", :!)
    end
    @eval begin
        """
            has_$($(QuoteNode(md)))(c::ComponentModel, sym::Symbol)
            has_$($(QuoteNode(md)))(nw::Network, sni::SymbolicIndex)

        Checks if the `$($(QuoteNode(md)))` metadata is present for symbol `sym` in a component model,
        or for a symbol referenced by `sni` in a network.

        `sym` can be a String or Regex, to address the only symbol containing the pattern, see [`set_metadata!`](@ref) for details.

        See also [`get_$($(QuoteNode(md)))`](@ref), [`set_$($(QuoteNode(md)))!`](@ref).
        """
        $fname_has(c::Comp_or_NW, sym) = has_metadata(c, sym, $(QuoteNode(md)))

        """
            get_$($(QuoteNode(md)))(c::ComponentModel, sym::Symbol)
            get_$($(QuoteNode(md)))(nw::Network, sni::SymbolicIndex)

        Returns the `$($(QuoteNode(md)))` value for symbol `sym` in a component model,
        or for a symbol referenced by `sni` in a network.

        `sym` can be a String or Regex, to address the only symbol containing the pattern, see [`set_metadata!`](@ref) for details.

        See also [`has_$($(QuoteNode(md)))`](@ref), [`set_$($(QuoteNode(md)))!`](@ref).
        """
        $fname_get(c::Comp_or_NW, sym) = get_metadata(c, sym, $(QuoteNode(md)))

        """
            set_$($(QuoteNode(md)))!(c::ComponentModel, sym::Symbol, value)
            set_$($(QuoteNode(md)))!(nw::Network, sni::SymbolicIndex, value)

        Sets the `$($(QuoteNode(md)))` value for symbol `sym` to `value` in a component model,
        or for a symbol referenced by `sni` in a network.

        If `value` is `nothing` or `missing`, the metadata is removed.

        `sym` can be a String or Regex, to address the only symbol containing the pattern, see [`set_metadata!`](@ref) for details.

        See also [`has_$($(QuoteNode(md)))`](@ref), [`get_$($(QuoteNode(md)))`](@ref).
        """
        function $fname_set(c::Comp_or_NW, sym, val)
            if !isnothing(val) && !ismissing(val)
                set_metadata!(c, sym, $(QuoteNode(md)), val)
            else
                delete_metadata!(c, sym, $(QuoteNode(md)))
            end
        end

        """
            delete_$($(QuoteNode(md)))!(c::ComponentModel, sym::Symbol)
            delete_$($(QuoteNode(md)))!(nw::Network, sni::SymbolicIndex)

        Removes the `$($(QuoteNode(md)))` value for symbol `sym` in a component model,
        or for a symbol referenced by `sni` in a network.

        `sym` can be a String or Regex, to address the only symbol containing the pattern, see [`set_metadata!`](@ref) for details.

        See also [`has_$($(QuoteNode(md)))`](@ref), [`set_$($(QuoteNode(md)))!`](@ref).
        """
        $fname_del(c::Comp_or_NW, sym) = delete_metadata!(c, sym, $(QuoteNode(md)))

        """
            $($(QuoteNode(fname_strip)))(c::ComponentModel)

        Removes all `$($(QuoteNode(md)))` values from a component model.

        See also [`delete_$($(QuoteNode(md)))!`](@ref), [`set_$($(QuoteNode(md)))!`](@ref).
        """
        $fname_strip(c::Comp_or_NW) = strip_metadata!(c, $(QuoteNode(md)))
    end
end

"""
    is_unused(c::ComponentModel, sym::Symbol)
    is_unused(nw::Network, sni::SymbolicIndex)

Checks if symbol `sym` is marked as unused (i.e. it does not appear in the equations of f and g explicitly)
in a component model, or if a symbol referenced by `sni` is marked as unused in a network.
"""
function is_unused(c::Comp_or_NW, sym)
    if has_metadata(c, sym, :unused)
        get_metadata(c, sym, :unused)
    else
        false
    end
end

#### default or init
"""
    has_default_or_init(c::ComponentModel, sym::Symbol)
    has_default_or_init(nw::Network, sni::SymbolicIndex)

Checks if a `default` or `init` value is present for symbol `sym` in a component model,
or for a symbol referenced by `sni` in a network. A value in the init snapshot counts as well,
see [`get_default_or_init`](@ref).
"""
function has_default_or_init(c::ComponentModel, sym)
    if writeback_style(c) === :snapshot
        !isnothing(_snapshot_value(c, sym)) || has_default(c, sym)
    else
        has_default(c, sym) || has_init(c, sym)
    end
end
has_default_or_init(nw::Network, sni) = has_default_or_init(getcomp(nw, sni), sni.subidx)

"""
    get_default_or_init(c::ComponentModel, sym::Symbol)
    get_default_or_init(nw::Network, sni::SymbolicIndex)

Returns the value of symbol `sym` in a component model, or of a symbol referenced by `sni` in
a network. For a component initialized with `writeback=:snapshot` (see
[`initialize_component!`](@ref)) this is the value in its init snapshot, else the `default`.
For other components it is the `default`, else the `init` value.
"""
function get_default_or_init(c::ComponentModel, sym)
    snapshot_style = writeback_style(c) === :snapshot
    snapval = _snapshot_value(c, sym)
    if snapshot_style && !isnothing(snapval)
        snapval
    elseif has_default(c, sym)
        get_default(c, sym)
    elseif snapshot_style
        throw(ArgumentError("Symbol $sym of component $(c.name) has neither a value in the init \
                             snapshot nor a default."))
    else
        get_init(c, sym)
    end
end
get_default_or_init(nw::Network, sni) = get_default_or_init(getcomp(nw, sni), sni.subidx)

# value of `sym` (or the symbol matching a pattern) in the init snapshot, `nothing` if absent
function _snapshot_value(c::ComponentModel, sym)
    snapshot = init_snapshot(c)
    if isnothing(snapshot)
        nothing
    else
        s = sym isa Symbol ? sym : _match_symbol_name(c, sym)
        get(snapshot, canonicalize(get_aliasmap(c), s), nothing)
    end
end

#### default or guess
"""
    has_default_or_guess(c::ComponentModel, sym::Symbol)
    has_default_or_guess(nw::Network, sni::SymbolicIndex)

Checks if a `default` or `guess` value is present for symbol `sym` in a component model,
or for a symbol referenced by `sni` in a network.
"""
has_default_or_guess(c::Comp_or_NW, sym) = has_default(c, sym) || has_guess(c, sym)

"""
    get_default_or_guess(c::ComponentModel, sym::Symbol)
    get_default_or_guess(nw::Network, sni::SymbolicIndex)

Returns if a `default` value if available, otherwise returns `guess` value for symbol `sym` in a component model,
or for a symbol referenced by `sni` in a network.
"""
get_default_or_guess(c::Comp_or_NW, sym) = has_default(c, sym) ? get_default(c, sym) : get_guess(c, sym)


"""
    get_defaults(c::ComponentModel, syms; missing_val=nothing)
    get_defaults(nw::Network, idx::Union{VIndex,EIndex}, syms; missing_val=nothing)

Gets all default values for the specified symbols in the component.
Returns `missing_val` for symbols without default values.
"""
function get_defaults(c::ComponentModel, syms; missing_val=nothing)
    [has_default(c, sym) ? get_default(c, sym) : missing_val for sym in syms]
end
get_defaults(nw::Network, idx::VCIndex, syms; kw...) = get_defaults(getcomp(nw, idx), syms; kw...)
get_defaults(nw::Network, idx::ECIndex, syms; kw...) = get_defaults(getcomp(nw, idx), syms; kw...)

"""
    get_guesses(c::ComponentModel, syms; missing_val=nothing)
    get_guesses(nw::Network, idx::Union{VIndex,EIndex}, syms; missing_val=nothing)

Gets all guess values for the specified symbols in the component.
Returns `missing_val` for symbols without guess values.
"""
function get_guesses(c::ComponentModel, syms; missing_val=nothing)
    [has_guess(c, sym) ? get_guess(c, sym) : missing_val for sym in syms]
end
get_guesses(nw::Network, idx::VCIndex, syms; kw...) = get_guesses(getcomp(nw, idx), syms; kw...)
get_guesses(nw::Network, idx::ECIndex, syms; kw...) = get_guesses(getcomp(nw, idx), syms; kw...)

"""
    get_defaults_or_inits(c::ComponentModel, syms; missing_val=nothing)
    get_defaults_or_inits(nw::Network, idx::Union{VIndex,EIndex}, syms; missing_val=nothing)

Gets all default or init values for the specified symbols in the component.
Returns `missing_val` for symbols without default or init values.
"""
function get_defaults_or_inits(c::ComponentModel, syms; missing_val=nothing)
    [has_default_or_init(c, sym) ? get_default_or_init(c, sym) : missing_val for sym in syms]
end
get_defaults_or_inits(nw::Network, idx::VCIndex, syms; kw...) = get_defaults_or_inits(getcomp(nw, idx), syms; kw...)
get_defaults_or_inits(nw::Network, idx::ECIndex, syms; kw...) = get_defaults_or_inits(getcomp(nw, idx), syms; kw...)

# extract varmaps
function _get_metadata_dict(c::ComponentModel, key, T; conv=identity)
    dict = Dict{Symbol, T}()
    for (sym, smd) in c.symmetadata
        if haskey(smd, key)
            dict[sym] = conv(smd[key])
        end
    end
    dict
end
"""
    get_defaults_dict(c::ComponentModel)

Returns a dictionary mapping symbols to their default values.
Only includes symbols that have default values set.

See also: [`get_guesses_dict`](@ref), [`get_inits_dict`](@ref)
"""
get_defaults_dict(c::ComponentModel) = _get_metadata_dict(c, :default, Float64)
"""
    get_guesses_dict(c::ComponentModel)

Returns a dictionary mapping symbols to their guess values.
Only includes symbols that have guess values set.

See also: [`get_defaults_dict`](@ref), [`get_inits_dict`](@ref)
"""
get_guesses_dict(c::ComponentModel) = _get_metadata_dict(c, :guess, Float64)
"""
    get_inits_dict(c::ComponentModel)

Returns a dictionary mapping symbols to their initialization values.
Only includes symbols that have initialization values set.

See also: [`get_defaults_dict`](@ref), [`get_guesses_dict`](@ref)
"""
get_inits_dict(c::ComponentModel) = _get_metadata_dict(c, :init, Float64)
"""
    get_bounds_dict(c::ComponentModel)

Returns a dictionary mapping symbols to their bounds values.
Only includes symbols that have bounds values set.

See also: [`get_defaults_dict`](@ref), [`get_guesses_dict`](@ref), [`get_inits_dict`](@ref)
"""
get_bounds_dict(c::ComponentModel) = _get_metadata_dict(c, :bounds, Tuple{Float64,Float64}, conv=Tuple)
"""
    get_defaults_or_inits_dict(c::ComponentModel)

Returns a dictionary mapping symbols to their default values or initialization values (if no default exists).
Only includes symbols that have either default or init values set.
The values in the init snapshot of a `writeback=:snapshot` init come first, see
[`get_default_or_init`](@ref).

See also: [`get_defaults_dict`](@ref), [`get_guesses_dict`](@ref), [`get_inits_dict`](@ref)
"""
function get_defaults_or_inits_dict(c::ComponentModel)
    if writeback_style(c) === :snapshot
        # the snapshot wins over the defaults, there are no init values in this style
        dict = get_defaults_dict(c)
        snapshot = init_snapshot(c)
        isnothing(snapshot) || merge!(dict, snapshot)
    else
        # defaults win over the init values
        dict = get_inits_dict(c)
        merge!(dict, get_defaults_dict(c))
    end
    dict
end

"""
    set_defaults!(nw::Network, s::NWState)

Set the default values of the network to the values of the given state.
Can be used to "store" the found fixpoint in the network metadata.

Values of `missing`, `nothing` or `NaN` are ignored.
"""
function set_defaults!(nw::Network, s::NWState)
    for (sni, val) in zip(SII.variable_symbols(nw), uflat(s))
        val isa Number || continue
        isnan(val) && continue
        set_default!(nw, sni, val)
    end
    set_defaults!(nw, s.p)
    nw
end

"""
    set_defaults!(nw::Network, p::NWParameter)

Set the parameter default values of the network to the values of the given parameter object.

Values of `missing`, `nothing` or `NaN` are ignored.
"""
function set_defaults!(nw::Network, p::NWParameter)
    for (sni, val) in zip(SII.parameter_symbols(nw), pflat(p))
        val isa Number || continue
        isnan(val) && continue
        set_default!(nw, sni, val)
    end
    nw
end

####
#### Component metadata
####
"""
    has_metadata(c::ComponentModel, key::Symbol)
    has_metadata(nw::Network, idx::Union{VIndex,EIndex}, key::Symbol)

Checks if metadata `key` is present for the component.
"""
function has_metadata(c::ComponentModel, key)
    haskey(metadata(c), key)
end
has_metadata(nw::Network, idx::VCIndex, key::Symbol) = has_metadata(getcomp(nw, idx), key)
has_metadata(nw::Network, idx::ECIndex, key::Symbol) = has_metadata(getcomp(nw, idx), key)

"""
    get_metadata(c::ComponentModel, key::Symbol)
    get_metadata(nw::Network, idx::Union{VIndex,EIndex}, key::Symbol)

Retrieves the metadata `key` for the component.
"""
get_metadata(c::ComponentModel, key::Symbol) = metadata(c)[key]
get_metadata(nw::Network, idx::VCIndex, key::Symbol) = get_metadata(getcomp(nw, idx), key)
get_metadata(nw::Network, idx::ECIndex, key::Symbol) = get_metadata(getcomp(nw, idx), key)

"""
    set_metadata!(c::ComponentModel, key::Symbol, value)
    set_metadata!(nw::Network, idx::Union{VIndex,EIndex}, key::Symbol, value)

Sets the metadata `key` for the component to `value`.
"""
function set_metadata!(c::ComponentModel, key::Symbol, val)
    key ∈ (:initformula, :initconstraint) && invalidate_snapshot!(c)
    setindex!(metadata(c), val, key)
end
set_metadata!(nw::Network, idx::VCIndex, key::Symbol, val) = set_metadata!(getcomp(nw, idx), key, val)
set_metadata!(nw::Network, idx::ECIndex, key::Symbol, val) = set_metadata!(getcomp(nw, idx), key, val)

"""
    delete_metadata!(c::ComponentModel, key::Symbol)
    delete_metadata!(nw::Network, idx::Union{VIndex,EIndex}, key::Symbol)

Removes the component-wide metadata `key` from the component model,
or from a component referenced by `idx` in a network.
Returns `true` if the metadata existed and was removed, `false` otherwise.
"""
function delete_metadata!(c::ComponentModel, key::Symbol)
    md = metadata(c)
    if haskey(md, key)
        key ∈ (:initformula, :initconstraint) && invalidate_snapshot!(c)
        delete!(md, key)
        return true
    end
    return false
end
delete_metadata!(nw::Network, idx::VCIndex, key::Symbol) = delete_metadata!(getcomp(nw, idx), key)
delete_metadata!(nw::Network, idx::ECIndex, key::Symbol) = delete_metadata!(getcomp(nw, idx), key)


#### graphelement field for edges and vertices
"""
    has_graphelement(c::ComponentModel)
    has_graphelement(nw::Network, idx::Union{VIndex,EIndex})

Checks if the edge or vertex function has the `graphelement` metadata.
"""
has_graphelement(c::ComponentModel) = has_metadata(c, :graphelement)
has_graphelement(nw::Network, idx::VCIndex) = has_graphelement(getcomp(nw, idx))
has_graphelement(nw::Network, idx::ECIndex) = has_graphelement(getcomp(nw, idx))

"""
    get_graphelement(c::EdgeModel)::@NamedTuple{src::T, dst::T}
    get_graphelement(c::VertexModel)::Int
    get_graphelement(nw::Network, idx::Union{VIndex,EIndex})

Retrieves the `graphelement` metadata for the component model. For edges this
returns a named tuple `(;src, dst)` where both are either integers (vertex index)
or symbols (vertex name).
"""
get_graphelement(c::EdgeModel) = get_metadata(c, :graphelement)::@NamedTuple{src::T, dst::T} where {T<:Union{Int,Symbol}}
get_graphelement(c::VertexModel) = get_metadata(c, :graphelement)::Int
get_graphelement(nw::Network, idx::VCIndex) = get_graphelement(getcomp(nw, idx))
get_graphelement(nw::Network, idx::ECIndex) = get_graphelement(getcomp(nw, idx))

"""
    set_graphelement!(c::EdgeModel, nt::@NamedTuple{src::T, dst::T})
    set_graphelement!(c::EdgeModel, p::Pair)
    set_graphelement!(c::VertexModel, vidx::Int)
    set_graphelement!(nw::Network, idx::Union{VIndex,EIndex}, value)

Sets the `graphelement` metadata for the component. For edges this takes a
named tuple `(;src, dst)` where both are either integer (vertex index) or symbol
(vertex name). For vertices it takes a single integer `vidx`.
"""
set_graphelement!(c::EdgeModel, nt::@NamedTuple{src::T, dst::T}) where {T<:Union{Int,Symbol}} = set_metadata!(c, :graphelement, nt)
set_graphelement!(c::EdgeModel, p::Pair) = set_graphelement!(c, (;src=p.first, dst=p.second))
set_graphelement!(c::VertexModel, vidx::Int) = set_metadata!(c, :graphelement, vidx)
set_graphelement!(nw::Network, idx::VCIndex, value) = set_graphelement!(getcomp(nw, idx), value)
set_graphelement!(nw::Network, idx::ECIndex, value) = set_graphelement!(getcomp(nw, idx), value)

####
#### Lists of callbacks, constraints and formulas
####

# Callbacks, init constraints, init formulas and guess formulas are stored as a `Vector{T}` in the
# metadata. The setters take a single item, a tuple or a vector and always store a fresh vector, so
# adding to the list can push to it without touching a vector the caller still holds.
function _as_list(::Type{T}, x, what) where {T}
    @nospecialize x
    x isa T && return T[x]
    if x isa Union{Tuple,AbstractVector} && all(i -> i isa T, x)
        return collect(T, x)
    end
    throw(ArgumentError("$what must be a $T or a collection of $T objects, got $(typeof(x))."))
end

# metadata set by hand may still hold a single item or a tuple
function _get_list(c::ComponentModel, key, ::Type{T}) where {T}
    x = get_metadata(c, key)
    x isa Vector{T} ? x : _as_list(T, x, string(key))
end

# Appends `item` unless it is already in the list. Returns whether it was added.
function _add_to_list!(c::ComponentModel, key, ::Type{T}, item) where {T}
    list = has_metadata(c, key) ? _get_list(c, key, T) : T[]
    item ∈ list && return false
    set_metadata!(c, key, push!(list, item))
    return true
end

####
#### Callbacks
####

"""
    has_callback(c::ComponentModel)
    has_callback(nw::Network, idx::Union{VIndex,EIndex})

Checks if the component has a callback function in metadata.
"""
has_callback(c::ComponentModel) = has_metadata(c, :callback)
has_callback(nw::Network, idx::VCIndex) = has_callback(getcomp(nw, idx))
has_callback(nw::Network, idx::ECIndex) = has_callback(getcomp(nw, idx))

"""
    get_callbacks(c::ComponentModel)
    get_callbacks(nw::Network, idx::Union{VIndex,EIndex})

Gets all callback functions for the component as a vector, even if there is only a single one.
"""
get_callbacks(c::ComponentModel) = _get_list(c, :callback, ComponentCallback)
get_callbacks(nw::Network, idx::VCIndex) = get_callbacks(getcomp(nw, idx))
get_callbacks(nw::Network, idx::ECIndex) = get_callbacks(getcomp(nw, idx))

"""
    set_callback!(c::ComponentModel, cb; check=true)
    set_callback!(nw::Network, idx::Union{VIndex,EIndex}, cb; check=true)

Sets the callback function for the component. Overwrites any existing callback.
See also [`add_callback!`](@ref).
"""
function set_callback!(c::ComponentModel, cb; check=true)
    @nospecialize cb
    cbs = _as_list(ComponentCallback, cb, "Callback")
    check && assert_cb_compat(c, cbs)
    set_metadata!(c, :callback, cbs)
end
set_callback!(nw::Network, idx::VCIndex, cb; kw...) = set_callback!(getcomp(nw, idx), cb; kw...)
set_callback!(nw::Network, idx::ECIndex, cb; kw...) = set_callback!(getcomp(nw, idx), cb; kw...)

"""
    add_callback!(c::ComponentModel, cb; check=true)
    add_callback!(nw::Network, idx::Union{VIndex,EIndex}, cb; check=true)

Adds a callback function to the component. Does not overwrite existing callbacks.
See also [`set_callback!`](@ref).
"""
function add_callback!(c::ComponentModel, cb; check=true)
    @nospecialize cb
    cbs = _as_list(ComponentCallback, cb, "Callback")
    check && assert_cb_compat(c, cbs)
    list = has_callback(c) ? get_callbacks(c) : ComponentCallback[]
    set_metadata!(c, :callback, append!(list, cbs))
end
add_callback!(nw::Network, idx::VCIndex, cb; kw...) = add_callback!(getcomp(nw, idx), cb; kw...)
add_callback!(nw::Network, idx::ECIndex, cb; kw...) = add_callback!(getcomp(nw, idx), cb; kw...)

"""
    delete_callbacks!(c::ComponentModel)
    delete_callbacks!(nw::Network, idx::Union{VIndex,EIndex})

Removes all callback functions from the component model,
or from a component referenced by `idx` in a network.
Returns `true` if callbacks existed and were removed, `false` otherwise.

See also: [`set_callback!`](@ref), [`add_callback!`](@ref).
"""
delete_callbacks!(c::ComponentModel) = delete_metadata!(c, :callback)
delete_callbacks!(nw::Network, idx::VCIndex) = delete_callbacks!(getcomp(nw, idx))
delete_callbacks!(nw::Network, idx::ECIndex) = delete_callbacks!(getcomp(nw, idx))

####
#### Init constraints
####

"""
    has_initconstraint(c::ComponentModel)
    has_initconstraint(nw::Network, idx::Union{VIndex,EIndex})

Checks if the component has an initialization constraint in metadata.

See also: [`get_initconstraints`](@ref), [`set_initconstraint!`](@ref).
"""
has_initconstraint(c::ComponentModel) = has_metadata(c, :initconstraint)
has_initconstraint(nw::Network, idx::VCIndex) = has_initconstraint(getcomp(nw, idx))
has_initconstraint(nw::Network, idx::ECIndex) = has_initconstraint(getcomp(nw, idx))

"""
    get_initconstraints(c::ComponentModel)
    get_initconstraints(nw::Network, idx::Union{VIndex,EIndex})

Gets all initialization constraints for the component as a vector, even if there is only a single constraint.

See also: [`has_initconstraint`](@ref), [`set_initconstraint!`](@ref), [`add_initconstraint!`](@ref).
"""
get_initconstraints(c::ComponentModel) = _get_list(c, :initconstraint, InitConstraint)
get_initconstraints(nw::Network, idx::VCIndex) = get_initconstraints(getcomp(nw, idx))
get_initconstraints(nw::Network, idx::ECIndex) = get_initconstraints(getcomp(nw, idx))

"""
    set_initconstraint!(c::ComponentModel, constraint; check=true)
    set_initconstraint!(nw::Network, idx::Union{VIndex,EIndex}, constraint; check=true)

Sets the initialization constraint(s) for the component. Overwrites any existing constraints.
`constraint` can be a single `InitConstraint` or a tuple or vector of them.

See also: [`add_initconstraint!`](@ref), [`get_initconstraints`](@ref), [`delete_initconstraints!`](@ref).
"""
function set_initconstraint!(c::ComponentModel, constraint; check=true)
    @nospecialize constraint
    list = _as_list(InitConstraint, constraint, "Constraint")
    check && foreach(constr -> assert_initconstraint_compat(c, constr), list)
    set_metadata!(c, :initconstraint, list)
end
set_initconstraint!(nw::Network, idx::VCIndex, constraint; kw...) = set_initconstraint!(getcomp(nw, idx), constraint; kw...)
set_initconstraint!(nw::Network, idx::ECIndex, constraint; kw...) = set_initconstraint!(getcomp(nw, idx), constraint; kw...)

"""
    add_initconstraint!(c::ComponentModel, constraint; check=true)
    add_initconstraint!(nw::Network, idx::Union{VIndex,EIndex}, constraint; check=true)

Adds an initialization constraint to the component. Does not overwrite existing constraints.
`constraint` should be a single `InitConstraint` object.

See also: [`set_initconstraint!`](@ref), [`get_initconstraints`](@ref).
"""
function add_initconstraint!(c::ComponentModel, constraint; check=true)
    if !(constraint isa InitConstraint)
        throw(ArgumentError("Constraint must be an InitConstraint, got $(typeof(constraint))."))
    end
    check && assert_initconstraint_compat(c, constraint)
    _add_to_list!(c, :initconstraint, InitConstraint, constraint)
end
add_initconstraint!(nw::Network, idx::VCIndex, constraint; kw...) = add_initconstraint!(getcomp(nw, idx), constraint; kw...)
add_initconstraint!(nw::Network, idx::ECIndex, constraint; kw...) = add_initconstraint!(getcomp(nw, idx), constraint; kw...)

"""
    delete_initconstraints!(c::ComponentModel)
    delete_initconstraints!(nw::Network, idx::Union{VIndex,EIndex})

Removes the initialization constraint from the component model,
or from a component referenced by `idx` in a network.
Returns `true` if the constraint existed and was removed, `false` otherwise.

See also: [`set_initconstraint!`](@ref).
"""
delete_initconstraints!(c::ComponentModel) = delete_metadata!(c, :initconstraint)
delete_initconstraints!(nw::Network, idx::VCIndex) = delete_initconstraints!(getcomp(nw, idx))
delete_initconstraints!(nw::Network, idx::ECIndex) = delete_initconstraints!(getcomp(nw, idx))

####
#### Init formulas
####

"""
    has_initformula(c::ComponentModel)
    has_initformula(nw::Network, idx::Union{VIndex,EIndex})

Checks if the component has initialization formulas in metadata.

See also: [`get_initformulas`](@ref), [`set_initformula!`](@ref), [`add_initformula!`](@ref).
"""
has_initformula(c::ComponentModel) = has_metadata(c, :initformula)
has_initformula(nw::Network, idx::VCIndex) = has_initformula(getcomp(nw, idx))
has_initformula(nw::Network, idx::ECIndex) = has_initformula(getcomp(nw, idx))

"""
    get_initformulas(c::ComponentModel)
    get_initformulas(nw::Network, idx::Union{VIndex,EIndex})

Gets all initialization formulas for the component as a vector, even if there is only a single formula.

See also: [`has_initformula`](@ref), [`set_initformula!`](@ref), [`add_initformula!`](@ref).
"""
get_initformulas(c::ComponentModel) = _get_list(c, :initformula, InitFormula)
get_initformulas(nw::Network, idx::VCIndex) = get_initformulas(getcomp(nw, idx))
get_initformulas(nw::Network, idx::ECIndex) = get_initformulas(getcomp(nw, idx))

"""
    set_initformula!(c::ComponentModel, formula; check=true)
    set_initformula!(nw::Network, idx::Union{VIndex,EIndex}, formula; check=true)

Sets the initialization formula(s) for the component. Overwrites any existing formulas.
`formula` can be a single `InitFormula` or a tuple or vector of them.

See also: [`add_initformula!`](@ref), [`get_initformulas`](@ref), [`delete_initformulas!`](@ref).
"""
function set_initformula!(c::ComponentModel, formula; check=true)
    @nospecialize formula
    list = _as_list(InitFormula, formula, "Formula")
    if check
        symbolcache = formula_symbolcache(c)
        foreach(f -> assert_initformula_compat(c, f; symbolcache), list)
    end
    set_metadata!(c, :initformula, list)
end
set_initformula!(nw::Network, idx::VCIndex, formula; kw...) = set_initformula!(getcomp(nw, idx), formula; kw...)
set_initformula!(nw::Network, idx::ECIndex, formula; kw...) = set_initformula!(getcomp(nw, idx), formula; kw...)

"""
    add_initformula!(c::ComponentModel, formula; check=true)
    add_initformula!(nw::Network, idx::Union{VIndex,EIndex}, formula; check=true)

Adds an initialization formula to the component. Does not overwrite existing formulas.
`formula` should be a single `InitFormula` object.

See also: [`set_initformula!`](@ref), [`get_initformulas`](@ref).
"""
function add_initformula!(c::ComponentModel, formula; check=true)
    if !(formula isa InitFormula)
        throw(ArgumentError("Formula must be an InitFormula, got $(typeof(formula))."))
    end
    check && assert_initformula_compat(c, formula)
    _add_to_list!(c, :initformula, InitFormula, formula)
end
add_initformula!(nw::Network, idx::VCIndex, formula; kw...) = add_initformula!(getcomp(nw, idx), formula; kw...)
add_initformula!(nw::Network, idx::ECIndex, formula; kw...) = add_initformula!(getcomp(nw, idx), formula; kw...)

"""
    delete_initformulas!(c::ComponentModel)
    delete_initformulas!(nw::Network, idx::Union{VIndex,EIndex})

Removes all initialization formulas from the component model,
or from a component referenced by `idx` in a network.
Returns `true` if formulas existed and were removed, `false` otherwise.

See also: [`set_initformula!`](@ref), [`add_initformula!`](@ref).
"""
delete_initformulas!(c::ComponentModel) = delete_metadata!(c, :initformula)
delete_initformulas!(nw::Network, idx::VCIndex) = delete_initformulas!(getcomp(nw, idx))
delete_initformulas!(nw::Network, idx::ECIndex) = delete_initformulas!(getcomp(nw, idx))

####
#### Guess formulas
####

"""
    has_guessformula(c::ComponentModel)
    has_guessformula(nw::Network, idx::Union{VIndex,EIndex})

Checks if the component has guess formulas in metadata.

See also: [`get_guessformulas`](@ref), [`set_guessformula!`](@ref), [`add_guessformula!`](@ref).
"""
has_guessformula(c::ComponentModel) = has_metadata(c, :guessformula)
has_guessformula(nw::Network, idx::VCIndex) = has_guessformula(getcomp(nw, idx))
has_guessformula(nw::Network, idx::ECIndex) = has_guessformula(getcomp(nw, idx))

"""
    get_guessformulas(c::ComponentModel)
    get_guessformulas(nw::Network, idx::Union{VIndex,EIndex})

Gets all guess formulas for the component as a vector, even if there is only a single formula.

See also: [`has_guessformula`](@ref), [`set_guessformula!`](@ref), [`add_guessformula!`](@ref).
"""
get_guessformulas(c::ComponentModel) = _get_list(c, :guessformula, GuessFormula)
get_guessformulas(nw::Network, idx::VCIndex) = get_guessformulas(getcomp(nw, idx))
get_guessformulas(nw::Network, idx::ECIndex) = get_guessformulas(getcomp(nw, idx))

"""
    set_guessformula!(c::ComponentModel, formula; check=true)
    set_guessformula!(nw::Network, idx::Union{VIndex,EIndex}, formula; check=true)

Sets the guess formula(s) for the component. Overwrites any existing formulas.
`formula` can be a single `GuessFormula` or a tuple or vector of them.

See also: [`add_guessformula!`](@ref), [`get_guessformulas`](@ref), [`delete_guessformulas!`](@ref).
"""
function set_guessformula!(c::ComponentModel, formula; check=true)
    @nospecialize formula
    list = _as_list(GuessFormula, formula, "Formula")
    if check
        symbolcache = formula_symbolcache(c)
        foreach(f -> assert_guessformula_compat(c, f; symbolcache), list)
    end
    set_metadata!(c, :guessformula, list)
end
set_guessformula!(nw::Network, idx::VCIndex, formula; kw...) = set_guessformula!(getcomp(nw, idx), formula; kw...)
set_guessformula!(nw::Network, idx::ECIndex, formula; kw...) = set_guessformula!(getcomp(nw, idx), formula; kw...)

"""
    add_guessformula!(c::ComponentModel, formula; check=true)
    add_guessformula!(nw::Network, idx::Union{VIndex,EIndex}, formula; check=true)

Adds a guess formula to the component. Does not overwrite existing formulas.
`formula` should be a single `GuessFormula` object.

See also: [`set_guessformula!`](@ref), [`get_guessformulas`](@ref).
"""
function add_guessformula!(c::ComponentModel, formula; check=true)
    if !(formula isa GuessFormula)
        throw(ArgumentError("Formula must be a GuessFormula, got $(typeof(formula))."))
    end
    check && assert_guessformula_compat(c, formula)
    _add_to_list!(c, :guessformula, GuessFormula, formula)
end
add_guessformula!(nw::Network, idx::VCIndex, formula; kw...) = add_guessformula!(getcomp(nw, idx), formula; kw...)
add_guessformula!(nw::Network, idx::ECIndex, formula; kw...) = add_guessformula!(getcomp(nw, idx), formula; kw...)

"""
    delete_guessformulas!(c::ComponentModel)
    delete_guessformulas!(nw::Network, idx::Union{VIndex,EIndex})

Removes all guess formulas from the component model,
or from a component referenced by `idx` in a network.
Returns `true` if formulas existed and were removed, `false` otherwise.

See also: [`set_guessformula!`](@ref), [`add_guessformula!`](@ref).
"""
delete_guessformulas!(c::ComponentModel) = delete_metadata!(c, :guessformula)
delete_guessformulas!(nw::Network, idx::VCIndex) = delete_guessformulas!(getcomp(nw, idx))
delete_guessformulas!(nw::Network, idx::ECIndex) = delete_guessformulas!(getcomp(nw, idx))

####
#### Alias map
####
get_aliasmap(nw::Network, idx::VCIndex) = get_aliasmap(getcomp(nw, idx))
get_aliasmap(nw::Network, idx::ECIndex) = get_aliasmap(getcomp(nw, idx))

####
#### Observed/output rules
####

"""
    has_obsrules(c::ComponentModel)
    has_obsrules(nw::Network, idx::Union{VIndex,EIndex})

Checks if the component carries the [`ResolutionRule`](@ref)s derived from its observed and
output equations. Only components compiled from ModelingToolkit carry them.

See also: [`get_obsrules`](@ref), [`set_obsrules!`](@ref).
"""
has_obsrules(c::ComponentModel) = has_metadata(c, :obsrules)
has_obsrules(nw::Network, idx::VCIndex) = has_obsrules(getcomp(nw, idx))
has_obsrules(nw::Network, idx::ECIndex) = has_obsrules(getcomp(nw, idx))

"""
    get_obsrules(c::ComponentModel)
    get_obsrules(nw::Network, idx::Union{VIndex,EIndex})

Gets the component's observed/output [`ResolutionRule`](@ref)s, or an *empty* vector if it has
none, so callers do not have to branch on [`has_obsrules`](@ref).

See also: [`has_obsrules`](@ref), [`set_obsrules!`](@ref).
"""
function get_obsrules(c::ComponentModel)
    has_obsrules(c) ? get_metadata(c, :obsrules)::Vector{ResolutionRule} : ResolutionRule[]
end
get_obsrules(nw::Network, idx::VCIndex) = get_obsrules(getcomp(nw, idx))
get_obsrules(nw::Network, idx::ECIndex) = get_obsrules(getcomp(nw, idx))

"""
    set_obsrules!(c::ComponentModel, rules)

Sets the observed/output [`ResolutionRule`](@ref)s of the component, overwriting any existing
ones. Called by the ModelingToolkit extension at component compile time.

See also: [`has_obsrules`](@ref), [`get_obsrules`](@ref).
"""
set_obsrules!(c::ComponentModel, rules) =
    set_metadata!(c, :obsrules, collect(ResolutionRule, rules))


# generate methods and docstrings for position and marker
for md in [:position, :marker]
    fname_has = Symbol(:has_, md)
    fname_get = Symbol(:get_, md)
    fname_set = Symbol(:set_, md, :!)
    @eval begin
        """
            has_$($(QuoteNode(md)))(v::VertexModel)
            has_$($(QuoteNode(md)))(nw::Network, vidx::VIndex)

        Checks if vertex `v` has `$($(QuoteNode(md)))` metadata.

        See also: [`get_$($(QuoteNode(md)))`](@ref), [`set_$($(QuoteNode(md)))!`](@ref).
        """
        $fname_has(c::VertexModel) = has_metadata(c, $(QuoteNode(md)))
        $fname_has(nw::Network, idx::VCIndex) = $fname_has(getcomp(nw, idx))

        """
            get_$($(QuoteNode(md)))(v::VertexModel)
            get_$($(QuoteNode(md)))(nw::Network, vidx::VIndex)

        Returns the `$($(QuoteNode(md)))` metadata of vertex `v`. Might error if not present.

        See also: [`has_$($(QuoteNode(md)))`](@ref), [`set_$($(QuoteNode(md)))!`](@ref).
        """
        $fname_get(c::VertexModel) = get_metadata(c, $(QuoteNode(md)))
        $fname_get(nw::Network, idx::VCIndex) = $fname_get(getcomp(nw, idx))

        """
            set_$($(QuoteNode(md)))!(v::VertexModel, val)
            set_$($(QuoteNode(md)))!(nw::Network, vidx::VIndex, val)

        Sets the `$($(QuoteNode(md)))` metadata of vertex `v` to `val`.

        See also: [`has_$($(QuoteNode(md)))`](@ref), [`get_$($(QuoteNode(md)))`](@ref).
        """
        $fname_set(c::VertexModel, val) = set_metadata!(c, $(QuoteNode(md)), val)
        $fname_set(nw::Network, idx::VCIndex, val) = $fname_set(getcomp(nw, idx), val)
    end
end

####
#### Extract initial state from component
####
"""
    get_initial_state(c::ComponentModel, [state=get_defaults_or_inits_dict(c)], syms; missing_val=nothing)
    get_initial_state(nw::Network, sni::SymbolicIndex; missing_val=nothing)

Returns the initial state for `syms` (single symbol or vector) of the component model `c`.
Returns `missing_val` if the symbol is not initialized. Also works for observed symbols.

See also: [`dump_initial_state`](@ref).
"""
get_initial_state(c::ComponentModel, state, s::Symbol; kw...) = only(get_initial_state(c, state, (s,); kw...))
get_initial_state(c::ComponentModel, s::Symbol; kw...) = only(get_initial_state(c, (s,); kw...))
function get_initial_state(cf::ComponentModel, syms; kw...)
    get_initial_state(cf, get_defaults_or_inits_dict(cf), syms; kw...)
end
function get_initial_state(cf::ComponentModel, state, syms; missing_val=nothing, t=NaN)
    obsbuf = if any(in(syms), obssym(cf))
        _get_component_observed(cf, state; t)
    else
        nothing
    end
    ret = Vector{Union{Float64, typeof(missing_val)}}(undef, length(syms))
    for (i, sym) in enumerate(syms)
        if (idx = findfirst(isequal(sym), obssym(cf))) !== nothing
            obs = obsbuf[idx]
            ret[i] = isnan(obs) ? missing_val : obs
        else haskey(state, sym)
            ret[i] = get(state, sym, missing_val)
        end
    end
    ret
end
get_initial_state(nw::Network, sni; kw...) = get_initial_state(getcomp(nw, sni), sni.subidx; kw...)

function _get_component_observed(cf, state=get_defaults_or_inits_dict(cf); t=NaN)
    obs = Vector{Float64}(undef, length(obssym(cf)))
    if isempty(obs)
        # no observables, no obsf to call
    elseif !hasinsym(cf)
        # without names for the inputs there are no values to call the obsf with
        fill!(obs, NaN)
    else
        u = get.(Ref(state), sym(cf), NaN)
        p = get.(Ref(state), psym(cf), NaN)
        if cf isa EdgeModel
            src = get.(Ref(state), insym(cf).src, NaN)
            dst = get.(Ref(state), insym(cf).dst, NaN)
            obsf(cf)(obs, u, src, dst, p, t)
        else
            ins = get.(Ref(state), insym(cf), NaN)
            obsf(cf)(obs, u, ins, p, t)
        end
    end
    obs
end

"""
    dump_initial_state([IO=stdout], cf::ComponentModel,
                       [defaults=nothing], [inits=nothing], [guesses=nothing], [bounds=nothing];
                       sigdigits=5, p=true, obs=true)

Prints the initial state of the component model `cf` to `IO` (defaults to stdout). Optionally
contains parameters and observed.

The dicts which are `nothing` are read from the metadata of `cf`. If neither `defaults` nor
`inits` is given, the values of the init snapshot (see [`initialize_component!`](@ref)) are
shown ahead of them.

See also: [`get_initial_state`](@ref) and [`dump_state`](@ref).
"""
dump_initial_state(cf::ComponentModel, args...; kwargs...) = dump_initial_state(stdout, cf, args...; kwargs...)
function dump_initial_state(io, cf::ComponentModel,
                            defaults=nothing,
                            inits=nothing,
                            guesses=nothing,
                            bounds=nothing;
                            sigdigits=5, p=true, obs=true)
    # values passed by the caller are shown as they are, without the snapshot
    if isnothing(defaults) && isnothing(inits)
        snapshot = something(init_snapshot(cf), Dict{Symbol,Float64}())
    else
        snapshot = Dict{Symbol,Float64}()
    end
    defaults = something(defaults, get_defaults_dict(cf))
    inits    = something(inits, get_inits_dict(cf))
    guesses  = something(guesses, get_guesses_dict(cf))
    bounds   = something(bounds, get_bounds_dict(cf))
    dicts = (; defaults, inits, guesses, bounds, snapshot)
    lns = AnnotatedString[]
    symidx  = _append_states!(lns, cf, sort(sym(cf)), dicts; sigdigits)
    psymidx = _append_states!(lns, cf, sort(psym(cf)), dicts; sigdigits)
    _insym = hasinsym(cf) ? sort(insym_flat(cf)) : Symbol[]
    insymidx = _append_states!(lns, cf, _insym, dicts; sigdigits)
    outsymidx = _append_states!(lns, cf, sort(outsym_flat(cf)), dicts; sigdigits)

    obsidx = _append_observed!(lns, cf, dicts; sigdigits)
    aligned = align_strings(lns)

    printstyled(io, "Inputs:\n", bold=true)
    _printlines(io, aligned, insymidx)
    printstyled(io, "States:\n", bold=true)
    _printlines(io, aligned, symidx)
    printstyled(io, "Outputs:\n", bold=true)
    _printlines(io, aligned, outsymidx)
    if p
        printstyled(io, "Parameters:\n", bold=true)
        _printlines(io, aligned, psymidx)
    end
    if obs && !isempty(obssym(cf))
        if length(obsidx) == 0
            printstyled(io, "$(length(obssym(cf))) Observed symbols uninitialized.", bold=true)
        elseif length(obsidx) == length(obssym(cf))
            printstyled(io, "Observed:\n", bold=true)
        else
            diff = length(obssym(cf)) - length(obsidx)
            printstyled(io, "Observed ($diff additional uninitialized):\n", bold=true)
        end
        _printlines(io, aligned, obsidx; newline=false)
    end
end
function _append_states!(lns, cf, syms, dicts; sigdigits)
    # a symbol in the init snapshot shows the snapshot value, in the color of its kind
    snapshot = dicts.snapshot
    fidx = length(lns)+1
    for sym in syms
        str = "  &"
        if is_unused(cf, sym)
            str *= styled"{gray:$(string(sym)) (unused)}"
        else
            str *= string(sym)
        end
        str *= " &&= "
        if haskey(dicts.defaults, sym)
            val = get(snapshot, sym, dicts.defaults[sym])
            val_str = str_significant(val; sigdigits, phantom_minus=true)
            str *= styled"{blue:$(val_str)}"
        elseif haskey(snapshot, sym) || haskey(dicts.inits, sym)
            val = haskey(snapshot, sym) ? snapshot[sym] : dicts.inits[sym]
            val_str = str_significant(val; sigdigits, phantom_minus=true)
            str *= styled"{yellow:$(val_str)}"
        else
            val = nothing
            str *= styled"{red: uninitialized}"
        end
        str *= "&&"
        if haskey(dicts.guesses, sym)
            guess = str_significant(dicts.guesses[sym]; sigdigits, phantom_minus=true)
            str *= " (guess $guess)"
        end
        str *= "&&"
        if haskey(dicts.bounds, sym)
            lb, ub = dicts.bounds[sym]
            if isnothing(val) || bounds_satisfied(val, (lb, ub))
                str *= " (bounds $lb..$ub)"
            else
                str *= styled" {red:(bounds $lb..$ub not satisfied)}"
            end
        end
        push!(lns, str)
    end
    fidx:length(lns)
end
function _append_observed!(lns, cf, dicts; sigdigits)
    fidx = length(lns)+1
    syms = obssym(cf)
    state = merge(dicts.inits, dicts.defaults, dicts.snapshot)
    obs = _get_component_observed(cf, state)
    perm = sortperm(syms)
    for (sym, val) in zip(syms[perm], obs[perm])
        isnan(val) && continue
        str = "  &" * string(sym) * " &&= " * str_significant(val; sigdigits, phantom_minus=true)
        str *= "&& &&"
        if haskey(dicts.bounds, sym)
            lb, ub = dicts.bounds[sym]
            if bounds_satisfied(val, (lb, ub))
                str *= " (bounds $lb..$ub)"
            else
                str *= styled" {red:(bounds $lb..$ub not satisfied)}"
            end
        end
        push!(lns, str)
    end
    fidx:length(lns)
end
function _printlines(io, aligned, range; newline=true)
    lines = @views aligned[range]
    for i in eachindex(lines)
        if newline == false && i == lastindex(lines)
            print(io, lines[i])
        else
            println(io, lines[i])
        end
    end
end

"""
    dump_state([IO=stdout], sol, t, idx; sigdigits=3)

Takes a Network solution `sol` and prints the state at `t` as well as the initial
state of the specified component model to `IO` (defaults to `stdout`).

`idx` must be a valid component index, i.e. `VIndex` or `EIndex` without symbol specification.

    dump_state(sol, 1.0, VIndex(4))
    dump_state(sol, 1.0, EIndex(2))

See also: [`dump_initial_state`](@ref).
"""
dump_state(sol, t, idx; kwargs...) = dump_state(stdout, sol, t, idx; kwargs...)
function dump_state(io, sol, t, idx; sigdigits=3)
    cf = extract_nw(sol)[idx]
    _sym = sort(sym(cf))
    _outsym = sort(outsym_flat(cf))
    _insym = hasinsym(cf) ? sort(insym_flat(cf)) : Symbol[]
    _psym = sort(psym(cf))
    _obssym = sort(obssym(cf))

    groups = [("Outputs", _outsym), ("States", _sym), ("Inputs", _insym), ("Parameters", _psym), ("Observables", _obssym)]
    filter!(g -> !isempty(g[2]), groups)
    allsym = reduce(vcat, g[2] for g in groups)
    nwidxs = idxtype(idx).(idx.compidx, allsym)
    # `sol(tvals; idxs=...)` returns a 2D DiffEqArray; since RecursiveArrayTools 4 makes it
    # `<: AbstractArray`, destructuring iterates scalars column-major, so index `.u` explicitly
    # to recover the per-timepoint value vectors.
    _interp = sol([sol.t[begin], t]; idxs=nwidxs)
    u0s, uts = _interp.u[1], _interp.u[2]
    guesses = [has_guess(cf, sym) ? get_guess(cf, sym) : nothing for sym in allsym]
    inits = [has_init(cf, sym) ? get_init(cf, sym) : nothing for sym in allsym]
    defaults = [has_default(cf, sym) ? get_default(cf, sym) : nothing for sym in allsym]
    # a symbol in the init snapshot shows the snapshot value, in the color of its kind
    snapvals = [_snapshot_value(cf, sym) for sym in allsym]

    t_str = str_significant(t; sigdigits)
    t0_str = str_significant(sol.t[begin]; sigdigits)
    strings = AnnotatedString[styled"{bold:& &&  t=$t_str &&  t=$t0_str &&  Default/Init}"]
    for (sym, g, d, i, sv, u0, ut) in zip(allsym, guesses, defaults, inits, snapvals, u0s, uts)
        if !isnothing(sv)
            d = isnothing(d) ? nothing : sv
            i = sv
        end
        buf = AnnotatedIOBuffer()
        print(buf, " &"*string(sym)*" && ")

        if !isnothing(ut)
            print(buf, str_significant(ut; sigdigits, phantom_minus=true))
        end
        print(buf, " && ")

        if !isnothing(u0)
            print(buf, str_significant(u0; sigdigits, phantom_minus=true))
        end
        print(buf, " && ")

        if !isnothing(d)
            print(buf, str_significant(d; sigdigits, phantom_minus=true))
        elseif !isnothing(i)
            ival = str_significant(i; sigdigits, phantom_minus=true)
            print(buf, styled"{blue: $ival}")
            if !isnothing(g)
                gval = str_significant(g; sigdigits, phantom_minus=true)
                print(buf, " (from $gval)")
            end
        end

        s = read(seekstart(buf), AnnotatedString)
        push!(strings, s)
    end
    aligned = align_strings(strings)

    let i = 2
        println(io, aligned[1])
        for (label, syms) in groups
            println(io, styled"{bold:$label}")
            for sym in syms
                println(io, aligned[i])
                i += 1
            end
        end
    end
end


####
#### Metadata Accessors through Network
####
function aliased_changed(nw::Network; warn=true)
    vchanged = _has_changed_hash(nw.im.aliased_vertexms)
    echanged = _has_changed_hash(nw.im.aliased_edgems)
    changed = vchanged || echanged
    if changed && warn
        s = if vchanged && echanged
            "vertices and edges"
        elseif vchanged
            "vertices"
        else
            "edges"
        end
        @warn """
        The metadata of at least one of your aliased $s changed! Proceed with caution!

        Some edgem/vertexm provided to to the `Network` constructor alias eachother.
        Which means, the Network object references the same component model in
        multiple places. Thus, metadata changes (such as changing of default values or
        component initialization) will be reflected in multiple components. To prevent
        this use the `dealias=true` keyword or manualy `copy` edge/vertex models
        before creating the network.
        """
    end
    changed
end
function _has_changed_hash(aliased_cfs)
    isempty(aliased_cfs) && return false
    changed = false
    for (k, v) in aliased_cfs
        if hash(k) != v.hash
            changed = true
            break
        end
    end
    changed
end


function describe_vertices end
function describe_edges end

"""
    free_p(cf::ComponentModel)
    free_p(nw::Network)

Returns the "free" parameters of the given system.

On a component these are the parameters the initialization solves for, i.e. those without a
default. This does not depend on whether the component is initialized.

On a network this is a check for parameters still without a value in `NWState(nw)`, i.e. what
the componentwise init missed. After [`initialize_componentwise!`](@ref) it should be empty.

See also: [`free_u`](@ref), [`has_default`](@ref), [`set_default!`](@ref)
"""
function free_p(cf::NetworkDynamics.ComponentModel)
    return filter(p -> !NetworkDynamics.has_default(cf, p), NetworkDynamics.psym(cf))
end
function free_p(nw::Network)
    vals = pflat(NWState(nw))
    [s for (s, v) in zip(SII.parameter_symbols(nw), vals) if isnan(v)]
end

"""
    free_u(cf::ComponentModel)
    free_u(nw::Network)

Returns the "free" variables/states of the given system.

On a component these are the states the initialization solves for, i.e. those without a
default. This does not depend on whether the component is initialized.

On a network this is a check for states still without a value in `NWState(nw)`, i.e. what the
componentwise init missed. After [`initialize_componentwise!`](@ref) it should be empty.

See also: [`free_p`](@ref), [`has_default`](@ref), [`set_default!`](@ref)
"""
function free_u(cf::NetworkDynamics.ComponentModel)
    return filter(u -> !NetworkDynamics.has_default(cf, u), NetworkDynamics.sym(cf))
end
function free_u(nw::Network)
    vals = uflat(NWState(nw))
    [s for (s, v) in zip(SII.variable_symbols(nw), vals) if isnan(v)]
end
