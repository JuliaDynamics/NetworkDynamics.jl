# AbstractTrees.TreeCharSet("├", "└","┌" "│", "─", "⋮", " ⇒ ")

# overload to reduce excessive printing
function Base.show(io::IO, @nospecialize(nw::Network))
    nvert, vertword = maybe_plural(nv(nw.im.g), "vertex", "vertices")
    nedge, edgeword = maybe_plural(ne(nw.im.g), "edge")
    print(io, "Network($nvert $vertword, $nedge $edgeword)")
end

function Base.show(io::IO, ::MIME"text/plain", @nospecialize(nw::Network))
    aliased_changed(nw, warn=true)
    compact = get(io, :compact, false)::Bool
    nvert, vertword = maybe_plural(nv(nw.im.g), "vertex", "vertices")
    nedge, edgeword = maybe_plural(ne(nw.im.g), "edge")
    if compact
        print(io, "Network ($nvert $vertword, $nedge $edgeword)")
    else
        print(io, "Network")
        num, word = maybe_plural(dim(nw), "state")
        print(io, " with $num $word")
        num, word = maybe_plural(pdim(nw), "parameter")
        print(io, " and $num $word")
        num, word = maybe_plural(length(nw.vertexbatches), "type")
        print(io, "\n ├─ $nvert $vertword ($num unique $word)")
        num, word = maybe_plural(length(nw.layer.edgebatches), "type")
        print(io, "\n └─ $nedge $edgeword ($num unique $word)")
        print(io, "\nEdge-Aggregation using ")
        print(io, nw.layer.aggregator)
        # print(io, "\n ├─ vertex output dimension: $(nw.im.vdepth)")
        # print(io, "\n └─   edge output dimension: $(nw.im.edepth)")

        if !isnothing(nw.jac_prototype)
            jac = nw.jac_prototype
            density = SparseArrays.nnz(jac) / dim(nw)^2
            print(io, "\nJacobian prototype defined: ")
            printstyled(io, round(density*100, digits=2), "% nonzeros", color=:blue)
        end

        Ncb = length(wrap_component_callbacks(nw))
        if Ncb ≥ 1
            ncbvert = mapreduce(has_callback, +, nw.im.vertexm)
            ncbedge = mapreduce(has_callback, +, nw.im.edgem)
            _, setword = maybe_plural(Ncb, "callback set")
            _, cbvertword = maybe_plural(ncbvert, "vertex", "vertices")
            _, cbedgeword = maybe_plural(ncbedge, "edge")
            print(io, "\n$Ncb $setword across $ncbvert $cbvertword and $ncbedge $cbedgeword")
        end
    end
end

Base.show(io::IO, s::NaiveAggregator) = print(io, "NaiveAggregator($(repr(s.f)))")
Base.show(io::IO, s::KAAggregator) = print(io, "KAAggregator($(repr(s.f)))")
Base.show(io::IO, s::SequentialAggregator) = print(io, "SequentialAggregator($(repr(s.f)))")
Base.show(io::IO, s::PolyesterAggregator) = print(io, "PolyesterAggregator($(repr(s.f)))")

function Base.show(io::IO, mime::MIME"text/plain", c::ComponentModel)
    type = string(typeof(c))
    print(io, type, styled" {NetworkDynamics_name::$(c.name)}")
    print(io, styled" {NetworkDynamics_fftype:$(fftype(c))}")
    if has_graphelement(c)
        ge = get_graphelement(c)
        if c isa VertexModel
            print(io, " @ Vertex $ge")
        else
            print(io, " @ Edge $(ge.src)=>$(ge.dst)")
        end
    end
    # if shown in set context, only print single line
    io isa IOContext && haskey(io.dict, :SHOWN_SET) && return

    styling = Dict{Int,Symbol}()

    print_states_params(io, c, styling)

    # special known metadata of PowerDynamics
    if has_metadata(c, :pfmodel)
        pfm = get_metadata(c, :pfmodel)
        printstyled(io, "\nPowerflow: ", color=:blue, bold=true)
        if pfm isa ComponentModel
            print(io, ":", pfm.name)
            pdim(pfm) > 0 && print(io, styled" with $(stylesymbolarray(pfm.psym, _pdef(pfm), _pguess(pfm)))")
        else
            show(IOContext(io, :compact => true), pfm)
        end
    end
end
# enable compact printing in lists of component models
# this is only for inline print like VertexModel[...]
function Base.show(io::IO, c::ComponentModel)
    type = string(typeof(c))
    print(io, type, styled" {NetworkDynamics_name::$(c.name)}")
    if has_graphelement(c)
        ge = get_graphelement(c)
        if c isa VertexModel
            print(io, " @ Vertex $ge")
        else
            print(io, " @ Edge $(ge.src)=>$(ge.dst)")
        end
    end
end

function print_states_params(io, @nospecialize(c::ComponentModel), styling)
    info = AnnotatedString{String}[]

    if hasinsym(c)
        push!(info, _inout_string(c, insym, "input"))
    end

    num, word = maybe_plural(dim(c), "state")
    push!(info, styled"$num &$word: &&$(stylesymbolarray(c.sym, _def(c), _guess(c), styling))")

    if hasproperty(c, :mass_matrix) && c.mass_matrix != LinearAlgebra.I
        if LinearAlgebra.isdiag(c.mass_matrix) && !(c.mass_matrix isa UniformScaling)
            info[end] *= "\n&with diagonal mass matrix $(LinearAlgebra.diag(c.mass_matrix))"
        else
            info[end] *= "\n&with mass matrix $(c.mass_matrix)"
        end
    end

    push!(info, _inout_string(c, outsym, "output"))

    num, word = maybe_plural(pdim(c), "param")
    pdim(c) > 0 && push!(info, styled"$num &$word: &&$(stylesymbolarray(c.psym, _pdef(c), _pguess(c)))")

    _push_default_from_info!(info, c)

    if has_external_input(c)
        num = extdim(c)
        arr = match(r"(\[.*\])", repr(extin(c)))[1]
        push!(info, styled"$num &ext in: &&$arr")
    end

    _push_cluster_info!(info, c, _collect_formulalike(c, :guessformula), "GuessFormula", "guesses")

    _push_cluster_info!(info, c, _init_formulalike(c), "InitFormula", "initializes")

    if has_initconstraint(c)
        constraints = get_initconstraints(c)
        total_eqs = sum(constraint.dim for constraint in constraints)
        num, word = maybe_plural(total_eqs, "eq.", "eqs.")
        all_syms = unique(reduce(vcat, [constraint.sym for constraint in constraints]))
        constraint_word = length(constraints) == 1 ? "constraint" : "constraints"
        str = "$num &add. init $word from $(length(constraints)) $constraint_word for $(all_syms)"
        push!(info, str)
    end

    # PowerDynamics metadata display
    if has_metadata(c, :pfinitconstraint)
        constraints = get_metadata(c, :pfinitconstraint)
        constraints_tuple = constraints isa Union{Tuple,AbstractVector} ? constraints : (constraints,)
        total_eqs = sum(constraint.dim for constraint in constraints_tuple)
        num, word = maybe_plural(total_eqs, "add. pf init eq.", "add. pf init eqs.")
        constraint_word = length(constraints_tuple) == 1 ? "constraint" : "constraints"
        all_syms = unique(reduce(vcat, [constraint.sym for constraint in constraints_tuple]))
        all_pfsyms = unique(reduce(vcat, [constraint.pfsym for constraint in constraints_tuple]))
        str = "$num &add. $word from $(length(constraints_tuple)) $constraint_word for $(all_syms) using @pf($(all_pfsyms))"
        push!(info, str)
    end

    if has_callback(c)
        cbs = get_callbacks(c)
        num, word = maybe_plural(length(cbs), "callback")
        str = ""
        str *= styled"$num &$word: &&$(shortrepr(first(cbs)))"
        for cb in Iterators.drop(cbs, 1)
            str *= styled"\n&&&$(shortrepr(cb))"
        end
        push!(info, str)
    end

    print_treelike(io, align_strings(info))
end

# Summarize a component's formulas as one line per dataflow cluster. Listing every symbol a
# formula sets is unreadable on deeply nested components, so a cluster reports only how many
# variables it pins and which seeds it pins them from.
function _push_cluster_info!(info, @nospecialize(c::ComponentModel), formulas, label, verb)
    isempty(formulas) && return
    lines = _cluster_lines(c, formulas, verb)
    num, word = maybe_plural(length(lines), "$label cluster")
    # the header ends its line, so the long label stays out of the column shared with the
    # state/param rows instead of padding all of them out to its width
    str = styled"$num &$word:"
    for l in lines
        str *= styled"\n&$l"
    end
    push!(info, str)
    return
end

function _cluster_lines(@nospecialize(c::ComponentModel), formulas, verb)
    am = get_aliasmap(c)
    # observables this group of formulas writes. Guess formulas run after the init stage, so
    # they also see whatever the init formulas wrote.
    pinned = _written_obssyms(c, formulas, am)
    if any(f -> f isa GuessFormula, formulas)
        pinned = pinned ∪ _written_obssyms(c, _init_formulalike(c), am)
    end
    ios = [_formula_io(c, f, am, pinned) for f in formulas]
    total = _num_init_variables(c, ios)

    map(_cluster_indices(ios)) do idxs
        writes = union(Symbol[], (ios[i].writes for i in idxs)...)
        reads = union(Symbol[], (ios[i].reads for i in idxs)...)
        # what the cluster consumes without producing it itself
        seeds = setdiff(reads, writes)
        # a parameter which already carries a value is not news; it would only pad the list
        set_params = filter(s -> s in psym(c) && has_default_or_init(c, s), seeds)
        # powerflow seeds live in another namespace, so they go last rather than sorting into
        # the component symbols
        pfseeds = union(Symbol[], (ios[i].seeds for i in idxs)...)
        shown = vcat(sort!(collect(setdiff(seeds, set_params))), sort!(collect(pfseeds)))

        seedstr = join(shown, ", ")
        if !isempty(set_params)
            num, word = maybe_plural(length(set_params), "already set param")
            # the `+` joins the named seeds to the elided ones; with nothing to join to it
            # would read as a stray operator
            seedstr *= isempty(shown) ? "$num $word" : " + $num $word"
        end
        # pinned observables are dataflow nodes, not variables to determine — count them
        # separately so the fraction stays "variables set / variables to set"
        pins = intersect(writes, pinned)
        pinstr = isempty(pins) ? "" : " (via $(length(pins)) pinned obs)"
        "explicitly $verb $(length(writes) - length(pins))/$total variables$pinstr from seeds [$seedstr]"
    end
end

# How many variables the initialization has to determine, i.e. what the cluster counts are a
# fraction of. Inputs are excluded — the network supplies them — and a symbol already pinned by
# a default is not up for determination. A formula output counts even when it does carry a
# default, since applying the formula overwrites it.
function _num_init_variables(@nospecialize(c::ComponentModel), ios)
    # a promoted output is a state and an output under the same name; count it once
    candidates = unique!(vcat(sym(c), psym(c), outsym_flat(c)))
    free = Set(s for s in candidates if !has_default_or_init(c, s))
    for io in ios
        union!(free, intersect(io.writes, candidates))
    end
    length(free)
end

# What a formula writes and reads, as plain symbol lists. Reads are traced back to the symbols
# that ultimately feed them, so a cluster is listed by its actual seeds rather than by whichever
# observables the formula happens to mention.
function _formula_io(@nospecialize(c::ComponentModel), @nospecialize(f), am, pinned=Set{Symbol}())
    writes = unique!([canonicalize(am, s) for s in f.outsym])
    reads = _trace_to_roots(c, [canonicalize(am, s) for s in f.sym], pinned)
    (; writes, reads, seeds=_lazy_seeds(f))
end

# The backwards walk. It stops wherever a value could actually sit: a settable symbol, one of the
# `frontier` observables, or something no rule computes at all.
#
# For display only, so it is sloppier than the executor: if several rules write one observable it
# simply takes all of their inputs.
function _trace_to_roots(@nospecialize(c::ComponentModel), syms, frontier)
    writers = Dict{Symbol,Vector{Int}}()
    rules = get_obsrules(c)
    for (i, r) in enumerate(rules), s in r.outsym
        push!(get!(writers, s, Int[]), i)
    end

    settable = settable_symbols(c)
    roots = Symbol[]
    seen = Set{Symbol}()
    queue = collect(Symbol, syms)
    while !isempty(queue)
        s = popfirst!(queue)
        s ∈ seen && continue
        push!(seen, s)
        if s ∈ settable || s ∈ frontier || !haskey(writers, s)
            push!(roots, s)
            continue
        end
        for i in writers[s], x in rules[i].sym
            push!(queue, x)
        end
    end
    roots
end

# Observables a set of formulas writes, canonically named. These have no slot of their own, the
# initialization does not solve for them.
function _written_obssyms(@nospecialize(c::ComponentModel), formulas, am)
    settable = settable_symbols(c)
    obs = obssym(c)
    Set(s for f in formulas for s in (canonicalize(am, x) for x in f.outsym)
        if s ∈ obs && s ∉ settable)
end

# PowerDynamics' PFInitFormulas read, besides component symbols, variables of the solved
# powerflow model, which they carry in a `pfsym` field and which are always available by the
# time the formula runs. ND does not know the type, but the field is a stable convention:
# treat those as seeds of their own, spelled the way the user wrote them (`@pf(:x)`). Naming
# them as symbols keeps the seed set homogeneous; they cannot collide with component symbols.
_lazy_seeds(@nospecialize(f)) = hasproperty(f, :pfsym) ? [Symbol("@pf(:$s)") for s in f.pfsym] : Symbol[]

# Formulas belong to one cluster when they form a connected dataflow island, i.e. one's
# output feeds another's input. Undirected connectivity is enough: the point is to attribute a
# set of initialized variables to the seeds it ultimately came from, in either direction.
function _cluster_indices(ios)
    g = SimpleGraph(length(ios))
    for i in eachindex(ios), j in eachindex(ios)
        i == j && continue
        isdisjoint(ios[i].writes, ios[j].reads) || add_edge!(g, i, j)
    end
    Graphs.connected_components(g)
end

function _collect_formulalike(@nospecialize(c::ComponentModel), key)
    has_metadata(c, key) || return Any[]
    f = get_metadata(c, key)
    collect(Any, f isa Union{Tuple,AbstractVector} ? f : (f,))
end

# PowerDynamics' PFInitFormulas act on the same defaults as the plain InitFormulas and
# participate in the same dataflow, so they are analyzed together instead of getting a
# section of their own.
_init_formulalike(@nospecialize(c::ComponentModel)) =
    vcat(_collect_formulalike(c, :initformula), _collect_formulalike(c, :pfinitformula))

function _inout_string(c::VertexModel, f, name)
    sym = f(c)
    num, word = maybe_plural(length(sym), name)
    defs = get_defaults_or_inits(c, sym)
    guesses = get_guesses(c, sym)
    styled"$num &$word: &&$(stylesymbolarray(sym, defs, guesses))"
end
function _inout_string(c::EdgeModel, f, name)
    sym = f(c)
    word = name*"s"
    srcnum = length(sym.src)
    dstnum = length(sym.dst)
    srcdefs = get_defaults_or_inits(c, sym.src)
    dstdefs = get_defaults_or_inits(c, sym.dst)
    srcguesses = get_guesses(c, sym.src)
    dstguesses = get_guesses(c, sym.dst)
    styled"$srcnum/$dstnum &$word: &&src=&$(stylesymbolarray(sym.src, srcdefs, srcguesses)) \
            dst=$(stylesymbolarray(sym.dst, dstdefs, dstguesses))"
end
# Surface `default_from` declarations in the component's param listing (display-only): each
# marked parameter shows the neighbor it weakly copies from, e.g. `:S_b ← src busbar₊S_b`.
function _push_default_from_info!(info, @nospecialize(c::ComponentModel))
    marked = [(p, get_default_from(c, p)) for p in psym(c) if has_default_from(c, p)]
    isempty(marked) && return
    # `default_from` is always a `(scope, srcsym)` tuple (cross-component)
    parts = [":$p ← $scope $srcsym" for (p, (scope, srcsym)) in marked]
    num, word = maybe_plural(length(marked), "param")
    push!(info, styled"$num &$word default_from: &&$(join(parts, \", \"))")
end
function _def(c::ComponentModel)::Vector{Union{Nothing,Float64}}
    map(c.sym) do s
        has_default_or_init(c, s) ? get_default_or_init(c, s) : nothing
    end
end
function _guess(c::ComponentModel)::Vector{Union{Nothing,Float64}}
    map(c.sym) do s
        has_guess(c, s) ? get_guess(c, s) : nothing
    end
end
function _pdef(c::ComponentModel)::Vector{Union{Nothing,Float64}}
    map(c.psym) do s
        has_default_or_init(c, s) ? get_default_or_init(c, s) : nothing
    end
end
function _pguess(c::ComponentModel)::Vector{Union{Nothing,Float64}}
    map(c.psym) do s
        has_guess(c, s) ? get_guess(c, s) : nothing
    end
end

function stylesymbolarray(syms, defaults, guesses, symstyles=Dict{Int,Symbol}())
    @assert length(syms) == length(defaults)
    ret = "["
    for (i, sym, default, guess) in zip(1:length(syms), syms, defaults, guesses)
        style = get(symstyles, i, :default)
        ret = ret * styled"{$style:$(string(sym))}"
        if !isnothing(default)
            _str = str_significant(default; sigdigits=5)
            ret = ret * styled"{NetworkDynamics_defaultval:=$(_str)}"
        elseif !isnothing(guess)
            _str = str_significant(guess; sigdigits=5)
            ret = ret * styled"{NetworkDynamics_guessval:≈$(_str)}"
        end
        if i < length(syms)
            ret = ret * ", "
        end
    end
    ret = ret * "]"
end

function Base.show(io::IO, idx::VIndex)
    print(io, "VIndex(", repr_colon(idx.compidx), ", ", repr_colon(idx.subidx), ")")
end
function Base.show(io::IO, idx::EIndex)
    print(io, "EIndex(", repr_colon(idx.compidx), ", ", repr_colon(idx.subidx), ")")
end
function Base.show(io::IO, idx::VIndex{<:Any,Nothing})
    print(io, "VIndex(", repr_colon(idx.compidx), ")")
end
function Base.show(io::IO, idx::EIndex{<:Any,Nothing})
    print(io, "EIndex(", repr_colon(idx.compidx), ")")
end
Base.show(io::IO, idx::ParamIdx) = print(io, "ParamIdx(", repr_colon(idx.idx), ")")
Base.show(io::IO, idx::StateIdx) = print(io, "StateIdx(", repr_colon(idx.idx), ")")
repr_colon(::Colon) = ":"
repr_colon(x) = repr(x)

function Base.show(io::IO, mime::MIME"text/plain", @nospecialize(s::FrozenNWState))
    ioc = IOContext(io, :compact => true)
    print(io, "FrozenNWState{$(typeof(s.uflat))} at t = ", s.t, " of ")
    show(ioc, mime, s.nw)
end

function Base.show(io::IO, mime::MIME"text/plain", @nospecialize(s::NWState))
    ioc = IOContext(io, :compact => true)
    if get(io, :limit, true)::Bool
        dsize = get(io, :displaysize, displaysize(io))::Tuple{Int,Int}
        rowmax = dsize[1] - 8
    else
        rowmax = typemax(Int)
    end

    print(io, "NWState{$(typeof(uflat(s)))} of ")
    show(ioc, mime, s.nw)

    if isempty(s.uflat) > 0
       print(io, "\n u = ", s.uflat)
    else
        strvec = map(SII.variable_symbols(s.nw), eachindex(s.uflat)) do sym, i
            buf = AnnotatedIOBuffer()
            print(buf, "&")
            show(buf, mime, sym)
            print(buf, " &&=> ")
            @allowscalar if isassigned(s.uflat, i)
                show(buf, mime, s.uflat[i])
            else
                print(buf, "#undef")
            end
            read(seekstart(buf), AnnotatedString)
        end
        print_treelike(io, align_strings(strvec); prefix="  ", rowmax)
    end

    buf = IOContext(AnnotatedIOBuffer(), :compact=>true, :limit=>true)
    print(buf, "\n p = ")
    show(buf, mime, s.p)
    print(buf, "\n t = ")
    show(buf, mime, s.t)
    str = read(seekstart(buf.io), AnnotatedString)
    if !isnothing(dim)
        print(io, styled"{NetworkDynamics_inactive:$str}")
    else
        print(io, str)
    end
end

function Base.show(io::IO, mime::MIME"text/plain", @nospecialize(p::NWParameter))
    compact = get(io, :compact, false)::Bool
    if get(io, :limit, true)::Bool
        dsize = get(io, :displaysize, displaysize(io))::Tuple{Int,Int}
        rowmax = dsize[1] - 5
    else
        rowmax = typemax(Int)
    end

    if compact
        print(io, "NWParameter(")
        show(io, p.pflat)
        print(io, ")")
    else
        ioc = IOContext(io, :compact => true)
        print(io, "NWParameter{$(typeof(pflat(p)))} of ")
        show(ioc, mime, p.nw)

        @allowscalar strvec = map(SII.parameter_symbols(p.nw), eachindex(p.pflat)) do sym, i
            buf = AnnotatedIOBuffer()
            print(buf, "&")
            show(buf, mime, sym)
            print(buf, " &&=> ")
            if isassigned(p.pflat, i)
                show(buf, mime, p.pflat[i])
            else
                print(buf, "#undef")
            end
            read(seekstart(buf), AnnotatedString)
        end
        print_treelike(io, align_strings(strvec); prefix="  ", rowmax)
    end
end

function Base.show(io::IO, mime::MIME"text/plain", fp::FilteringProxy)
    printstyled(io, "FilteringProxy"; bold=true)
    print(io, " for ")
    if fp.data isa NWState
        print(io, "NWState()")
    elseif fp.data isa NWParameter
        print(io, "NWParameter()")
    elseif fp.data isa FrozenNWState
        print(io, "FrozenNWState()")
    else
        print(io, repr(typeof(fp.data)))
    end

    print(io, "\n  Component filter: ")
    if isnothing(fp.compfilter)
        printstyled(io, "none"; color=:light_black)
        printstyled(io, " <- filter further by obj.v, obj.e, obj[VIndex(..)], ..."; color=:light_black)
    else
        _show_component_filter(io, fp.compfilter)
        if fp.compfilter isa Union{AllVertices, AllEdges}
            printstyled(io, " <- filter further by obj[1], obj[\"name\"], ..."; color=:light_black)
        end
    end
    print(io, "\n  State filter:     ")
    if isnothing(fp.varfilter)
        printstyled(io, "none"; color=:light_black)
        if fp.compfilter isa SymbolicIndex
            printstyled(io, " <- filter states by obj[\"δ\"], obj[:x], ..."; color=:light_black)
        end
    else
        _show_pattern_filter(io, fp.varfilter)
    end
    print(io, "\n  Types:")

    # for c in [:blue, :cyan, :green, :hidden, :light_black, :light_blue, :light_cyan, :light_green, :light_magenta, :light_red, :light_white, :light_yellow, :magenta, :nothing, :red, :reverse, :underline, :white, :yellow]
    #    printstyled("\n",c, color=c)
    # end
    color_map = Dict(
        :states => :light_green,
        :parameters => :light_yellow,
        :inputs => :light_magenta,
        :outputs => :light_blue,
        :observables => :light_cyan,
    )

    for s in [:states, :parameters, :inputs, :outputs, :observables]
        if getfield(fp, s)
            printstyled(io, "  $s ✓", bold=true, color=color_map[s])
        else
            printstyled(io, "  $s ✗", color=:light_black)
        end
    end

    indices, types = try
        generate_indices(fp; return_types=true)
    catch e
        e isa ArgumentError || rethrow()
        printstyled(io, "\nInvalid filter!", bold=true)
        print(io, " ", e.msg)
        return
    end
    _val_to_str(x) = isnan(x) ? "NaN (undefined?)" : str_significant(x; sigdigits=8, phantom_minus=true)
    value_str = @allowscalar try
        # try to resolve all at once (faster)
        values = fp.data[indices]
        map(_val_to_str, values)
    catch
        # alternatively, go through them one by one
        map(indices) do _idx
            try
                _val_to_str(fp.data[_idx])
            catch
                "not accessible"
            end
        end
    end
    nw = extract_nw(fp)
    compnames = [string(getcomp(nw,idx).name) for idx in indices]

    if !isempty(indices)
        printstyled(io, "\nMatching Indices:", bold=true)
        # align all the printouts
        strvec = Ref("&") .* repr.(indices) .* Ref(" && ") .* value_str .* " & :" .* compnames
        aligned_strvec =  align_strings(strvec)
        for i in eachindex(indices)
            isfirst = i == 1 ||
                      idxtype(indices[i]) != idxtype(indices[i-1]) ||
                      indices[i].compidx != indices[i-1].compidx
            islast  = i == length(indices) ||
                      idxtype(indices[i]) != idxtype(indices[i+1]) ||
                      indices[i].compidx != indices[i+1].compidx
            if isfirst && islast
                # ·  ∙  •  ●  ◦  Ø  ø
                # □  ■  ▫  ▪  ◆  ◊
                print(io, "\n  ● ")
            elseif isfirst
                print(io, "\n  ╭ ")
            elseif islast
                print(io, "\n  ╰ ")
            else
                print(io, "\n  │ ")
            end
            regex = r"(\s*[VE]Index\(.*?,\s*)(.*)(\).*)(:.*)\s*$"

            # t1 ="  VIndex(1, :Pm)  0.9645731407002397 (kuramoto_second)"
            # match(regex, t1)[1] == "  VIndex(1, "
            # match(regex, t1)[2] == ":Pm"
            # t1 == match(regex, t1)[1]*match(regex, t1)[2]*match(regex, t1)[3]*match(regex, t1)[4]
            # t2 =" VIndex(4, :δ)   1.2211532806955903 (kuramoto_second)"
            # match(regex, t2)[1] == " VIndex(4, "
            # match(regex, t2)[2] == ":δ"
            # t2 == match(regex, t2)[1]*match(regex, t2)[2]*match(regex, t2)[3]*match(regex, t2)[4]
            m = match(regex, aligned_strvec[i])
            if !isnothing(m)
                print(io, m[1])
                basecolor = color_map[types[i]]
                if !_print_pattern_hl(io, m[2], fp.varfilter; basecolor, hl_sym=false)
                    printstyled(io, m[2], color=basecolor)
                end
                print(io, m[3])
                if isfirst
                    if fp.compfilter isa SymbolicIndex
                        _print_pattern_hl(io, m[4], fp.compfilter.compidx) || print(io, m[4])
                    else
                        print(io, m[4])
                    end
                end
            else
                print(io, aligned_strvec[i]) # fallback if regex fails
            end
        end
    else
        printstyled(io, "\nNo indices matching filter!", bold=true)
        if !isnothing(fp.compfilter) || !isnothing(fp.varfilter)
            print(io, " Filtering for ")
            fp.states && printstyled(io, "s ", color=:light_green)
            fp.parameters && printstyled(io, "p ", color=:light_yellow)
            fp.inputs && printstyled(io, "in ", color=:light_magenta)
            fp.outputs && printstyled(io, "out ", color=:light_blue)
            fp.observables && printstyled(io, "obs ", color=:light_cyan)
            if !isnothing(fp.varfilter)
                print(io, "\n - ", _explain_varfilter(fp.varfilter))
            end
            printstyled(io, " within", color=:light_black)
            print(io, "\n - ", _explain_compfilter(fp.compfilter))
        end
    end
end
_print_pattern_hl(io, s, pattern; kw...) = false
function _print_pattern_hl(io, s, vec::Union{AbstractVector, Tuple}; kw...)
    for subpat in vec
        _print_pattern_hl(io, s, subpat; kw...) && return true
    end
    return false
end
function _print_pattern_hl(io, s, pattern::Symbol; hl_sym=true, kw...)
    hl_sym || return false
    repr(pattern) == s || return false
    printstyled(io, s, color=:light_red)
    return true
end
function _print_pattern_hl(io, s, pattern::Union{String,Regex}; basecolor=:nothing, kw...)
    occursin(pattern, s) || return false
    first, last = split(s, pattern; limit=2)
    mid = if pattern isa Regex
        match(pattern, s).match
    else
        pattern # string
    end
    printstyled(io, first; color=basecolor)
    printstyled(io, mid; color=:light_red)
    printstyled(io, last; color=basecolor)
    return true
end
_show_pattern_filter(io, v::Any) = show(io, v) # fallback
function _show_pattern_filter(io, v::String)
    print(io, "\"")
    printstyled(io, v; color=:light_red)
    print(io, "\"")
end
function _show_pattern_filter(io, v::Regex)
    rep = repr(v)
    m = match(r"^r\"(.*)\"$", rep)
    if !isnothing(m)
        print(io, "r\"")
        printstyled(io, m[1]; color=:light_red)
        print(io, "\"")
    else
        print(io, rep) # fallback if repr is not as expected
    end
end
function _show_pattern_filter(io, vs::Union{AbstractVector, Tuple})
    pre, post = vs isa AbstractVector ? ("[", "]") : ("(", ")")
    print(io, pre)
    for (i, v) in enumerate(vs)
        i > 1 && print(io, ", ")
        _show_pattern_filter(io, v)
    end
    print(io, post)
end
_show_component_filter(io::IO, x::Any) = show(io, x)
_show_component_filter(io::IO, ::AllVertices) = print(io, "AllVertices()")
_show_component_filter(io::IO, ::AllEdges) = print(io, "AllEdges()")
function _show_component_filter(io::IO, v::SymbolicIndex{<:Any, Nothing})
    show(io, idxtype(v))
    print(io, "(")
    _show_pattern_filter(io, v.compidx)
    print(io, ")")
end
function _show_component_filter(io::IO, vs::Union{AbstractVector, Tuple})
    pre, post = vs isa AbstractVector ? ("[", "]") : ("(", ")")
    print(io, pre)
    for (i, v) in enumerate(vs)
        i > 1 && print(io, ", ")
        _show_component_filter(io, v)
    end
    print(io, post)
end
_explain_compfilter(x) = repr(x) # fallback
function _explain_compfilter(cf::AbstractArray)
    join(map(_explain_compfilter, cf), " or ")
end
function _explain_compfilter(cf::VIndex{<:Symbol})
    "vertices named :$(cf.compidx)"
end
function _explain_compfilter(cf::EIndex{<:Symbol})
    "edges named :$(cf.compidx)"
end
function _explain_compfilter(cf::VIndex{<:Integer})
    "vertex #$(cf.compidx)"
end
function _explain_compfilter(cf::EIndex{<:Integer})
    "edge #$(cf.compidx)"
end
function _explain_compfilter(cf::EIndex{<:Union{AbstractString,Regex}})
    "edges with name containing $(repr(cf.compidx))"
end
function _explain_compfilter(cf::VIndex{<:Union{AbstractString,Regex}})
    "vertices with name containing $(repr(cf.compidx))"
end
function _explain_compfilter(cf::VIndex{<:UnitRange})
    "vertices $(first(cf.compidx))-$(last(cf.compidx))"
end
function _explain_compfilter(cf::EIndex{<:UnitRange})
    "edges $(first(cf.compidx))-$(last(cf.compidx))"
end
function _explain_compfilter(cf::EIndex{<:Pair})
    "edge $(cf.compidx.first) => $(cf.compidx.second)"
end
_explain_compfilter(cf::EIndex{Colon}) = "any edge"
_explain_compfilter(cf::VIndex{Colon}) = "any vertex"
function _explain_compfilter(cf::SymbolicIndex{<:Union{AbstractVector, Tuple}})
    if isempty(cf.compidx) || length(cf.compidx) > 3
        repr(cf)
    else
        join(map(x->_explain_compfilter(idxtype(cf)(x)), cf.compidx), " or ")
    end
end
_explain_compfilter(cf::AllVertices) = "any vertex"
_explain_compfilter(cf::AllEdges) = "any edge"
_explain_compfilter(::Nothing) = "any components"

_explain_varfilter(x) = repr(x) # fallback
_explain_varfilter(::Nothing) = "any symbol" # fallback
_explain_varfilter(x::Int) = "variable #$x"
_explain_varfilter(x::AbstractArray) = isempty(x) ? repr(x) : join(map(_explain_varfilter, x), " or ")
function _explain_varfilter(x::Symbol)
    "symbols named :$x"
end
function _explain_varfilter(x::Union{Regex, AbstractString})
    "symbols containing $(repr(x))"
end



function print_treelike(io, vec; prefix=" ", infix=" ", rowmax=typemax(Int))
    Base.require_one_based_indexing(vec)
    if length(vec) > rowmax
        upper = ceil(Int, rowmax / 2)
        lower = floor(Int, rowmax / 2) - 1
        for s in @views vec[1:upper]
            _print_tree_element(io, "├─", "| ", s, prefix, infix)
        end
        print(io, "\n", prefix, "⋮")
        for s in @views vec[end-lower:end-1]
            _print_tree_element(io, "├─", "| ", s, prefix, infix)
        end
    else
        for s in @views vec[begin:end-1]
            _print_tree_element(io, "├─", "| ", s, prefix, infix)
        end
    end
    _print_tree_element(io, "└─", "  ", vec[end], prefix, infix)
end

function _print_tree_element(io, treesym, sublinesym, s, prefix, infix)
    sublines = split(s, "\n")
    print(io, "\n", prefix, treesym, infix, sublines[begin])
    for sub in sublines[begin+1:end]
        print(io, "\n", prefix, sublinesym, infix, sub)
    end
end

# The string helpers below work on poorly typed values. A package which adds a `string`, `*` or
# `convert(String, …)` method invalidates their code, so they are called behind an inference
# barrier: the invalidation then stops at the helper and doesn't reach the large functions that
# print with them.
align_strings(v; padding=:alternating) = Base.inferencebarrier(_align_strings)(v; padding)::Vector{<:AbstractString}

function _align_strings(_vecofstr::AbstractVector{<:AbstractString}; padding=:alternating)
    # FIXME: workaround for github.com/JuliaLang/StyledStrings.jl/issues/64
    @static if VERSION > v"1.10"
        vecofstr = _vecofstr
    else
        vecofstr = String.(_vecofstr)
    end
    splitted = Vector{AbstractString}[]
    sizehint!(splitted, length(vecofstr))
    i = 1
    newlines = Int[]
    for str in vecofstr
        for (ln, linesplit) in enumerate(eachsplit(str, '\n'))
            push!(splitted, split(linesplit, '&'))
            if ln > 1
                push!(newlines, i-1)
            end
            i += 1
        end
    end
    alig = _align_strings(splitted; padding)

    @assert issorted(newlines)
    while !isempty(newlines)
        i = pop!(newlines)
        alig[i] = alig[i] * "\n" * alig[i+1]
        deleteat!(alig, i+1)
    end
    alig
end
function _align_strings(vecofvec::AbstractVector{<:AbstractVector}; padding=:alternating)
    isempty(vecofvec) && return String[]
    depth = maximum(length.(vecofvec))
    maxlength = zeros(Int,depth)

    for i in eachindex(vecofvec)
        for j in 1:depth
            j ≥ length(vecofvec[i]) && continue
            maxlength[j] = max(maxlength[j], length(vecofvec[i][j]))
        end
    end
    map(vecofvec) do strvec
        mapreduce(*,zip(1:depth, strvec,maxlength)) do (d, str, l)
            if padding == :alternating
                pad = isodd(d) ? lpad : rpad
            elseif padding == :left
                pad = lpad
            else
                pad = rpad
            end
            pad(str, l)
        end
    end
end

# Print column-aligned rows, or nothing at all when `rows` is empty. Each row uses `&` as
# the column separator consumed by `align_strings`; `padding=:right` left-aligns every
# column, which reads best for the short symbol/value tables the init pipeline emits under
# `verbose`.
function print_aligned_rows(io, rows; padding=:right, prefix="   - ")
    isempty(rows) && return
    for r in align_strings(collect(rows); padding)
        println(io, prefix, rstrip(r))
    end
    return
end

# Like [`print_aligned_rows`](@ref) but with a leading title line, printed only when there
# are rows (so callers never guard a lonely header).
function print_aligned_group(io, title, rows; padding=:right)
    isempty(rows) && return
    printstyled(io, " - ", title, "\n")
    print_aligned_rows(io, rows; padding)
    return
end

function maybe_plural(num, word, substitution=s"\1s")
    if num > 1 || num == 0
        word = replace(word, r"^(.*)$" => substitution)
    end
    num, word
end

function str_significant(x; sigdigits, phantom_minus=false)
    # isinteger(x) && return string(Int(x))
    formatted = @sprintf("%.*g", sigdigits, x)
    if occursin(r"e\+0*", formatted)
        formatted = replace(formatted, r"e\+0*" => "e")
    elseif occursin(r"e\-0+", formatted)
        formatted = replace(formatted, r"e\-0+" => "e-")
    end
    if phantom_minus && x >= 0
        formatted = " " * formatted
    end
    formatted
end

function Base.show(io::IO, ::MIME"text/plain", @nospecialize(cb::ComponentCallback))
    basename = readuntil(IOBuffer(repr(cb)), '{')
    print(io, basename)
    print(io, "(")
    print(io, shortrepr(cb))
    if cb isa VectorContinuousComponentCallback
        print(io, ", len=", cb.len)
    end
    isiterative(cb) && print(io, ", iterative")
    print(io, ")")
end

function shortrepr(cb::ComponentCallback)
    io = IOBuffer()
    _print_condsyms(io, cb)
    print(io, " affecting ")
    _print_affectsyms(io, cb)
    String(take!(io))
end
function shortrepr(cb::PresetTimeComponentCallback)
    io = IOBuffer()
    _print_affectsyms(io, cb)
    print(io, " affected at t=")
    print(io, cb.ts)
    String(take!(io))
end

function _print_condsyms(io, @nospecialize(cb::ComponentCallback))
    print(io, "(")
    _print_syms(io, cb.condition.sym, true)
    print(io, ")")
end
function _print_affectsyms(io, @nospecialize(cb::ComponentCallback))
    print(io, "(")
    if !(cb isa ContinuousComponentCallback) || getaffect_neg(cb) === nothing || getaffect_neg(cb) == getaffect(cb)
        syms = getaffect(cb).sym
    else
        syms = vcat(collect(getaffect(cb).sym), collect(getaffect_neg(cb).sym)) |> unique!
    end
    _print_syms(io, syms, true)
    print(io, ")")
end
function _print_syms(io, syms, isfirst)
    for s in syms
        if !isfirst
            print(io, ", ")
        end
        print(io, ':', s)
        isfirst = false
    end
end

inline_repr(arr::Set) = "Set(" * join(string.(arr), ", ") * ")"
inline_repr(arr::AbstractArray) = "[" * join(string.(arr), ", ") * "]"
# behind a barrier like `align_strings`
multiline_repr(x; prefix="") = Base.inferencebarrier(_multiline_repr)(x; prefix)::String

function _multiline_repr(dict::AbstractDict; prefix="")
    lines = String[]
    for (k,v) in dict
        str = prefix * string(k) * " &=> " * string(v)
        push!(lines, str)
    end
    join(_align_strings(lines), "\n")
end
function _multiline_repr(arr::AbstractArray; prefix="")
    join([prefix*repr(a) for a in arr], "\n")
end
function _multiline_repr(arr::Vector{<:Pair}; prefix="")
    d = OrderedDict()
    for p in arr
        d[p.first] = p.second
    end
    _multiline_repr(d; prefix)
end
