struct InitFuncWrapper
    f::Any
end
# fixed arity: a varargs call would allocate the argument tuple
(w::InitFuncWrapper)(du, u, p) = w.f(du, u, p)

struct NetworkInitError <: Exception
    msg::String
end
struct ComponentInitError <: Exception
    msg::String
end
Base.showerror(io::IO, e::NetworkInitError) = print(io, "NetworkInitError: ", e.msg)
Base.showerror(io::IO, e::ComponentInitError) = print(io, "ComponentInitError: ", e.msg)

"""
    find_fixpoint(nw::Network, [x0::NWState=NWState(nw; ufill=0, guess=true)]; kwargs...)
    find_fixpoint(nw::Network, x0::AbstractVector, p::AbstractVector; kwargs...)

Find a steady-state (fixed-point) solution of the network dynamics by solving the nonlinear
equation `f(u, p, t) = 0`, where `f` represents the network's right-hand side function.

This is a convenience wrapper around `SteadyStateProblem` from the SciML ecosystem that
constructs and solves the steady state problem, returning the solution as an `NWState`.

Unlike [`initialize_component`](@ref), this function holds **all parameters fixed** and
leaves **all states free**. `default` and `guess` metadata only fill the start point; they do
not decide what is held. With the default start point, a parameter that only has a guess is
held at that guess; start from `NWState(nw; guess=:states)` to avoid that.

## Arguments
- `nw::Network`: The network dynamics to find a fixed point for
- `x0`: Initial guess for the state variables. Can be:
  - `NWState`: Complete network state (default: `NWState(nw; ufill=0, guess=true)`)
  - `AbstractVector`: Flat state vector
- `p`: Network parameters. Can be:
  - `NWParameter`: Complete parameter object (default: extracted from `x0` or `NWParameter(nw)`)
  - `AbstractVector`: Flat parameter vector

## Keyword Arguments
- `alg=nothing`: Steady state solver algorithm from NonlinearSolve.jl. If `nothing`, gets
  set to `NetworkDynamics.default_fixpoint_alg(nw)`, which picks a Jacobian-based solver
  when the network carries a `jac_prototype` (see [`set_jac_prototype!`](@ref)) and lets
  NonlinearSolve decide otherwise.
- `t=NaN`: Time at which to evaluate the system (for time-dependent networks)
- `tol=1e-10`: Residual below which the result is accepted even when the solver reports a
  non-success return code. The solver keeps its own (much tighter) termination tolerances and
  still converges as far as it can; this only decides whether stopping short counts as an
  error. NonlinearSolve gives up at `≈3e-13`, which a large network can miss on cancellation
  noise alone. Pass `abstol`/`reltol` to move where the solver itself stops.
- Additional `kwargs` are passed to the SciML `solve` function

## Returns
- `NWState`: Network state at the found fixed point

See also: [`NWState`](@ref), [`NWParameter`](@ref), [`initialize_componentwise`](@ref)
"""
function find_fixpoint(nw::Network,
                       x0::NWState=NWState(nw; ufill=0, guess=true);
                       t=isnothing(x0.t) ? NaN : x0.t,
                       kwargs...)
    find_fixpoint(nw, uflat(x0), pflat(x0); t, kwargs...)
end

#=
We want to fix time for steady state to allow for initializing at varios time points (SteadyStateDiffEq uses t->inf)
However, we build a custom struct for that to still enable symbolic indexing and sparsity!
=#
struct NetworkFixedT{NW}
    nw::NW
    t::Float64
    NetworkFixedT(nw, t) = new{typeof(nw)}(nw, Float64(t))
end
(nwft::NetworkFixedT)(du, u, p, _) = nwft.nw(du, u, p, nwft.t)
SciMLBase.__has_sys(nw::NetworkFixedT) = true
SciMLBase.__has_jac_prototype(nw::NetworkFixedT) = !isnothing(nw.nw.jac_prototype)
function Base.getproperty(nw::NetworkFixedT, s::Symbol)
    if s===:sys
        nw.nw
    elseif s===:jac_prototype
        getfield(nw.nw, :jac_prototype)[]
    else
        getfield(nw, s)
    end
end

function find_fixpoint(nw::Network, x0::AbstractVector, p::AbstractVector;
                       alg=nothing, t=NaN, tol=1e-10, kwargs...)
    # a network without states is trivially at its fixpoint
    isempty(x0) && return NWState(nw, x0, NWParameter(nw, p))

    # a state without start value is wrong whatever the equations read
    nan_states = findall(isnan, x0)
    if !isempty(nan_states)
        syms = SII.variable_symbols(nw)[nan_states]
        n = length(syms)
        throw(NetworkInitError("$n $(n == 1 ? "state is" : "states are") NaN in the start point \
                                of the steady-state search: $(_capped_symlist(syms)). Set them \
                                manually, or define guesses in the network and build the start \
                                point with NWState(nw; guess=:states)."))
    end

    alg = isnothing(alg) ? default_fixpoint_alg(nw) : alg
    nw_fixed_t = NetworkFixedT(nw, t)

    du = zeros(length(x0))
    fn_error = nothing
    try
        nw_fixed_t(du, x0, p, nothing)
    catch e
        fn_error = e
    end
    output_nans = any(isnan, du)

    if !isnothing(fn_error) || output_nans
        # something bad happened
        io = IOBuffer()
        if isnothing(fn_error)
            nans = findall(isnan, du)
            syms = SII.variable_symbols(nw)[nans]
            println(io, "Evaluation of network rhs at t=$t resulted in NaNs.")
            println(io, "  NaN-Results:  ", _capped_symlist(syms))
            print(io,"Possible causes:")
        else
            print(io, "Evaluation of network rhs at t=$t led to an error! Possible causes:")
        end

        if any(isnan, p)
            missing_params = SII.parameter_symbols(nw)[findall(isnan, p)]
            print(io, "\n - Some parameters are NaN: ", _capped_symlist(missing_params))
        end

        if output_nans && isnan(t)
            print(io, "\n - Network was evaluated at t=NaN, maybe your system has explicit time dependency? Try specifying kw argument t to decide on time")
        end
        if !isnothing(fn_error)
            print(io, "\nCausing ERROR:\n")
            Base.showerror(io, fn_error)
        end

        throw(NetworkInitError(String(take!(io))))
    end

    prob = SteadyStateProblem(nw_fixed_t, x0, p)
    sol = SciMLBase.solve(prob, alg; kwargs...)
    resid = maximum(abs.(sol.resid))
    # A stalled solve that is nonetheless accurate is fine: the retcode says the solver ran out
    # of progress, `tol` says whether the point it reached is a fixpoint.
    if !SciMLBase.successful_retcode(sol.retcode) && !(resid < tol)
        throw(NetworkInitError("""
        Could not find fixpoint, solver returned $(sol.retcode) with residual $(resid) > tol=$(tol) (alg=$(alg))! For debugging, \
        it is advised to manually construct the steady state problem and try \
        different solvers/arguments:

        prob = SteadyStateProblem(nw, uflat(nwstate), pflat(nwpara))
        sol = solve(prob, alg$(_solve_kwargs_str(kwargs)))
        x0 = NWState(nw, sol.u)

        For detail see https://docs.sciml.ai/NonlinearSolve/stable/native/steadystatediffeq/
        """))
    end
    NWState(nw, sol.u, NWParameter(nw, p))
end

_solve_kwargs_str(kwargs) = isempty(kwargs) ? "; kwargs..." :
    "; " * join(("$k=$(repr(v))" for (k, v) in pairs(kwargs)), ", ")

# the first `n` symbols, so an error on a large network stays readable
function _capped_symlist(syms; n=5)
    shown = join(first(syms, n), ", ")
    length(syms) > n ? "$shown and $(length(syms) - n) more" : shown
end

# Without a sparsity pattern we have no reason to overrule NonlinearSolve. With one, the
# default polyalg is a bad fit: it opens with Broyden/Klement, which carry a dense
# approximate Jacobian and ignore the pattern entirely. Forcing the Jacobian-based stages
# lets the sparse Newton path (and its coloring) actually run.
function default_fixpoint_alg(nw::Network)
    if isnothing(nw.jac_prototype)
        SSRootfind()
    else
        FastShortcutNonlinearPolyalg(; must_use_jacobian=Val(true))
    end
end

function initialization_problem(cf::T,
    defaults,
    guesses,
    bounds,
    initconstraints=InitConstraint[];
    t=NaN,
    apply_bound_transformation=true,
    underconstrained=:error,
    verbose=true,
    io=stdout
) where {T<:ComponentModel}
    hasinsym(cf) || throw(ArgumentError("Component model must have `insym` set to support initialiation!"))
    if underconstrained ∉ (:error, :warn, :ignore)
        throw(ArgumentError("underconstrained has to be :error, :warn or :ignore, got $(repr(underconstrained))."))
    end

    # The _m[s] suffix means a bitmask which indicate the free variables
    # the _fix[s] suffix means an array of same length as the symbols, which contains the fixed values
    # the [s] only appears for multiple masks, i.e. (out1, out2, ..) and (in1, in2, ...)

    outfree_ms = Tuple(
        [!haskey(defaults, s) for s in sv]
        for sv in outsym_normalized(cf)
    )
    outfixs = Tuple(
        Float64[haskey(defaults, s) ? defaults[s] : NaN for s in sv]
        for sv in outsym_normalized(cf)
    )

    ufree_m = [!haskey(defaults, s) for s in sym(cf)]
    ufix = Float64[haskey(defaults, s) ? defaults[s] : NaN for s in sym(cf)]

    infree_ms = Tuple(
        [!haskey(defaults, s) for s in sv]
        for sv in insym_normalized(cf)
    )
    infixs = Tuple(
        Float64[haskey(defaults, s) ? defaults[s] : NaN for s in sv]
        for sv in insym_normalized(cf)
    )

    is_free_p = s -> !is_unused(cf, s) && !haskey(defaults, s) # free p are not unused and have no default
    pfree_m = [is_free_p(s) for s in psym(cf)]
    pfix = Float64[haskey(defaults, s) ? defaults[s] : NaN for s in psym(cf)]

    # count free variables and equations
    Nfree = mapreduce(sum, +, outfree_ms) + sum(ufree_m) + mapreduce(sum, +, infree_ms) + sum(pfree_m)

    # return "fake NonlinearProblem" if no free variables
    iszero(Nfree) && return ((; u0=[]), identity)

    # check for additonal equations
    fused_initconstraint = fuse_initconstraints(initconstraints)
    additional_Neqs = dim(fused_initconstraint)

    Neqs = dim(cf) + mapreduce(length, +, outfree_ms) + additional_Neqs

    free_outputs = mapreduce((syms, map) -> syms[map], vcat, outsym_normalized(cf), outfree_ms)
    free_states = sym(cf)[ufree_m]
    free_inputs = mapreduce((syms, map) -> syms[map], vcat, insym_normalized(cf), infree_ms)
    free_params = psym(cf)[pfree_m]
    freesym = vcat(free_outputs, free_states, free_inputs, free_params)

    @assert length(freesym) == Nfree

    # which parts of the nonlinear u (unl) correspond to which free parameters
    nextrange = let lasti = 0
        (mask) -> begin
            start = lasti + 1
            stop = lasti + sum(mask)
            lasti = stop
            start:stop
        end
    end
    unl_range_outs = map(nextrange, outfree_ms)
    unl_range_u = nextrange(ufree_m)
    unl_range_ins = map(nextrange, infree_ms)
    unl_range_p = nextrange(pfree_m)
    @assert vcat(unl_range_outs..., unl_range_u, unl_range_ins..., unl_range_p) == 1:Nfree

    # check for positivity and negativity constraints
    bound_types = map(freesym) do sym
        if haskey(bounds, sym)
            bound = bounds[sym]
            if bound[1] >= 0 && bound[2] > bound[1]
                return :pos
            elseif bound[1] < bound[2]  && bound[2] <= 0
                return :neg
            end
        end
        :none
    end
    if !apply_bound_transformation || all(isequal(:none), bound_types)
        boundT! = identity
        inv_boundT! = identity
    else
        if verbose
            idxs = findall(!isequal(:none), bound_types)
            printstyled(io, " - Apply positivity/negativity conserving variable transformation on $(freesym[idxs]) to satisfy bounds.\n")
        end
        # `u^2` has zero slope at zero, so a guess sitting exactly on the bound is a point the
        # solver can never step away from. Move those a bit inside the bound instead.
        for (s, bt) in zip(freesym, bound_types)
            bt === :none && continue
            (haskey(guesses, s) && iszero(guesses[s])) || continue
            guesses[s] = bt === :pos ? 1e-4 : -1e-4
            verbose && printstyled(io, " - Guess for :$s sits on the bound where the transformation \
                cannot move it, start from $(guesses[s]) instead.\n")
        end
        boundT! = (u) -> begin
            for i in eachindex(u, bound_types)
                if bound_types[i] == :pos
                    u[i] = u[i]^2
                elseif bound_types[i] == :neg
                    u[i] = -u[i]^2
                end
            end
            return u
        end
        inv_boundT! = (u) -> begin
            for i in eachindex(u, bound_types)
                if bound_types[i] == :pos
                    u[i] = sqrt(u[i])
                elseif bound_types[i] == :neg
                    u[i] = sqrt(-u[i])
                end
            end
            return u
        end
    end

    # check for missing guesses
    missing_guesses = Symbol[]
    uguess = map(freesym) do s
        if haskey(guesses, s)
            Float64(guesses[s])
        else
            push!(missing_guesses, s)
        end
    end
    isempty(missing_guesses) || throw(ComponentInitError("Missing guesses for free variables $(missing_guesses)"))

    # apply bound conserving transformation to initial state
    try
        inv_boundT!(uguess)
    catch e
        throw(ComponentInitError("Failed to apply bound-conserving transformation to initial guess. \
            This typically happens when a guess has the wrong sign for its bounds \
            (e.g., negative guess for a positively-bounded variable). Original error: $(e)"))
    end

    chunksize = ForwardDiff.pickchunksize(Nfree)
    fg = compfg(cf)
    unlcache = map(d->DiffCache(zeros(d), chunksize), length(freesym))
    outcaches = map(d->DiffCache(zeros(d), chunksize), outdim_normalized(cf))
    ucache = DiffCache(zeros(dim(cf)), chunksize)
    incaches = map(d->DiffCache(zeros(d), chunksize), indim_normalized(cf))
    pcache = DiffCache(zeros(pdim(cf)), chunksize)

    # generate a function to apply the additional constraints
    additional_cf = prep_initiconstraint(cf, fused_initconstraint, chunksize)

    fz = (dunl, unl, _) -> begin
        # apply the bound conserving transformation
        unlbuf = PreallocationTools.get_tmp(unlcache, unl)
        unlbuf .= unl
        boundT!(unlbuf)

        outbufs = PreallocationTools.get_tmp.(outcaches, Ref(dunl))
        ubuf = PreallocationTools.get_tmp(ucache, dunl)
        inbufs = PreallocationTools.get_tmp.(incaches, Ref(dunl))
        pbuf = PreallocationTools.get_tmp(pcache, dunl)

        # prefill buffers with fixed values
        for (buf, fix) in zip(outbufs, outfixs)
            buf .= fix
        end
        ubuf .= ufix
        for (buf, fix) in zip(inbufs, infixs)
            buf .= fix
        end
        pbuf .= pfix

        # overwrite nonfixed values
        for (buf, mask, range) in zip(outbufs, outfree_ms, unl_range_outs)
            _overwrite_at_mask!(buf, mask, unlbuf, range)
        end
        _overwrite_at_mask!(ubuf, ufree_m, unlbuf, unl_range_u)
        for (buf, mask, range) in zip(inbufs, infree_ms, unl_range_ins)
            _overwrite_at_mask!(buf, mask, unlbuf, range)
        end
        _overwrite_at_mask!(pbuf, pfree_m, unlbuf, unl_range_p)

        # view into du buffer for the fg funtion
        @views dunl_fg = dunl[1:dim(cf)]
        # view into the output buffer for the outputs
        @views dunl_out = dunl[dim(cf)+1:dim(cf)+reduce(+,outdim(cf))]
        # view into the output buffer to the additional constraints
        @views dunl_additional = dunl[dim(cf)+reduce(+,outdim(cf))+1:end]

        # this fills the second half of the du buffer with the fixed and current outputs
        dunl_out .= RecursiveArrayTools.ArrayPartition(outbufs...)
        # execute fg to fill dunl and outputs
        fg(outbufs, dunl_fg, ubuf, inbufs, pbuf, t)
        # calculate the residual for the second half ov the dunl buf, the outputs
        dunl_out .= dunl_out .- RecursiveArrayTools.ArrayPartition(outbufs...)
        # execute the additonal constraints
        additional_cf(dunl_additional, outbufs, ubuf, inbufs, pbuf, t)
        nothing
    end

    freesym_no_dup = if allunique(freesym)
        freesym
    else
        _deduplicated_free_symbols(freesym)
    end
    nlf = NonlinearFunction(InitFuncWrapper(fz); resid_prototype=zeros(Neqs), sys=SII.SymbolCache(freesym_no_dup))

    freevar_rows = [":$sym &(guess=$(str_significant(guess; sigdigits=5, phantom_minus=true)))"
                    for (sym, guess) in zip(freesym, uguess)]
    # Without the structural analysis every equation is assumed to count.
    srank = structural_rank(cf, freesym, initconstraints)
    if isnothing(srank)
        srank = min(Neqs, Nfree)
        counts = "$Nfree vars for $Neqs equations"
    else
        counts = "$Nfree vars for $Neqs equations, structural rank $srank"
    end
    if srank < Nfree && underconstrained === :error
        throw(ComponentInitError("Initialization problem is underconstrained ($counts). \
                                  Fix it with more defaults or init constraints, or pass \
                                  underconstrained=:warn to solve it anyway."))
    elseif srank < Nfree && underconstrained === :warn
        printstyled(io, " - WARNING: Initialization problem is underconstrained ($counts). \
                         Created NonlinearLeastSquaresProblem for:\n"; color=:yellow)
        print_aligned_rows(io, freevar_rows)
    elseif srank < Nfree # underconstrained === :ignore
        verbose && print_aligned_group(io, "Initialization problem is underconstrained ($counts). \
                                             Created NonlinearLeastSquaresProblem for:", freevar_rows)
    elseif Neqs == Nfree
        verbose && print_aligned_group(io, "Initialization problem is fully constrained ($counts). \
                                             Created NonlinearLeastSquaresProblem for:", freevar_rows)
    else
        verbose && print_aligned_group(io, "Initialization problem is overconstrained ($counts). \
                                             Created NonlinearLeastSquaresProblem for:", freevar_rows)
    end

    # check rhs of system for obvious problems
    resid = zeros(Neqs)
    fn_error = nothing
    try
        nlf(resid, uguess, SciMLBase.NullParameters())
    catch e
        fn_error = e
    end
    resid_nan = any(isnan, resid)
    if !isnothing(fn_error) || resid_nan
        io = IOBuffer()
        print(io, "Error while constructing initialization problem for $(cf.name):\n")
        if resid_nan
            nans = findall(isnan, resid)

            # Build equation symbols for the residual
            # The residual has equations for: all states, all outputs, and additional constraints
            eq_syms = vcat(
                sym(cf),  # all state equations
                outsym_flat(cf),  # all output equations
                [Symbol("init_constraint_$i") for i in 1:additional_Neqs]  # additional constraints
            )

            nan_eqs = eq_syms[nans]
            print(io, " - Residual contains NaNs in equations for ", join(nan_eqs, ", "), "\n")
            if isnan(t)
                print(io, "   System initialized at t=NaN, maybe your system has explicit \
                    time dependency? Try specifying kw argument t to decide on time\n")
            end
        end
        if !isnothing(fn_error)
            print(io, " - Error while calling RHS of initialization problem!\n")
            print(io, "\n\nOriginal Error:\n")
            Base.showerror(io, fn_error)
        end
        throw(ComponentInitError(String(take!(io))))
    end

    (NonlinearLeastSquaresProblem(nlf, uguess), boundT!)
end
function _overwrite_at_mask!(target, mask, source, range)
    src_v = view(source, range)
    j = 1
    for i in eachindex(target, mask)
        if mask[i]
            target[i] = src_v[j]
            j += 1
        end
    end
end

#=
Sometimes, components have multiple free variables with the same symbol name (state/output shadowing).
We live with that and just solve for both, but create internal names which are different.
At the end, we make sure that all duplicated symbols have been resolved to the same value.
=#
function _deduplicated_free_symbols(_freesym::Vector{Symbol})
    nonunique = Symbol[]
    dupgroups = filter(idxs -> length(idxs) > 1, find_identical(_freesym))

    freesym = copy(_freesym)
    for groupidxs in dupgroups
        for (i, idx) in enumerate(groupidxs)
            suffix = Symbol("__duplicate", i, "__")
            freesym[idx] = Symbol(string(_freesym[idx]), suffix)
        end
    end
    freesym
end
function _dededuplicated_free_symbols(deduplicated, u)
    stripped = map(s -> Symbol(replace(string(s), r"__duplicate\d+__" => "")), deduplicated)
    if !allunique(stripped)
        dupgroups = filter(idxs -> length(idxs) > 1, find_identical(stripped))
        for idxs in dupgroups
            if !all(val -> isapprox(val, u[first(idxs)]; atol=1e-6), u[idxs])
                throw(ComponentInitError("Duplicated symbols in initialization problem $(stripped[first(idxs)]) have different initialized values $(u[idxs])!"))
            end
        end
    end

    return zip(stripped, u)
end

"""
    structural_rank(cf, freesym, constraints)

Upper bound for the rank of the init problem in the free variables, found by one maximum
matching between equations and unknowns. The observables are unknowns as well, each with its
observed equation as an extra row, so every equation reads its symbols as written.

Returns `nothing` without the `:structural_dependencies` metadata from the MTK extension, the
symbols each equation of `f`, `g` and `obs` reads.
"""
function structural_rank(cf, freesym, constraints)
    has_metadata(cf, :structural_dependencies) || return nothing
    deps = get_metadata(cf, :structural_dependencies)
    eqsyms, outputeqsyms, obseqsyms = deps.f, deps.g, deps.obs
    outs = outsym_flat(cf)
    if length(eqsyms) != dim(cf) || length(outputeqsyms) != length(outs) ||
       length(obseqsyms) != length(obssym(cf))
        error("The :structural_dependencies metadata of component $(repr(cf.name)) does not fit \
               its equations. This is a bug, please open an issue.")
    end

    # the free variables (an output which is also a state is one column) and the observables
    columns = vcat(unique(freesym), obssym(cf))
    colidx = Dict(s => i for (i, s) in enumerate(columns))

    # every equation as the list of symbols it reads
    rowsyms = copy(eqsyms)
    for (s, syms) in zip(outs, outputeqsyms)
        s ∈ sym(cf) || push!(rowsyms, syms) # an output which is a state is tied to it trivially
    end
    append!(rowsyms, obseqsyms)
    for c in constraints, _ in 1:dim(c)
        push!(rowsyms, c.sym)
    end

    # the same as column indices, fixed symbols and time drop out
    settable = settable_symbols(cf)
    rows = Vector{Vector{Int}}(undef, length(rowsyms))
    for (i, syms) in enumerate(rowsyms)
        rows[i] = Int[]
        for s in syms
            if haskey(colidx, s)
                push!(rows[i], colidx[s])
            elseif s ∉ settable && s !== :t
                return nothing # neither fixed nor an unknown, e.g. an external input
            end
        end
    end

    _, colmatch = maximum_matching(rows, length(columns))
    length(freesym) - count(iszero, colmatch)
end

"""
    maximum_matching(rows, ncols) -> rowmatch, colmatch

Maximum matching in the bipartite graph where row `i` is adjacent to the columns `rows[i]`.
`rowmatch[i]` is the column matched to row `i`, `colmatch[j]` the row matched to column `j`,
and 0 means unmatched.

Each row gets one search for an augmenting path, breadth first.
"""
function maximum_matching(rows::Vector{Vector{Int}}, ncols)
    rowmatch = zeros(Int, length(rows))
    colmatch = zeros(Int, ncols)
    parent = zeros(Int, ncols) # the row from which the search reached a column
    for root in eachindex(rows)
        fill!(parent, 0)
        queue = [root]
        free_col = 0
        while !isempty(queue) && iszero(free_col)
            r = popfirst!(queue)
            for c in rows[r]
                iszero(parent[c]) || continue
                parent[c] = r
                if iszero(colmatch[c])
                    free_col = c
                    break
                end
                push!(queue, colmatch[c])
            end
        end
        # flip the path from the free column back to the root
        c = free_col
        while !iszero(c)
            r = parent[c]
            next = rowmatch[r]
            rowmatch[r] = c
            colmatch[c] = r
            c = next
        end
    end
    rowmatch, colmatch
end

"""
    initialize_component(cf;
                         defaults=get_defaults_dict(cf),
                         guesses=get_guesses_dict(cf),
                         bounds=get_bounds_dict(cf),
                         default_overrides=nothing,
                         guess_overrides=nothing,
                         bound_overrides=nothing,
                         additional_initformula=nothing,
                         additional_guessformula=nothing,
                         additional_initconstraint=nothing,
                         constrain_obs_defaults=false,
                         underconstrained=:error,
                         verbose=true,
                         apply_bound_transformation=true,
                         t=NaN,
                         tol=1e-10,
                         residual=nothing,
                         alg_kwargs=(;),
                         alg=nothing, # defaults to NetworkDynamics.default_compinit_alg(; alg_kwargs...), mainly FastShortcutNLLSPolyalg
                         solve_kwargs=(;),
                         io=stdout,
                         kwargs...)

The function solves a nonlinear problem to find values for all free variables/parameters
(those without defaults) that satisfy the component equations in steady state
(i.e. RHS equals 0). The initial guess for each variable depends on the provided
`guesses` parameter (defaults to the metadata `guess` values).

## Parameters
- `cf`: ComponentModel to initialize
- `defaults`: Dictionary of default values (defaults to metadata defaults)
- `guesses`: Dictionary of initial guesses (defaults to metadata guesses)
- `bounds`: Dictionary of bounds (defaults to metadata bounds)
- `default/guess/bound_overrides`: Dictionary to merge with `defaults`/`guesses`/`bounds`.
  You can use `nothing` as a value for any key to remove that entry from the respective dictionary.
- `additional_initformula`: Additional initialization formulas to apply beyond those in component metadata.
  InitFormulas compute and set default values, reducing the number of free variables.
- `additional_guessformula`: Additional guess formulas to apply beyond those in component metadata.
  GuessFormulas compute improved initial guesses for free variables, improving solver convergence.
- `additional_initconstraint`: Additional initialization constraints to apply beyond those in component metadata
- `constrain_obs_defaults`: Set to `true` to turn the values on observables, from defaults or init
  formulas, into init constraints. By default they are only checked after the solve.
- `underconstrained=:error`: What happens if the equations cannot determine all free variables,
  judged by their structure: `:error`, `:warn` or `:ignore`. The solution is also checked
  numerically for variables which are still open, this only ever warns. `:ignore` silences both.
- `verbose`: Whether to print information during initialization
- `warn`: Whether to print warnings during initialization (default: `true`)
- `apply_bound_transformation`: Whether to apply bound-conserving transformations
- `t`: Time at which to solve for steady state. Only relevant for components with explicit time dependency.
- `tol`: Tolerance for the residual of the initialized model (defaults to `1e-10`). The raw
  residual `‖du‖` is checked first; if it misses, a fallback check divides each equation by
  its Jacobian row norm (residual measured in state-space units) and only that miss throws.
  This keeps the tolerance meaningful for stiff/ill-scaled equations (e.g. `Dt(V_C) = (ω0/C)·Δi`).
- `residual`: Optional `Ref{Float64}` which gets the final residual of the initialized model.
- `alg_kwargs=(;)`: Additional keyword arguments passed to the nonlinear solver algorithm constructor
- `alg=nothing`:

   Nonlinear solver algorithm. If nothing, gets set to `NetworkDynamics.default_compinit_alg(; alg_kwargs...)`,
   which is `FastShortcutNLLSPolyalg` with pivoted QR factorization. If this fails or stalls, it is automatically
   retried with residual rescaling (Jacobian row norms) to improve convergence for ill-conditioned problems.
   The best solution (by unscaled residual norm) is kept.
   The `vjp_autodiff` is selected automatically via `pick_init_vjp_autodiff()`, which prefers `AutoReverseDiff()` and falls back to `AutoFiniteDiff()`.

- `solve_kwargs=(;)`: Additional keyword arguments passed to the SciML `solve` function
- `io=stdout`: IO stream for printing information

## Returns
- Dictionary mapping symbols to their values (complete state including defaults and initialized values)

## Bounds of free variables
When encountering any bounds in the free variables, NetworkDynamics will try to conserve them
by applying a coordinate transformation. This behavior can be suppressed by setting `apply_bound_transformation=false`.
The following transformations are used:
- (a, b) intervals where both a and b are positive are transformed to `u^2`/`sqrt(u)`
- (a, b) intervals where both a and b are negative are transformed to `-u^2`/`sqrt(-u)`

Both transformations are stationary at zero, so a guess of exactly `0` would keep the solver
pinned to the bound. Such guesses are started a small distance inside the bound instead.
"""
function initialize_component(cf;
                             defaults=nothing,
                             guesses=nothing,
                             bounds=nothing,
                             default_overrides=nothing,
                             guess_overrides=nothing,
                             bound_overrides=nothing,
                             additional_initformula=nothing,
                             additional_guessformula=nothing,
                             additional_initconstraint=nothing,
                             constrain_obs_defaults=false,
                             underconstrained=:error,
                             writeback=nothing, # ignored, only for interface parity with the mutating version
                             verbose=true,
                             warn=true,
                             apply_bound_transformation=true,
                             t=NaN,
                             tol=1e-10,
                             residual=nothing,
                             # internal keywords to "return" the final defaults/guesses after applying formulas
                             _final_defaults=nothing,
                             _final_guesses=nothing,
                             alg_kwargs=(;),
                             alg=nothing,
                             solve_kwargs=(;),
                             io=stdout,
                             kwargs...)
    defaults = isnothing(defaults) ? get_defaults_dict(cf) : defaults
    guesses  = isnothing(guesses)  ? get_guesses_dict(cf)  : guesses
    bounds   = isnothing(bounds)   ? get_bounds_dict(cf)   : bounds

    if isnothing(alg)
        alg = default_compinit_alg(; alg_kwargs...)
    end

    if !isempty(kwargs) && warn
        @warn "Passing `kwargs` to `initialize_component(!)` is deprecated. Use `alg` and `solve_kwargs=(; kw=val)` instead."
    end

    # Move values and formulas onto canonical settable symbols, so it does not
    # matter which member of an alias class a value/formula was written against, and formulas
    # reading observables resolve them to their settable roots. No-op when the component has
    # no aliasmap and no formula reads an observable (bit-identical to the un-canonicalized path).
    am = get_aliasmap(cf)
    defaults          = canonicalize_valuedict(am, defaults; what=:default, verbose, io)
    default_overrides = canonicalize_valuedict(am, default_overrides; what=:default, verbose, io)
    guesses           = canonicalize_valuedict(am, guesses; what=:guess, on_conflict=:keepfirst, verbose, io)
    guess_overrides   = canonicalize_valuedict(am, guess_overrides; what=:guess, on_conflict=:keepfirst, verbose, io)
    bounds            = canonicalize_bounds(am, bounds; verbose, io)
    bound_overrides   = canonicalize_bounds(am, bound_overrides; verbose, io)

    if verbose
        for (name, dict) in (("defaults", default_overrides), ("guesses", guess_overrides),
                             ("bounds", bound_overrides))
            (isnothing(dict) || isempty(dict)) && continue
            rows = [isnothing(v) ? ":$s &removed" : ":$s &= $(_valstring(v))" for (s, v) in dict]
            print_aligned_group(io, "Additional $name:", rows)
        end
    end
    defaults = _merge_overrides(defaults, default_overrides)
    guesses  = _merge_overrides(guesses, guess_overrides)
    bounds   = _merge_overrides(bounds, bound_overrides)

    metadata_initformulas = has_initformula(cf) ? get_initformulas(cf) : nothing
    combined_initformulas = collect_as(InitFormula, metadata_initformulas, additional_initformula)

    # observables with a default before the formula pass, the check after the solve names them
    # apart from the ones written by formulas
    pre_formula_obs = Set(s for s in keys(defaults) if s ∈ obssym(cf))

    # seed `defaults` (default-only here) with everything the resolution graph derives
    extend_knowns_by_formulas!(defaults, cf, combined_initformulas; am, t, verbose, io)

    metadata_guessformulas = has_guessformula(cf) ? get_guessformulas(cf) : nothing
    combined_guessformulas = collect_as(GuessFormula, metadata_guessformulas, additional_guessformula)
    # second graph over the same obs rules, rooted in the full output of the init pass
    extend_guesses_by_formulas!(guesses, defaults, cf, combined_guessformulas; am, t, verbose, io)

    metadata_constraints = has_initconstraint(cf) ? get_initconstraints(cf) : nothing
    constraints = collect_as(InitConstraint, metadata_constraints, additional_initconstraint)
    if constrain_obs_defaults
        # every observable default left after the check is pinned by a constraint of its own
        drop_determined_obs_defaults!(defaults, cf; t, tol, verbose, io)
        pinned = sort!([s for s in keys(defaults) if s ∈ obssym(cf)])
        append!(constraints, (InitConstraint(ObservePin(s, defaults[s])) for s in pinned))
        if verbose && !isempty(pinned)
            N, constraints_str = maybe_plural(length(pinned), "constraint")
            println(io, " - Inject $N additional $constraints_str for pinned observables \
                          $(join(repr.(pinned), ", "))")
        end
    end

    # optinally "return" the final defaults and guesses via keyword ref
    if _final_defaults isa Ref
        _final_defaults[] = defaults
    end
    if _final_guesses isa Ref
        _final_guesses[] = guesses
    end

    prob, boundT! = initialization_problem(cf, defaults, guesses, bounds, constraints;
                                          underconstrained, verbose, apply_bound_transformation, t, io)

    # Dictionary for complete state (defaults + initialized values)
    init_state = Dict{Symbol, Float64}()
    observable_defaults = Dict{Symbol, Float64}()
    _obssym = obssym(cf)
    for (sym, val) in defaults
        if sym in _obssym
            observable_defaults[sym] = val
        else
            init_state[sym] = val
        end
    end

    if !isempty(prob.u0)
        sol = SciMLBase.solve(prob, alg; verbose, kwargs..., solve_kwargs...)

        # If the primary solve failed or stalled and the residual is not already within
        # tolerance, retry with residual rescaling
        if (!SciMLBase.successful_retcode(sol.retcode) || sol.retcode == SciMLBase.ReturnCode.Stalled) &&
                LinearAlgebra.norm(sol.resid) > tol
            sol_scaled = _solve_scaled(prob, alg; verbose, kwargs..., solve_kwargs...)
            if LinearAlgebra.norm(sol_scaled.resid) < LinearAlgebra.norm(sol.resid)
                verbose && printstyled(io, " - Rescaled solve improved residual: $(LinearAlgebra.norm(sol.resid)) → $(LinearAlgebra.norm(sol_scaled.resid))\n")
                sol = sol_scaled
            end
        end

        res = LinearAlgebra.norm(sol.resid)
        if sol.prob isa NonlinearLeastSquaresProblem && sol.retcode == SciMLBase.ReturnCode.Stalled
            warn && printstyled(io, " - WARN: "; color=:yellow)
            warn && printstyled(io, "Initialization for component stalled with residual $(res)\n")
        elseif !SciMLBase.successful_retcode(sol.retcode) && res < tol
            warn && printstyled(io, " - WARN: "; color=:yellow)
            warn && printstyled(io, "Init failed with code $(sol.retcode) but residual is within tol $(str_significant(res; sigdigits=2)) < $(tol), continue...\n")
        elseif !SciMLBase.successful_retcode(sol.retcode)
            throw(ComponentInitError("Initialization failed. Solver returned $(sol.retcode)"))
        else
            verbose && printstyled(io, " - Initialization successful with residual $(res)\n")
        end

        # Transform back to original space
        u = boundT!(copy(sol.u))

        # Add solved values to the complete dictionary
        init_results = _dededuplicated_free_symbols(SII.variable_symbols(sol), u)
        solved_rows = String[]
        for (sym, val) in init_results
            verbose && push!(solved_rows, ":$sym &=> $(str_significant(val; sigdigits=5, phantom_minus=true))")
            init_state[sym] = val
        end
        verbose && print_aligned_rows(io, solved_rows)
    else
        res = init_residual(cf, init_state; t, initconstraint=constraints)
        verbose && printstyled(io, " - No free variables! Residual $(res)\n")
    end
    if residual isa Ref
        residual[] = res
    end
    if !(res < tol)
        # `res` is a raw ‖du‖ over the stacked (f, g, constraint) system and is not scale
        # invariant (e.g. a `Dt(V_C) = (ω0/C)·Δi` row inflates a roundoff mismatch by ω0/C).
        # Only reject once the Jacobian-row-scaled residual, measured in state-space units,
        # also misses the tolerance. The Jacobian is worth computing only on this failure path.
        fused_constraint = fuse_initconstraints(constraints)
        scaled = _scaled_init_residual(cf, init_state; t, initconstraint=fused_constraint)
        if isnothing(scaled) || !(scaled < tol)
            # name the original model equations that are still off, so the miss is actionable
            # from the error alone; the breakdown is best-effort and must never mask this error
            breakdown = try
                "\n" * _residual_breakdown(cf, init_state; t, initconstraint=fused_constraint)
            catch
                ""
            end
            # `scaled === nothing` means the component was too large for the dense-Jacobian
            # fallback (see `SCALED_JAC_MAXDIM`); report the raw miss without it.
            scaled_str = isnothing(scaled) ? "skipped, model too large" : string(scaled)
            throw(ComponentInitError("Initialized model has a residual larger than specified \
                   tolerance $(res) > $(tol) (Jacobian-scaled: $(scaled_str))! Fix initialization \
                   or increase tolerance to suppress error.$(breakdown)"))
        end
        verbose && printstyled(io, " - Residual $(res) exceeds tol $(tol), but is within tol \
                                    after Jacobian row scaling ($(scaled))\n")
    end

    if warn && underconstrained !== :ignore && !isempty(prob.u0)
        directions = try
            check_uniqueness(sol)
        catch e # e.g. if f is not dual number compatible
            "failed with $(nameof(typeof(e)))"
        end
        if directions isa String
            verbose && printstyled(io, " - Skipped the uniqueness check of the solution: $directions\n")
        elseif !isempty(directions)
            guessed = collect(_dededuplicated_free_symbols(SII.variable_symbols(sol), boundT!(copy(prob.u0))))
            affected = unique(guessed[reduce(vcat, directions)])
            # Parameters and inputs are what one would fix. Directions without any are represented
            # by the variable which moves the most.
            roots = vcat(psym(cf), insym_flat(cf))
            shown = mapreduce(vcat, directions) do idxs
                fixable = filter(((s, _),) -> s ∈ roots, guessed[idxs])
                isempty(fixable) ? guessed[idxs[1:1]] : fixable
            end
            unique!(shown)
            rows = map(shown) do (s, guess)
                ":$s &= $(str_significant(init_state[s]; sigdigits=5)) &(guess $(str_significant(guess; sigdigits=5)))"
            end
            N, degrees_str = maybe_plural(length(directions), "degree")
            printstyled(io, " - WARNING: ", color=:yellow)
            printstyled(io, "The equations leave $N $degrees_str of freedom open at the solution. \
                             The values of these variables depend on the guess:\n")
            print_aligned_rows(io, rows)
            if length(affected) > length(shown)
                N, others_str = maybe_plural(length(affected) - length(shown), "other variable")
                println(io, "   - and $N $others_str")
            end
        end
    end

    # Check for broken bounds using the complete state
    broken_bnds = broken_bounds(cf, init_state, bounds)
    if !isempty(broken_bnds) && warn
        broken_msgs = ["  $sym = $val (bounds: $lb..$ub)" for (sym, val, (lb, ub)) in broken_bnds]
        fullmsg = "Initialized model has broken bounds. Try to adapt the initial guesses!" *
              "\n" * join(broken_msgs, "\n")
        printstyled(io, " - WARNING: ", color=:yellow)
        printstyled(io, fullmsg * "\n")
    end

    # Check for broken observable defaults. This also verifies pinned observables: the
    # value a formula asserted must agree with what the final state actually produces,
    # otherwise the back-init recipe contradicts the model equations.
    # With `constrain_obs_defaults` they were checked up front or are rows of the residual.
    if !constrain_obs_defaults && !isempty(observable_defaults) && warn
        broken_obs = broken_observable_defaults(cf, init_state, observable_defaults; t)
        if !isempty(broken_obs)
            broken_msgs = map(broken_obs) do (sym, def, val)
                origin = sym ∈ pre_formula_obs ? "default" : "pinned by InitFormula"
                "  $sym = $val ($origin: $def)"
            end
            fullmsg = "Initialized model has observables that differ from their specified values:" *
                  "\n" * join(broken_msgs, "\n")
            printstyled(io, " - WARNING: ", color=:yellow)
            printstyled(io, fullmsg * "\n")
        end
    end

    return init_state
end

"""
    drop_determined_obs_defaults!(defaults, cf; t, tol, verbose, io)

Remove the defaults on observables which the observed equations already compute from the
settable defaults. Such a default carries no information, unless it disagrees, which throws a
`ComponentInitError`. A default on an observable which cannot be computed this way stays.
"""
function drop_determined_obs_defaults!(defaults, cf; t, tol, verbose, io)
    obs_defaults = sort!([s for s in keys(defaults) if s ∈ obssym(cf)])
    isempty(obs_defaults) && return defaults

    # walk the observed equations forward, starting from the settable defaults only
    settable = settable_symbols(cf)
    seed = Dict{Symbol,Float64}(s => v for (s, v) in defaults if s ∈ settable)
    isnan(t) || (seed[:t] = t)
    rules = filter(r -> !any(in(settable), r.outsym), get_obsrules(cf))
    computed = resolve_rules(seed, rules; targets=Set(obs_defaults)).vals

    dropped = Symbol[]
    contradictions = String[]
    for s in obs_defaults
        val = get(computed, s, NaN)
        isfinite(val) || continue
        # loose on purpose, the defaults may come from a powerflow solved to a tolerance itself
        if isapprox(val, defaults[s]; atol=max(tol, 1e-6), rtol=1e-6)
            push!(dropped, s)
            delete!(defaults, s)
        else
            push!(contradictions, "  :$s = $(defaults[s]), but the other defaults give $val")
        end
    end
    if !isempty(contradictions)
        throw(ComponentInitError("Defaults on observables contradict the other defaults:\n" *
                                 join(contradictions, "\n")))
    end
    if verbose && !isempty(dropped)
        println(io, " - Drop observable defaults the other defaults determine already: \
                      $(join(repr.(dropped), ", "))")
    end
    defaults
end

# Merge canonical overrides onto the canonical base dict. A `nothing` override removes the entry.
function _merge_overrides(base, overrides)
    merged = isnothing(overrides) ? base : merge(base, overrides)
    filter(p -> !isnothing(p.second), merged)
end

"""
    initialize_component!(cf::ComponentModel;
                          defaults=nothing,
                          guesses=nothing,
                          bounds=nothing,
                          default_overrides=nothing,
                          guess_overrides=nothing,
                          bound_overrides=nothing,
                          additional_initformula=nothing,
                          additional_guessformula=nothing,
                          additional_initconstraint=nothing,
                          writeback=nothing,
                          verbose=true,
                          t=NaN,
                          kwargs...)

Mutating version of [`initialize_component`](@ref). See this docstring for all details.
In contrast to the non mutating version, this function reads in defaults and guesses from the
symbolic metadata and writes the initialized values back in to the metadata.

## Parameters
- `cf`: ComponentModel to initialize
- `defaults`: Optional dictionary to replace all metadata defaults
- `guesses`: Optional dictionary to replace all metadata guesses
- `bounds`: Optional dictionary to replace all metadata bounds
- `default/guess/bound_overrides`: Dict of values that override existing
   default/guess/bound metadata. Use `nothing` as a value for any key to remove
   that metadata entry from the component model.
- `additional_initformula`: Additional initialization formulas to apply beyond those in component metadata.
  InitFormulas compute and set default values, reducing the number of free variables.
- `additional_guessformula`: Additional guess formulas to apply beyond those in component metadata.
  GuessFormulas compute improved initial guesses for free variables, improving solver convergence.
- `additional_initconstraint`: Additional initialization constraints to apply beyond those in component metadata
- `writeback=nothing`: How the result is stored, `:traditional` (default for a component
  which was never initialized) or `:snapshot`, see below.
- `verbose`: Whether to print information during initialization
- `t`: Time at which to solve for steady state. Only relevant for components with explicit time dependency.
- All other `kwargs` are passed to [`initialize_component`](@ref), see its docstring for details!

## Writeback
Both styles solve the same problem and make `NWState(nw)` return the initialized state. They
differ in what is stored in the component.

- `:traditional`: the arguments are written into the component as new defaults, guesses and
  bounds. The solved free symbols are stored as `init`.
- `:snapshot`: the component's metadata stays untouched and the complete result is stored as
  a snapshot. Changing the init problem afterwards (a default, a formula, a constraint) drops
  it.

A component keeps the style of its first init, later calls without the keyword use it again.
`:snapshot` will become the only style in the next breaking release. Details in the
[initialization docs](@ref "What the mutating version stores").
"""
function initialize_component!(cf;
                              defaults=nothing,
                              guesses=nothing,
                              bounds=nothing,
                              default_overrides=nothing,
                              guess_overrides=nothing,
                              bound_overrides=nothing,
                              additional_initformula=nothing,
                              additional_guessformula=nothing,
                              additional_initconstraint=nothing,
                              writeback=nothing,
                              verbose=true,
                              t=NaN,
                              io=stdout,
                              kwargs...)
    if writeback ∉ (nothing, :traditional, :snapshot)
        throw(ArgumentError("writeback has to be :traditional or :snapshot, got $(repr(writeback))."))
    end
    # an explicit keyword wins over the style of the component, which wins over :traditional
    previous = writeback_style(cf)
    style = something(writeback, previous, :traditional)
    if !isnothing(previous) && previous != style
        note = ""
        if previous === :traditional
            note = " Defaults written by a traditional init stay in the metadata and are read \
                    like the defaults of the model."
        end
        @warn "Component $(cf.name) has writeback style $(repr(previous)) and is now initialized \
               with writeback=$(repr(style)), which switches its style.$note"
    end
    # the style holds from here on, also if the solve fails. The result of an earlier init goes
    # as well, so a failed solve leaves none behind.
    set_writeback_style!(cf, style)
    if style === :traditional
        strip_inits!(cf)
    else
        invalidate_snapshot!(cf)
    end

    if style === :traditional
        # the arguments go into the metadata, the solve then reads everything from there.
        # Metadata is stored on canonical symbols, so everything passed in is compared as such.
        am = get_aliasmap(cf)
        defaults = canonicalize_valuedict(am, defaults; what=:default, verbose, io)
        guesses  = canonicalize_valuedict(am, guesses; what=:guess, on_conflict=:keepfirst, verbose, io)
        bounds   = canonicalize_bounds(am, bounds; verbose, io)
        default_overrides = canonicalize_valuedict(am, default_overrides; what=:default, verbose, io)
        guess_overrides   = canonicalize_valuedict(am, guess_overrides; what=:guess, on_conflict=:keepfirst, verbose, io)
        bound_overrides   = canonicalize_bounds(am, bound_overrides; verbose, io)

        provided_defaults = _merge_overrides(something(defaults, get_defaults_dict(cf)), default_overrides)
        provided_guesses  = _merge_overrides(something(guesses, get_guesses_dict(cf)), guess_overrides)
        provided_bounds   = _merge_overrides(something(bounds, get_bounds_dict(cf)), bound_overrides)
        _sync_metadata!(cf, provided_defaults, get_defaults_dict, set_default!, delete_default!, "default", verbose, io)
        _sync_metadata!(cf, provided_guesses,  get_guesses_dict,  set_guess!,   delete_guess!,   "guess",   verbose, io)
        _sync_metadata!(cf, provided_bounds,   get_bounds_dict,   set_bounds!,  delete_bounds!,  "bounds",  verbose, io)

        # reset the kw for the inner non-mutating call
        defaults = guesses = bounds = nothing
        default_overrides = guess_overrides = bound_overrides = nothing
    end

    # make sure to get back the final defaults/guesses after applying formulas
    _final_defaults = Ref{Dict{Symbol,Float64}}()
    _final_guesses = Ref{Dict{Symbol,Float64}}()

    init_state = initialize_component(
        cf;
        defaults,
        guesses,
        bounds,
        default_overrides,
        guess_overrides,
        bound_overrides,
        additional_initformula,
        additional_guessformula,
        additional_initconstraint,
        verbose,
        t,
        _final_defaults,
        _final_guesses,
        io,
        kwargs...
    )

    if style === :traditional
        # Write back only formula outputs that *overrode* a pre-existing default. Init formulas
        # are strong and may overpower a default, and such an override must persist as a default.
        # Fresh formula outputs (no prior default) are deliberately NOT written here: they are
        # already in `init_state` (a formula output is fixed, so it survives the solve untouched)
        # and the init writeback below turns them into `init` metadata. This means (a) formulas
        # never inflate the set of defaults, and (b) a "weak" formula that only writes when
        # no default exists will not self-lock by persisting its own output as a default.
        for (sym, val) in _final_defaults[]
            if has_default(cf, sym) && get_default(cf, sym) != val
                set_default!(cf, sym, val)
            end
        end
        for (sym, val) in _final_guesses[]
            if !has_guess(cf, sym) || get_guess(cf, sym) != val
                set_guess!(cf, sym, val)
            end
        end
        for (sym, val) in init_state
            has_default(cf, sym) || set_init!(cf, sym, val)
        end
    else # style === :snapshot
        # the model's defaults, guesses and bounds stay untouched
        set_metadata!(cf, :init_snapshot, Dict{Symbol,Float64}(init_state))
    end

    cf
end
function _sync_metadata!(cf, provided, get_orig_fn, set_fn!, remove_fn!, type_name, verbose, io)
    isnothing(provided) && return

    original = get_orig_fn(cf)

    # Identify keys to be added/updated/removed
    provided_keys = Set(keys(provided))
    original_keys = Set(keys(original))

    missing_keys = setdiff(original_keys, provided_keys)
    new_keys = setdiff(provided_keys, original_keys)
    common_keys = intersect(provided_keys, original_keys)
    changed_keys = filter(k -> provided[k] != original[k], collect(common_keys))

    # Remove missing keys
    for sym in missing_keys
        remove_fn!(cf, sym)
        verbose && println(io, "Removed $type_name for $sym (was $(original[sym]))")
    end

    # Add new keys
    for sym in new_keys
        set_fn!(cf, sym, provided[sym])
        verbose && println(io, "Added $type_name for $sym: $(provided[sym])")
    end

    # Update changed keys
    for sym in changed_keys
        set_fn!(cf, sym, provided[sym])
        verbose && println(io, "Updated $type_name for $sym: $(original[sym]) → $(provided[sym])")
    end
end


"""
    init_residual(cf::ComponentModel, [state=get_defaults_or_inits_dict(cf)];
                  t=NaN, verbose=false, initconstraint=nothing)

Calculates the residual |du| for the given component model using the values provided.
If no state dictionary is provided, it uses the values from default/init [Metadata](@ref).
The residual includes `initconstraint`, or the init constraints from the metadata if it is `nothing`.

If `verbose=true` prints the residual of every single state.

See also [`initialize_component`](@ref).
"""
function init_residual(cf::ComponentModel, state=get_defaults_or_inits_dict(cf); t=NaN, verbose=false,
                       io=stdout, initconstraint=nothing)
    if isnothing(initconstraint) && has_initconstraint(cf)
        initconstraint = get_initconstraints(cf)
    end
    fused_constraint = fuse_initconstraints(collect_as(InitConstraint, initconstraint))
    res, eqsyms = _init_residual_vec(cf, state; t, initconstraint=fused_constraint)

    verbose && print_aligned_group(io, "Residual per model equation:", _residual_rows(res, eqsyms))

    resnorm = LinearAlgebra.norm(res)
    if isnan(resnorm)
        err_str = if isnan(t)
            "Residual of component is NaN at t=NaN! Maybe your system has \
                explicit time dependency? Try specifying kw argument t to decide on time."
        else
            "Residual of component is NaN, which should not happen for an initialized system!"
        end
        throw(ComponentInitError(err_str))
    end
    return resnorm
end

# Residual vector of the *original* model equations (one per state, output and init
# constraint) at `state`, together with the matching equation symbols. Shared by
# `init_residual` and the tolerance-miss diagnostic in `initialize_component`.
function _init_residual_vec(cf::ComponentModel, state; t=NaN, initconstraint)
    needed_symbols = Set(vcat(
        sym(cf),                                # states
        filter(s->!is_unused(cf, s), psym(cf)), # used parameters
        insym_flat(cf),                         # inputs
        outsym_flat(cf)                         # outputs
    ))

    missing = setdiff(needed_symbols, keys(state))
    if !isempty(missing)
        throw(ArgumentError("State dictionary is missing required symbols: $missing. \
                             These symbols need values to calculate the residual."))
    end

    outs = Tuple(Float64[get(state, s, NaN) for s in sv] for sv in outsym_normalized(cf))
    u = Float64[get(state, s, NaN) for s in sym(cf)]
    ins = Tuple(Float64[get(state, s, NaN) for s in sv] for sv in insym_normalized(cf))
    p = Float64[get(state, s, NaN) for s in psym(cf)]

    additional_cf, additional_Neqs = _init_additional_constraint(cf, initconstraint, 0)

    Nout = reduce(+, outdim(cf))
    res = zeros(dim(cf) + Nout + additional_Neqs)
    fill!(res, NaN)

    res_fg = @views res[1:dim(cf)]
    res_out = @views res[dim(cf)+1:dim(cf)+Nout]
    res_add = @views res[dim(cf)+Nout+1:end]

    # buffer to store the calculated output at point
    out_calc = map(outs) do out
        buf = similar(out)
        fill!(buf, NaN) # fill with NaN
    end
    compfg(cf)(out_calc, res_fg, u, ins, p, t)

    # difference between calculated outputs and provided outputs
    res_out .= RecursiveArrayTools.ArrayPartition(out_calc...) .- RecursiveArrayTools.ArrayPartition(outs...) # compare to calculated ouputs

    additional_cf(res_add, outs, u, ins, p, t) # apply additional constraints

    # tag each equation with its kind: a state and an output can share a symbol (e.g. a
    # promoted output), so the bare symbol alone would be ambiguous in the breakdown.
    eqsyms = vcat(
        [(s, "state")  for s in sym(cf)],
        [(s, "output") for s in outsym_flat(cf)],
        [("init constraint $i", "constraint") for i in 1:additional_Neqs],
    )
    res, eqsyms
end

_residual_rows(res, eqsyms) = ["[$kind] &:$s &=> $(str_significant(res[i]; sigdigits=5, phantom_minus=true))"
                               for (i, (s, kind)) in enumerate(eqsyms)]

# Aligned per-equation residual as a plain multi-line string, for embedding in an error
# message. Recomputes the residual; used only on the failure path, so cost is irrelevant.
function _residual_breakdown(cf::ComponentModel, state; t=NaN, initconstraint)
    res, eqsyms = _init_residual_vec(cf, state; t, initconstraint)
    "Residual per model equation:\n" * join("  " .* align_strings(_residual_rows(res, eqsyms)), "\n")
end

# Additional init-constraint callable plus its equation count. `chunksize` sizes the
# internal DiffCaches: 0 is fine for plain Float64 evaluation (`_init_residual_vec`), while
# the AD-able closure passes the width of `z` so ForwardDiff duals fit.
function _init_additional_constraint(cf, c, chunksize)
    Neqs = isnothing(c) ? 0 : dim(c)
    prep_initiconstraint(cf, c, chunksize), Neqs # prep is a noop for c === nothing
end

# AD-able core of the stacked (f, g, init-constraint) residual. Same equations and ordering
# as `_init_residual_vec`, but expressed as a function of z = [u; ins...; outs...] with the
# parameters and time held fixed. Backs both the residual value and the Jacobian used for
# the scale-invariant tolerance check. See `_scaled_init_residual`.
function _init_residual_closure(cf, state; t=NaN, initconstraint)
    u0    = Float64[get(state, s, NaN) for s in sym(cf)]
    ins0  = Tuple(Float64[get(state, s, NaN) for s in sv] for sv in insym_normalized(cf))
    outs0 = Tuple(Float64[get(state, s, NaN) for s in sv] for sv in outsym_normalized(cf))
    p     = Float64[get(state, s, NaN) for s in psym(cf)]

    Nu   = dim(cf)
    Nout = sum(length, outs0)
    z0   = vcat(u0, ins0..., outs0...)

    # z-layout is [u; ins...; outs...]; precompute the block ranges once (on Float64)
    off = Nu
    in_ranges = map(ins0) do v
        r = (off+1):(off+length(v)); off += length(v); r
    end
    out_ranges = map(outs0) do v
        r = (off+1):(off+length(v)); off += length(v); r
    end

    additional_cf, additional_Neqs = _init_additional_constraint(cf, initconstraint, length(z0))
    Neqs = Nu + Nout + additional_Neqs
    fgf  = compfg(cf)

    function f!(res, z)
        # slice z back into state/inputs/outputs; views inherit z's eltype for AD
        u    = @view z[1:Nu]
        ins  = map(r -> @view(z[r]), in_ranges)
        outs = map(r -> @view(z[r]), out_ranges)

        res_fg  = @view res[1:Nu]
        res_out = @view res[Nu+1:Nu+Nout]
        res_add = @view res[Nu+Nout+1:end]

        out_calc = map(r -> similar(res_fg, length(r)), out_ranges)
        fgf(out_calc, res_fg, u, ins, p, t)
        res_out .= RecursiveArrayTools.ArrayPartition(out_calc...) .-
                   RecursiveArrayTools.ArrayPartition(outs...)
        additional_cf(res_add, outs, u, ins, p, t)
        nothing
    end

    f!, z0, Neqs
end

# Jacobian-row-scaled residual of the stacked init system at `state`. Unlike the free-
# variable Jacobian in `_solve_scaled`, the columns here are the full state z = [u; ins;
# outs], so the scaled norm is independent of which variables happened to be free -- it is
# the same whether a value was solved for or set by an init formula. See `_row_scales`.
# Used only on the failure path. Returns `nothing` for an oversized component whose dense
# Jacobian would be too large (see `SCALED_JAC_MAXDIM`); components are normally tiny.
function _scaled_init_residual(cf, state; t=NaN, initconstraint)
    f!, z0, Neqs = _init_residual_closure(cf, state; t, initconstraint)
    max(Neqs, length(z0)) > SCALED_JAC_MAXDIM && return nothing
    res = zeros(Neqs)
    f!(res, z0)
    J = ForwardDiff.jacobian(f!, zeros(Neqs), z0)
    LinearAlgebra.norm(res ./ _row_scales(J))
end

function broken_bounds(cf, state=get_defaults_or_inits_dict(cf), bounds=get_bounds_dict(cf))
    vals = get_initial_state(cf, state, keys(bounds))

    broken = []
    for (val, sym, bound) in zip(vals, keys(bounds), values(bounds))
        if !bounds_satisfied(val, bound)
            push!(broken, (sym, val, bound))
        end
    end
    broken
end
function bounds_satisfied(val, bounds)
    @assert length(bounds) == 2
    !isnothing(val) && !isnan(val) && first(bounds) ≤ val ≤ last(bounds)
end

function broken_observable_defaults(cf, state=get_defaults_or_inits_dict(cf), defaults=get_defaults_dict(cf); t=NaN)
    obs_defaults = filter(p -> p.first ∈ obssym(cf), pairs(defaults))
    vals = get_initial_state(cf, state, keys(obs_defaults); missing_val=NaN, t)

    broken = []
    for (val, sym, def) in zip(vals, keys(obs_defaults), values(obs_defaults))
        # a NaN recompute means the value cannot be verified (an unresolvable input, or a
        # time-dependent observable evaluated at t=NaN), which is not evidence of a
        # contradiction. A time-dependent observable *does* verify when init ran at a given `t`.
        if !isnan(val) && !isapprox(val, def; atol=1e-10, rtol=1e-10)
            push!(broken, (sym, def, val))
        end
    end
    broken
end


initialize_docstring = raw"""
    initialize_componentwise[!](
        nw::Network;
        default_overrides=nothing,
        guess_overrides=nothing,
        bound_overrides=nothing,
        additional_initformula=nothing,
        additional_guessformula=nothing,
        additional_initconstraint=nothing,
        constrain_obs_defaults=false,
        underconstrained=:error,
        writeback=nothing,
        verbose=false,
        subverbose=false,
        warn=true,
        tol=1e-10,
        nwtol=1e-10,
        t=NaN,
        subalg=nothing,
        subsolve_kwargs=nothing,
        parallel=false,
        vset=[VIndex(i) for i in 1:nv(nw)],
        eset=[EIndex(i) for i in 1:ne(nw)],
    ) :: NWState

Initialize a network by solving initialization problems for each component individually,
then verifying the combined solution works for the full network.

There are two versions of that function: a mutating one (!-at the end of name) and a non-mutating version.
The mutating version uses `initialize_component!` internally, the non-mutating one `initialize_component`.
When the mutating version is used, `NWState(nw)` after initialization will return the same initialized
state again, as it is stored in the metadata.

## Parameters
- `nw`: The network to initialize
- `default_overrides`: Dictionary mapping symbolic indices to values that should be used as defaults.
  Use `nothing` as a value for any key to remove that default.
- `guess_overrides`: Dictionary mapping symbolic indices to values to use as initial guesses.
  Use `nothing` as a value for any key to remove that guess.
- `bound_overrides`: Dictionary mapping symbolic indices to bounds for constrained variables.
  Use `nothing` as a value for any key to remove those bounds.
- `additional_initformula`: Dictionary mapping component indices (VIndex/EIndex) to additional initialization formulas.
  InitFormulas compute and set default values, reducing the number of free variables.
- `additional_guessformula`: Dictionary mapping component indices (VIndex/EIndex) to additional guess formulas.
  GuessFormulas compute improved initial guesses for free variables, improving solver convergence.
- `additional_initconstraint`: Dictionary mapping component indices (VIndex/EIndex) to additional initialization constraints.
- `constrain_obs_defaults`: Whether defaults on observables become init constraints,
  see [`initialize_component`](@ref).
- `underconstrained`: What happens for a component whose equations cannot determine all its free
  variables, see [`initialize_component`](@ref).
- `writeback`: Only for the mutating version: how each component stores its result,
  `:traditional` or `:snapshot`, see [`initialize_component!`](@ref).
- `verbose`: Whether to print information about each component initialization
- `subverbose`: Whether to print detailed information within component initialization. Can be Vector [VIndex(1), EIndex(3), ...] for selective output
- `warn`: Whether to print warnings when a component initialization stalls or fails within tolerance
- `tol`: Tolerance for individual component residuals. Checked against the raw residual
  `‖du‖` first, then (on a miss) against the Jacobian-row-scaled residual; both must miss to throw.
- `nwtol`: Tolerance for the full network residual, with the same raw-then-scaled fallback as `tol`.
- `t`: Time at which to evaluate the system
- `subalg`: Nonlinear solver algorithm to use for component initialization. Defaults to `NetworkDynamics.default_compinit_alg()` (`FastShortcutNLLSPolyalg` with pivoted QR factorization). If the primary solve fails or stalls, it is automatically retried with residual rescaling (Jacobian row norms) and the better solution is kept. Can be passed as single value or dict mapping VIndex/EIndex to alg (non-existent keys use default).
- `subsolve_kwargs`: Additional keyword arguments passed to the SciML `solve` function for component initialization.
  Can be passed as single value or dict mapping VIndex/EIndex to kwargs (non-existent keys use empty kwargs `(;)`).
- `parallel=false`: (Experimental) Whether to initialize components in parallel using multithreading.
- `vset`: Vector of VIndex values specifying which vertices to initialize (defaults to all vertices).
- `eset`: Vector of EIndex values specifying which edges to initialize (defaults to all edges).

## Returns
- `NWState`: A fully initialized network state that can be used for simulation

## Example of two-step initialization
```julia
# First solve a static model
static_model = create_static_network(...)
static_state = find_fixpoint(static_model)

# Extract interface values and use them to initialize dynamic model
interface_vals = interface_values(static_state)
dynamic_model = create_dynamic_network(...)
dyn_state = initialize_componentwise(dynamic_model, default_overrides=interface_vals)

# Simulate the dynamic model from this initialized state
prob = ODEProblem(dynamic_model, dyn_state, tspan)
sol = solve(prob)
```

See also: [`initialize_component`](@ref), [`interface_values`](@ref), [`find_fixpoint`](@ref)
"""
@doc initialize_docstring
initialize_componentwise!(nw; kwargs...) = _initialize_componentwise(Val{true}(), nw; kwargs...)
@doc initialize_docstring
initialize_componentwise(nw; kwargs...) = _initialize_componentwise(Val{false}(), nw; kwargs...)
function _initialize_componentwise(
    mutating,
    nw::Network;
    default_overrides=nothing,
    guess_overrides=nothing,
    bound_overrides=nothing,
    additional_initformula=nothing,
    additional_guessformula=nothing,
    additional_initconstraint=nothing,
    constrain_obs_defaults=false,
    underconstrained=:error,
    writeback=nothing,
    verbose=false,
    subverbose=false,
    warn=true,
    tol=1e-10,
    nwtol=1e-10,
    t=NaN,
    subalg=nothing,
    subsolve_kwargs=nothing,
    parallel=false,#(ne(nw) + nv(nw)) > 200,
    vset=[VIndex(i) for i in 1:nv(nw)],
    eset=[EIndex(i) for i in 1:ne(nw)],
)
    # Check for aliased components in mutating mode
    if mutating == Val{true}()
        has_aliased_v = !isempty(nw.im.aliased_vertexms)
        has_aliased_e = !isempty(nw.im.aliased_edgems)
        if has_aliased_v || has_aliased_e
            component_type = if has_aliased_v && has_aliased_e
                "vertices and edges"
            elseif has_aliased_v
                "vertices"
            else
                "edges"
            end
            throw(ArgumentError("""
                Cannot use mutating initialization (initialize_componentwise!) with aliased components!

                Your network contains aliased $component_type (the same component object
                is referenced at multiple indices). When using the mutating version,
                initialization would modify the shared component's metadata, causing all
                aliased instances to have identical initialization values.

                Solutions:
                1. Use the non-mutating version: initialize_componentwise(nw, ...)
                2. Reconstruct the network with dealias=true: Network(g, vertexm, edgem; dealias=true)
                3. Manually copy component models before creating the network
                """))
        end
    end

    initfun = if mutating == Val{true}()
        initialize_component!
    else
        initialize_component
    end
    fullstate = if mutating == Val{true}()
        nothing
    else
        Dict{SymbolicIndex, Float64}()
    end
    statelock = ReentrantLock()

    # dict might be provided as VIndex(:foo) so we need to resolve comp names
    subalg = _resolve_subargument_dict(nw, subalg)
    subsolve_kwargs = _resolve_subargument_dict(nw, subsolve_kwargs)

    # resolve `default_from` metadata into baked weak InitFormulas, merged into the per-component
    # additional_initformula map — a pre-pass so it runs before any init task (order-independent,
    # reads only params/defaults). No-op unless some component declares `default_from`.
    additional_initformula = resolve_default_from(nw, additional_initformula, default_overrides; verbose)

    # to improve type stability, we split the overrides into v/e parts only once
    # TODO: might be solve by EIndex/VIndex ADT
    default_v_overrides, default_e_overrides = _split_overrides(default_overrides)
    guess_v_overrides, guess_e_overrides = _split_overrides(guess_overrides)
    bound_v_overrides, bound_e_overrides = _split_overrides(bound_overrides)

    tasks = SpinTask[]

    for vi in vset
        task = SpinTask("Initialize $vi") do io
            _comp = nw[vi]
            _default_overrides = _filter_overrides(nw, vi, default_v_overrides)
            _guess_overrides = _filter_overrides(nw, vi, guess_v_overrides)
            _bound_overrides = _filter_overrides(nw, vi, bound_v_overrides)
            _add_initformula=isnothing(additional_initformula) ? nothing : get(additional_initformula, vi, nothing)
            _add_guessformula=isnothing(additional_guessformula) ? nothing : get(additional_guessformula, vi, nothing)
            _add_initconstraint=isnothing(additional_initconstraint) ? nothing : get(additional_initconstraint, vi, nothing)
            _subverbose = _determine_subverbose(subverbose, vi)
            _alg = _determine_subargument(subalg, vi, nothing)
            _solve_kwargs = _determine_subargument(subsolve_kwargs, vi, (;))
            rescapture = Ref{Float64}(NaN) # residual for the component

            substate = initfun(
                _comp,
                default_overrides=_default_overrides,
                guess_overrides=_guess_overrides,
                bound_overrides=_bound_overrides,
                additional_initformula=_add_initformula,
                additional_guessformula=_add_guessformula,
                additional_initconstraint=_add_initconstraint,
                constrain_obs_defaults=constrain_obs_defaults,
                underconstrained=underconstrained,
                writeback=writeback,
                verbose=_subverbose,
                warn=warn,
                t=t,
                tol=tol,
                residual=rescapture,
                alg=_alg,
                solve_kwargs=_solve_kwargs,
                io=io,
            )
            _merge_wrapped!(fullstate, substate, vi, statelock)
            _residual_vs_tol(rescapture[], tol) # shown as the result of the task
        end
        push!(tasks, task)
    end

    for ei in eset
        task = SpinTask("Initialize $ei") do io
            _comp = nw[ei]
            _default_overrides = _filter_overrides(nw, ei, default_e_overrides)
            _guess_overrides = _filter_overrides(nw, ei, guess_e_overrides)
            _bound_overrides = _filter_overrides(nw, ei, bound_e_overrides)
            _add_initformula=isnothing(additional_initformula) ? nothing : get(additional_initformula, ei, nothing)
            _add_guessformula=isnothing(additional_guessformula) ? nothing : get(additional_guessformula, ei, nothing)
            _add_initconstraint=isnothing(additional_initconstraint) ? nothing : get(additional_initconstraint, ei, nothing)
            _subverbose = _determine_subverbose(subverbose, ei)
            _alg = _determine_subargument(subalg, ei, nothing)
            _solve_kwargs = _determine_subargument(subsolve_kwargs, ei, (;))
            rescapture = Ref{Float64}(NaN) # residual for the component

            substate = initfun(
                _comp,
                default_overrides=_default_overrides,
                guess_overrides=_guess_overrides,
                bound_overrides=_bound_overrides,
                additional_initformula=_add_initformula,
                additional_guessformula=_add_guessformula,
                additional_initconstraint=_add_initconstraint,
                constrain_obs_defaults=constrain_obs_defaults,
                underconstrained=underconstrained,
                writeback=writeback,
                verbose=_subverbose,
                warn=warn,
                t=t,
                tol=tol,
                residual=rescapture,
                alg=_alg,
                solve_kwargs=_solve_kwargs,
                io=io,
            )
            _merge_wrapped!(fullstate, substate, ei, statelock)
            _residual_vs_tol(rescapture[], tol) # shown as the result of the task
        end
        push!(tasks, task)
    end

    if parallel
        bthreads = BLAS.get_num_threads()
        BLAS.set_num_threads(1)
        try
            if stdout isa Base.TTY # check if print backend supports deletion
                run_fancy(tasks; verbose)
            else
                run_plain(tasks; verbose)
            end
        catch e
            if e isa SubtaskError
                printstyled(stderr, VSET_ESIT_ERR_HINT, color=:red)
            end
            rethrow(e)
        finally
            BLAS.set_num_threads(bthreads)
        end
    else
        try
            run_sequential(tasks; verbose)
        catch e
            if e isa ComponentInitError
                printstyled(stderr, VSET_ESIT_ERR_HINT, color=:red)
            end
            rethrow(e)
        end
    end

    s0 = if mutating == Val{true}()
        NWState(nw)
    else
        usyms = SII.variable_symbols(nw)
        psyms = SII.parameter_symbols(nw)
        _uflat = [haskey(fullstate, s) ? fullstate[s] : NaN for s in usyms]
        _pflat = [haskey(fullstate, s) ? fullstate[s] : NaN for s in psyms]
        NWState(nw, _uflat, _pflat)
    end

    # Calculate the residual for the initialized state
    du = ones(length(uflat(s0)))
    nw(du, uflat(s0), pflat(s0), t)
    resid = LinearAlgebra.norm(du)

    if !(resid < nwtol)
        # `resid` is a raw ‖du‖ and not scale invariant: a state like `Dt(V_C) = (ω0/C)·Δi`
        # inflates a roundoff-level mismatch by ω0/C, making `nwtol` unreachable at an
        # otherwise converged point. Fall back to the Jacobian-row-scaled residual, which
        # measures the miss in state-space units. Dense AD Jacobian, so only on failure.
        scaled = _scaled_network_residual(nw, du, s0, t)
        if isnothing(scaled)
            # network too large for a dense Jacobian scale check; report the raw miss
            throw(NetworkInitError("Initialized network has a residual larger than $nwtol: \
                   $(resid)! (Network exceeds $(SCALED_NW_MAXDIM) states, so the \
                   Jacobian-row-scaled fallback check was skipped. If this is a scaling \
                   artifact of stiff equations, loosen `nwtol`.) Fix initialization or \
                   increase tolerance to suppress error."))
        elseif !(scaled < nwtol)
            throw(NetworkInitError("Initialized network has a residual larger than $nwtol: \
                   $(resid) (Jacobian-scaled: $(scaled))! Fix initialization or increase \
                   tolerance to suppress error."))
        end
        verbose && println("Initialized network with residual $(resid), within tol $(nwtol) \
                            after Jacobian row scaling ($(scaled)).")
    else
        verbose && println("Initialized network with residual $(resid)!")
    end
    s0
end
function _residual_vs_tol(res, tol)
    res_str = str_significant(res; sigdigits=2)
    tol_str = str_significant(tol; sigdigits=2)
    if res < tol
        "residual $res_str < $tol_str"
    else
        # initialize_component throws unless the scaled residual is within tol
        "residual $res_str > $tol_str, but within tol after Jacobian scaling"
    end
end
VSET_ESIT_ERR_HINT = "\nHint: Init failed for some components. For debugging, consider passing `vset` and `eset` keywords to run init routine on a subset of network components!\n"
_filter_overrides(_, _, ::Nothing) = nothing
function _filter_overrides(nw, filteridx, dict::AbstractDict)
    filtered = Dict{Symbol, valtype(dict)}()
    for (key, val) in dict
        if filteridx.compidx == resolvecompidx(nw, key)
            filtered[key.subidx] = val
        end
    end
    filtered
end
_split_overrides(::Nothing) = nothing, nothing
function _split_overrides(dict)
    voverrides = Dict{VIndex{Int,Symbol}, valtype(dict)}()
    eoverrides = Dict{EIndex{Int,Symbol}, valtype(dict)}()
    for (key, val) in dict
        if key isa VIndex{Int,Symbol}
            voverrides[key] = val
        elseif key isa EIndex{Int,Symbol}
            eoverrides[key] = val
        else
            error("Overrides must be provided as SymbolicIndex{Int,Symbol} (VIndex or EIndex)! Got $key instead.")
        end
    end
    voverrides, eoverrides
end
function _merge_wrapped!(fullstate, substate, wrapper, lock)
    idxconstructor = idxtype(wrapper)
    @lock lock begin
        for (key, val) in substate
            fullstate[idxconstructor(wrapper.compidx, key)] = val
        end
    end
    nothing
end
_merge_wrapped!(::Nothing, _, _, _) = nothing
_determine_subverbose(subverbose::Bool, _) = subverbose
_determine_subverbose(subverbose::AbstractVector, idx) = idx ∈ subverbose
_determine_subverbose(subverbose, idx) = idx == subverbose

_determine_subargument(subargument::Nothing, idx, default) = default
_determine_subargument(subargument::AbstractDict, idx, default) = get(subargument, idx, default)
_determine_subargument(subargument, idx, default) = subargument

_resolve_subargument_dict(nw, nodict) = nodict # no dict
_resolve_subargument_dict(nw, gooddict::AbstractDict{<:SymbolicIndex{Int}}) = gooddict
function _resolve_subargument_dict(nw, dict::AbstractDict)
    if any(t -> !(t isa SymbolicIndex{Int}), keys(dict))
        if any(t -> !(t isa SymbolicIndex), keys(dict))
            throw(ArgumentError("property-dict must have VIndex/EIndex as keys!"))
        end
        resolved_dict = Dict{SymbolicIndex{Int}, Any}()
        for (k, v) in pairs(dict)
            resolvedidx = idxtype(k)(resolvecompidx(nw, k))
            resolved_dict[resolvedidx] = v
        end
        return resolved_dict
    else
        return dict
    end
end

"""
    interface_values(s::NWState) :: OrderedDict{SymbolicIndex, Float64}

Extract all interface values (inputs and outputs) from a network state and return them as
a dictionary mapping symbolic indices to their values.

This function is particularly useful in two-step initialization workflows where you want to:
1. Solve a simplified static model first (using [`find_fixpoint`](@ref))
2. Use the resulting interface values to initialize a more complex dynamic model componentwise.

In that scenario, use `interface_values` for the `default_overrides` argument of
[`initialize_componentwise`](@ref).

See also: [`initialize_componentwise`](@ref), [`find_fixpoint`](@ref) and [`initialize_component`](@ref).
"""
function interface_values(s::NWState)
    nw = extract_nw(s)
    interface_syms = SymbolicIndex[]
    for vi in 1:nv(nw)
        cm = nw[VIndex(vi)]
        syms  = VIndex.(vi, Iterators.flatten((insym_flat(cm), outsym_flat(cm))))
        append!(interface_syms, syms)
    end
    for ei in 1:ne(nw)
        cm = nw[EIndex(ei)]
        syms = EIndex.(ei, Iterators.flatten((insym_flat(cm), outsym_flat(cm))))
        append!(interface_syms, syms)
    end
    @assert allunique(interface_syms) "Interface symbols should be unique!"
    OrderedDict(interface_syms .=> s[interface_syms])
end

# same vertices and same edges at the same indices, regardless of the graph type
_same_topology(a::Network, b::Network) = nv(a) == nv(b) && a.im.edgevec == b.im.edgevec

"""
    set_interface_defaults!(nw::Network, s::NWState; verbose=false)

Sets the **interface** (i.e., node and edge inputs/outputs) defaults of a given
network to the ones defined by the given state. Notably, while the graph
topology and interface dimensions of the target network `nw` and the source
network of `s` must be identical, the systems may differ in the dynamical
components.

This is mainly intended for initialization purposes: solve the interface values
with a simpler -- possibly static -- network and "transfer" the steady state
interface values to the full network.
"""
function set_interface_defaults!(nw::Network, s::NWState; verbose=false)
    @argcheck _same_topology(s.nw, nw) "Graphs musst have the same structure (same edges in the same order)!"
    verbose && println("Setting the interface defaults:")
    values = Dict{SymbolicIndex, Float64}()
    for (idxs, _Index, comp) in ((1:nv(nw), VIndex, "Vertex"), (1:ne(nw), EIndex, "Edge"))
        for i in idxs
            target = nw[_Index(i)]
            source = s.nw[_Index(i)]

            tsyms = _Index(i, outsym_flat(target)) |> collect
            svals = s[_Index(i, outsym_flat(source))]
            @assert length(tsyms) == length(svals) "$comp $i: Source network has $(length(svals)) outputs, but target network has $(length(tsyms)) outputs!"
            for (tsym, sval) in zip(tsyms, svals)
                values[tsym] = sval
                verbose && println("  $comp $(lpad(i, length(repr(idxs[end])))) \
                                    output: $(tsym.subidx) => $sval")
            end

            tsyms = _Index(i, insym_flat(target)) |> collect
            svals = s[_Index(i, insym_flat(source))]
            @assert length(tsyms) == length(svals) "$comp $i: Source network has $(length(svals)) inputs, but target network has $(length(tsyms)) inputs!"
            for (tsym, sval) in zip(tsyms, svals)
                values[tsym] = sval
                verbose && println("  $comp $(lpad(i, length(repr(idxs[end])))) \
                                    input:  $(tsym.subidx) => $sval")
            end
        end
    end
    for (sym, val) in values
        set_default!(nw, sym, val)
    end
    nw
end

# Row scales for the scale-invariant residual checks: scaleᵢ = max(‖J[i,:]‖, 1).
# A raw ‖du‖ threshold is not scale invariant: an equation like `Dt(V_C) = (ω0/C)·Δi`
# inflates a roundoff-level current mismatch by ω0/C, so `tol` is unreachable even at a
# perfectly converged point. Dividing each row by its Jacobian row norm measures the
# residual in state-space units instead and recovers that factor.
#
# The floor is 1, not the 1e-10 used in `_solve_scaled`: as a *weighting* for a solve,
# amplifying an insensitive row is harmless, but as an *acceptance criterion* it would turn
# an equation that barely depends on the free variables into a spurious failure. A floor of
# 1 keeps the scaled norm ≤ the raw norm, so the check can only ever relax the tolerance.
_row_scales(J) = [max(LinearAlgebra.norm(@view J[i, :]), 1.0) for i in axes(J, 1)]

# The *dense* component fallback (`_scaled_init_residual`) builds a `Neqs × Ncols` ForwardDiff
# Jacobian; above this dimension we decline (return `nothing`) so a pathologically large
# component cannot allocate `8·N²` bytes on the failure path (~128 MB at the cutoff).
# Components are normally tiny, so this is belt-and-suspenders. The network path does not use
# this -- it streams (see `_streaming_row_scales`) and has its own, much larger, compute cap.
const SCALED_JAC_MAXDIM = 4096

# Compute cap for the *streaming* network fallback. Streaming keeps memory at O(Neqs·chunk),
# so this is not a memory limit but a bound on runtime: the row scales cost ~N/chunk RHS
# evaluations (no sparsity coloring is available to do better). Above this the caller degrades
# to the raw check rather than spend a long time scaling a residual on a failed init.
const SCALED_NW_MAXDIM = 50_000

# Row-norm scales `max(‖J[i,:]‖, 1)` WITHOUT materializing the dense Jacobian. Forward-mode AD
# yields `J` one column-block at a time; a row norm is a sum-of-squares reduction across
# columns, so we stream blocks of width `chunk` and accumulate into a length-`Neqs` vector.
# Memory is O(Neqs·chunk) instead of O(Neqs·N). `f!` is the in-place residual `f!(y, x)`.
function _streaming_row_scales(f!, y, x; chunk::Int=12)
    N = length(x)
    c = min(chunk, N)
    backend = DI.AutoForwardDiff()
    tx = ntuple(_ -> zeros(N), c)              # reused unit-vector (input) tangent buffers
    ty = ntuple(_ -> similar(y), c)            # reused output tangent buffers (the columns)
    ybuf = similar(y)
    prep = DI.prepare_pushforward(f!, ybuf, backend, x, tx)
    rownorm2 = zeros(length(y))
    for block in Iterators.partition(1:N, c)
        for k in 1:c
            fill!(tx[k], 0.0)
            k <= length(block) && (tx[k][block[k]] = 1.0) # padding tangents stay zero
        end
        DI.pushforward!(f!, ybuf, ty, prep, backend, x, tx)
        for col in ty
            rownorm2 .+= abs2.(col)
        end
    end
    [max(sqrt(r), 1.0) for r in rownorm2]
end

# Jacobian-row-scaled residual of the full network RHS at the initialized state. `p` and `t`
# are held fixed, so the columns are the network states. Only runs once the raw ‖du‖ check
# has failed. Streams the row scales to avoid a dense Jacobian; returns `nothing` when the
# network exceeds `SCALED_NW_MAXDIM` (see there).
function _scaled_network_residual(nw::Network, du, s0, t)
    length(du) > SCALED_NW_MAXDIM && return nothing
    p = pflat(s0)
    scales = _streaming_row_scales((dx, x) -> nw(dx, x, p, t), du, uflat(s0))
    LinearAlgebra.norm(du ./ scales)
end

# Solve a NonlinearLeastSquaresProblem with residual rescaling by Jacobian row norms.
# This improves convergence for ill-conditioned problems with mixed physical units.
# Rows with near-zero norm (< 1e-10) are left unscaled. Returns a solution with the
# unscaled residual so it is directly comparable to solutions from the primary solver.
function _solve_scaled(prob::NonlinearLeastSquaresProblem, alg, args...; kwargs...)
    nlf = prob.f
    fz = nlf.f isa InitFuncWrapper ? nlf.f.f : nlf.f
    Neqs = length(nlf.resid_prototype)

    # compute row-norm scales from Jacobian at initial guess
    J0 = ForwardDiff.jacobian((res,x)->fz(res,x,nothing), zeros(Neqs), prob.u0)
    scales = Float64[max(LinearAlgebra.norm(@view J0[i,:]), 1e-10) for i in 1:Neqs]
    scaled_f = (res, x, p) -> begin
        fz(res, x, p)
        res ./= scales
    end

    prob_scaled = @set prob.f.f = InitFuncWrapper(scaled_f)
    sol = SciMLBase.solve(prob_scaled, alg, args...; kwargs...)

    # recompute residual on the original unscaled problem
    resid = copy(nlf.resid_prototype)
    fz(resid, sol.u, prob.p)

    return SciMLBase.build_solution(prob, alg, sol.u, resid; retcode=sol.retcode, stats=sol.stats)
end

# Tag of the dual numbers NonlinearSolve calls the problem function with. It is internal there,
# without it we fall back to a tag of our own.
struct InitJacobianTag end
const SOLVER_JAC_TAG = if isdefined(NonlinearSolve, :NonlinearSolveBase) &&
                          isdefined(NonlinearSolve.NonlinearSolveBase, :NonlinearSolveTag)
    NonlinearSolve.NonlinearSolveBase.NonlinearSolveTag
else
    InitJacobianTag
end

"""
    check_uniqueness(sol)

Find the variables of a nonlinear solution which can move away from it without violating the
equations. Returns one vector of indices per independent direction, more than one index means
that these variables have to move together, sorted by how far they move. If the check is not
possible it returns a string with the reason instead.

A singular Jacobian is only the first hint, since `x^2 = 0` has one as well but fixes `x`. So we
take a finite step along each null direction and try to get back onto the equations from there.
The rank cutoff is loose, because wrong candidates do not survive that step.
"""
function check_uniqueness(sol; rtol=1e-6, stepsizes=(1e-2, 1e-4), steptol=1e-10, maxcorrections=10)
    f = SciMLBase.unwrapped_f(sol.prob.f.f)
    p = sol.prob.p
    u = sol.u
    resid = zero(sol.resid)
    undetermined = Vector{Int}[]
    max(length(resid), length(u)) > 1000 && return "more than 1000 variables or equations"

    # Use the same dual numbers as the solver (its tag and chunk size 1), so the function of the
    # component is not compiled a second time.
    J = let
        f!(res, x) = f(res, x, p)
        tag = ForwardDiff.Tag(SOLVER_JAC_TAG(), eltype(u))
        config = ForwardDiff.JacobianConfig(f!, resid, u, ForwardDiff.Chunk{1}(), tag)
        ForwardDiff.jacobian(f!, resid, u, config, Val(false)) # the tag does not belong to f!
    end
    all(isfinite, J) || return "the Jacobian is not finite"

    # Measure the variables relative to their size and normalize the equations afterwards. An
    # equation which is zero up to roundoff has to stay zero.
    colscales = max.(abs.(u), 1.0)
    J .*= colscales'
    rowscales = map(eachrow(J)) do row
        rownorm = LinearAlgebra.norm(row)
        rownorm > 1e-12 ? rownorm : 1.0
    end
    F = LinearAlgebra.svd(J ./ rowscales; full=true)
    rank = count(>(rtol * first(F.S)), F.S)
    rank == length(u) && return undetermined

    # The null vectors of the SVD are arbitrary mixtures. Give every direction a variable of
    # its own, which does not appear in the other directions.
    N = F.V[:, rank+1:end]
    own = LinearAlgebra.qr(N', ColumnNorm()).p[1:size(N, 2)]
    directions = N / N[own, :]

    # `x` is the scaled distance to the solution
    function scaled_residual(x)
        f(resid, u .+ colscales .* x, p)
        resid ./ rowscales
    end
    initial_residual = abs.(scaled_residual(zero(u)))

    # Newton steps with the Jacobian of the solution. They are orthogonal to the null directions,
    # so they cannot simply undo the step. Every equation is compared on its own, otherwise a badly
    # converged one hides that another one is violated.
    function reaches_other_solution(v, δ)
        x = δ .* v
        for _ in 1:maxcorrections
            res = scaled_residual(x)
            all(abs.(res) .<= initial_residual .+ steptol * abs(δ)) && return true
            x = x - F.V[:, 1:rank] * ((F.U[:, 1:rank]' * res) ./ F.S[1:rank])
        end
        false
    end

    for direction in eachcol(directions)
        v = direction ./ maximum(abs, direction)
        # a limiter may be flat on one side only, and a deadband only over a short distance
        is_open = any(Iterators.flatten((stepsizes, .-stepsizes))) do δ
            try
                reaches_other_solution(v, δ)
            catch # the step may leave the domain of the model
                false
            end
        end
        if is_open
            idxs = findall(x -> abs(x) > 1e-6, v)
            push!(undetermined, sort!(idxs; by=i -> abs(v[i]), rev=true))
        end
    end
    undetermined
end

function default_compinit_alg(; alg_kwargs...)
    FastShortcutNLLSPolyalg(;
        linsolve=QRFactorization(ColumnNorm()), # pivoting copes with a singular Jacobian
        autodiff=AutoForwardDiff(),
        vjp_autodiff=pick_init_vjp_autodiff(),
        alg_kwargs...
    )
end

function pick_init_vjp_autodiff()
    candidates = (
        AutoReverseDiff(),
        # AutoForwardDiff(), # throws warning!
        AutoFiniteDiff(),  # always available, always safe
    )
    for ad in candidates
        DI.check_available(ad) && return ad
    end
    error("No compatible VJP autodiff backend found for initialization.")
end
