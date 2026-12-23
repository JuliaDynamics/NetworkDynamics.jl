function gen_state_options(nw::Network, sidxs)
    options = OptionGroup{Symbol}[]
    isempty(sidxs) && return options
    groups = [
        ("Outputs & States", cf -> unique!(vcat(NetworkDynamics.outsym_flat(cf), sym(cf)))),
        ("Inputs", cf -> collect(NetworkDynamics.insym_all(cf))),
        ("Observables", obssym),
        ("Parameters", psym),
    ]
    exclusive_syms = Symbol[]
    for (label, getter) in groups
        common_syms = mapreduce(∩, sidxs) do sidx
            cf = nw[sidx]
            getter(cf)
        end
        push!(options, OptionGroup{Symbol}(label, common_syms))

        all_syms = mapreduce(∪, sidxs) do sidx
            cf = nw[sidx]
            getter(cf)
        end
        append!(exclusive_syms, setdiff(all_syms, common_syms))
    end
    if !isempty(exclusive_syms)
        push!(options, OptionGroup{Symbol}("Partially available syms", exclusive_syms))
    end
    options
end

function clear_obs_and_close!(x::Union{NamedTuple, AbstractDict})
    for v in values(x)
        clear_obs_and_close!(v)
    end
end
function clear_obs_and_close!(obs::Observable)
    empty!(obs.listeners)
    clear_obs_and_close!(obs.val)
end
function clear_obs_and_close!(v::AbstractVector)
    for el in v
        clear_obs_and_close!(el)
    end
end
function clear_obs_and_close!(x::T) where {T}
    if T <: Union{GraphPlot, TimeseriesPlot, AppState}
        for f in fieldnames(T)
            clear_obs_and_close!(getfield(x, f))
        end
    end
    x
end
function clear_obs_and_close!(of::Observables.ObserverFunction)
    Observables.off(of)
end
function clear_obs_and_close!(ch::Channel)
    close(ch)
end

NetworkDynamics.extract_nw(o::Observable) = extract_nw(o.val)
function NetworkDynamics.extract_nw(o::NamedTuple)
    if haskey(o, :sol)
        return extract_nw(o.sol)
    else
        error("No sol in NamedTuple")
    end
end

getcycled(v::AbstractVector, i) = v[mod1(i, length(v))]
gendomid(s::String) = replace(string(gensym(s)), "#"=>"")

mutable struct Throttle{F}
    f::F
    delay::Float64
    @atomic prev::Float64
    @atomic future_task::Union{Timer,Nothing}
end
function Throttle(f, delay)
    Throttle(f, Float64(delay), 0.0, nothing)
end

function (tr::Throttle)(args...)
    now = time()
    if !isnothing(tr.future_task)
        close(tr.future_task)
        @atomic tr.future_task = nothing
    end
    if now - tr.prev > tr.delay
        @atomic tr.prev = now
        return tr.f(args...)
    else
        waitfor = tr.delay - (now - tr.prev) + 1e-3
        @atomic tr.future_task = Timer(waitfor) do _
            tr(args...)
        end
    end
end

function on_throttled(f, obs; update=false, delay)
    tr = Throttle(f, delay)
    on(obs; update) do args...
        tr(args...)
    end
end
function onany_throttled(f, obs...; update=false, delay)
    tr = Throttle(f, delay)
    onany(obs...; update) do args...
        tr(args...)
    end
end

function onany_delayed(f, obs...; delay)
    future = nothing

    onany(obs...) do args...
        if !isnothing(future)
            close(future)
        end
        future = Timer(delay) do _
            f(args...)
        end
    end
end

function sidx_to_str(s, app)
    nw = extract_nw(app.sol[])
    name = nw[s].name
    if s isa VIndex
        "v$(s.compidx) ($name)"
    else
        edge = nw.im.edgevec[s.compidx]
        src, dst = edge.src, edge.dst
        "e$(s.compidx): $src→$dst ($name)"
    end
end

function download_assets()
    assets = Dict(
        "tomselect.css" => "https://cdn.jsdelivr.net/npm/tom-select@2.4.3/dist/css/tom-select.css",
        "tomselect.js" => "https://cdn.jsdelivr.net/npm/tom-select@2.4.3/dist/js/tom-select.complete.min.js",
    )
    to_download = filter(x -> !isfile(joinpath(ASSETS, x.first)), assets)

    isempty(to_download) && return

    for (name, url) in to_download
        # @info "Downloading Assets: $name.."
        Downloads.download(url, joinpath(ASSETS, name))
    end
end

"""
    sync(; timeout=30)

Wait for the queued plot updates to finish, so that a following screenshot sees
the drawn plots.

The queues only drain while a frontend is connected. Without one we give up
after `timeout` seconds rather than block the REPL.
"""
function sync(; timeout=30)
    isnothing(APPSTATE[]) && return
    for cache in values(APPSTATE[]._tsplotscache)
        if wait_for(cache.plotqueue; timeout) === :timed_out
            @warn "Plots did not finish within $(timeout)s — is the GUI still open? Continuing."
        end
    end
    nothing
end

function wait_for(queue; timeout=30)
    tstart = time()
    while isopen(queue) && !isempty(queue)
        time() - tstart > timeout && return :timed_out
        sleep(0.01)
    end
    return :success
end

is_precompiling() = ccall(:jl_generating_output, Cint, ()) == 1
