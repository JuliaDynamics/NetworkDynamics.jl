using NetworkDynamics
using NetworkDynamics: Symmetric
using Graphs
using LinearAlgebra: LinearAlgebra
using Chairmarks: @b
using ForwardDiff
using Test

# most components here are dummies which would not survive the component checks
NetworkDynamics.CHECK_COMPONENT[] = false

@testset "graphless constructor" begin
    g = (out, in, p, t) -> nothing
    v1 = VertexModel(; g, outdim=2, metadata=Dict(:graphelement=>1), name=:v1)
    @test has_graphelement(v1) && get_graphelement(v1) == 1
    v2 = VertexModel(; g, outdim=2, name=:v2)
    set_graphelement!(v2, 3)
    v3 = VertexModel(; g, outdim=2, name=:v3)
    set_graphelement!(v3, 2)

    ge = (out, src, dst, p, t) -> nothing
    e1 = EdgeModel(; g=ge, outdim=1, graphelement=(;src=1,dst=2))
    @test get_graphelement(e1) == (;src=1,dst=2)
    e2 = EdgeModel(; g=ge, outdim=1)
    set_graphelement!(e2, (;src=:v3,dst=:v2))
    e3 = EdgeModel(; g=ge, outdim=1)

    # missing graphelement on e3
    @test_throws ArgumentError Network([v1,v2,v3], [e1,e2,e3])
    set_graphelement!(e3, (;src=3,dst=1))

    nw = Network([v1,v2,v3], [e1,e2,e3])
    @test nw.im.vertexm == [v1, v3, v2]
    graph = SimpleDiGraph(3)
    add_edge!(graph, 1, 2)
    add_edge!(graph, 2, 3)
    add_edge!(graph, 3, 1)
    @test nw.im.g == graph

    set_graphelement!(e3, (;src=1,dst=2))
    # same graphelement on multiple edges gives a multigraph in input order
    nw = @test_logs (:warn, r"Order of vertex models") Network([v1,v2,v3], [e1,e2,e3])
    @test nw.im.g isa NetworkDynamics.ComponentGraph
    @test nw.im.edgem == [e1,e2,e3]

    set_graphelement!(e3, (;src=2,dst=1))
    Network([v1,v2,v3], [e1,e2,e3]) # throws waring about 1->2 and 2->1 beeing present

    v1 = VertexModel(; g, outdim=2, metadata=Dict(:graphelement=>1), name=:v1)
    v2 = VertexModel(; g, outdim=2, name=:v2, vidx=2)
    v3 = VertexModel(; g, outdim=2, name=:v3, vidx=3)
    nw = Network([v1,v2,v3], [e1,e2,e3])
    @test nw.im.unique_vnames == Dict(:v1=>1, :v2=>2, :v3=>3)

    v1 = VertexModel(; g, outdim=2, metadata=Dict(:graphelement=>1), name=:v2)
    v2 = VertexModel(; g, outdim=2, name=:v2, vidx=2)
    v3 = VertexModel(; g, outdim=2, name=:v3, vidx=3)
    set_graphelement!(e2, 3=>2)
    nw = Network([v1,v2,v3], [e1,e2,e3])
    @test nw.im.unique_vnames == Dict(:v3=>3)

    # construct network without edges
    v1 = VertexModel(; g, outdim=2, metadata=Dict(:graphelement => 1), name=:v1)
    v2 = VertexModel(; g, outdim=2, metadata=Dict(:graphelement => 2), name=:v2)
    nw = Network([v1, v2], [])
    @test nw.im.unique_vnames == Dict(:v1=>1, :v2=>2)
    @test nw.im.unique_enames == Dict()
end

@testset "graph constructor" begin
    g = (out, in, p, t) -> nothing
    v1 = VertexModel(; g, outdim=2)
    v2 = VertexModel(; g, outdim=2)

    # edgeless construction from graph
    nw = Network(SimpleGraph(2), v1, [])
    @test nw isa Network
    @test nw.im.edepth == 0

    v1 = VertexModel(; g, outdim=2, insym=[:a, :b])
    v2 = VertexModel(; g, outdim=2, indim=1)
    nw = Network(SimpleGraph(2), [v1, v2], [])
    @test nw isa Network
    @test nw.im.edepth == 2

    # rhs of an edgeless network sees zero input
    vf = VertexModel(; f=(dx, x, i, p, t) -> (dx .= i .- x), g=1:2, sym=[:x1, :x2], insym=[:a, :b])
    nw = Network(SimpleGraph(2), vf, [])
    du = zeros(dim(nw))
    nw(du, ones(dim(nw)), Float64[], 0.0)
    @test du == -ones(4)

    ge = (out, src, dst, p, t) -> nothing
    e1 = EdgeModel(; g=ge, outdim=1)

    @test_throws ArgumentError Network(SimpleGraph(2), v1, [e1])
    @test_throws ArgumentError Network(SimpleGraph(2), v1, e1)
end

@testset "massmatrix construction test" begin
    using LinearAlgebra: I, UniformScaling, Diagonal
    fv = (dv, v, in, p, t) -> nothing
    v1 = VertexModel(; f=fv, g=1:2, dim=2, mass_matrix=I)
    v2 = VertexModel(; f=fv, g=1:2, dim=2, mass_matrix=Diagonal([2,0]))
    v3 = VertexModel(; f=fv, g=1:2, dim=2, mass_matrix=[1 2;3 4])
    v4 = VertexModel(; f=fv, g=1:2, dim=2, mass_matrix=UniformScaling(0))
    v5 = VertexModel(; f=fv, g=1:2, dim=2, mass_matrix=I)
    fe = (de, e, in1, in2, p, t) -> nothing
    e1 = EdgeModel(; f=fe, g=Fiducial([1,2],[2,1]), dim=2, mass_matrix=I)
    e2 = EdgeModel(; f=fe, g=AntiSymmetric(1:2), dim=2, mass_matrix=Diagonal([2,0]))
    e3 = EdgeModel(; f=fe, g=Symmetric(1:2), dim=2, mass_matrix=[1 2;3 4])
    e4 = EdgeModel(; f=fe, g=Directed(1:2), dim=2, mass_matrix=UniformScaling(0))
    nd = Network(path_graph(5), [v1,v2,v3,v4,v5], [e1,e2,e3,e4])

    mm = Matrix(Diagonal([1,1,2,0,1,4,0,0,1,1,1,1,2,0,1,4,0,0]))
    mm[5,6] = 2
    mm[6,5] = 3
    mm[15,16] = 2
    mm[16,15] = 3

    @test nd.mass_matrix == mm

    nd = Network(path_graph(4), [v1,v2,v4,v5], [e1,e2,e4])
    @test nd.mass_matrix isa Diagonal

    nd = Network(path_graph(4), [v1,v1,v1,v1], [e1,e1,e1])
    @test nd.mass_matrix == I && nd.mass_matrix isa UniformScaling
end

@testset "test component model constructors" begin
    using NetworkDynamics: PureFeedForward, FeedForward, NoFeedForward, PureStateMap
    using NetworkDynamics: fftype
    using NetworkDynamics: _has_metadata
    using NetworkDynamics: get_defaults, outsym
    @testset "VertexModel construction" begin
        f = (du, u, in, p, t) -> nothing
        g_pff = (o, in, p, t) -> nothing
        g_ff  = (o, u, in, p, t) -> nothing
        g_nff = (o, u, p, t) -> nothing
        g_psm = (o, u) -> nothing

        cf = VertexModel(g=g_pff, outdim=1, insym=[:a])
        @test fftype(cf) == PureFeedForward()

        cf = VertexModel(f=f, dim=1, g=g_nff, outdim=1, insym=[:a])
        @test fftype(cf) == NoFeedForward()

        @test_throws ArgumentError VertexModel(f=f, sym=[:x,:y], g=StateMask([2,1]), outdim=1, insym=[:a])
        cf = VertexModel(f=f, sym=[:x,:y], g=StateMask([2,1]), insym=[:a])
        @test fftype(cf) == PureStateMap()
        @test NetworkDynamics.outsym(cf) == [:y, :x]

        cf = VertexModel(f=f, sym=[:x,:y], g=g_ff, outdim=1, insym=[:a], name=:foo)
        @test fftype(cf) == FeedForward()
        @test NetworkDynamics.outdim(cf) == 1
        @test cf.name == :foo
        @test cf.obsf == nothing
        @test cf.mass_matrix == LinearAlgebra.I
        @test pdim(cf) == 0

        cf = VertexModel(f=f, g=g_ff, dim=1, outdim=1, pdim=3, indim=2, name=:foo)
        @test length(cf.insym) == 2
        @test length(cf.psym) == 3

        # mismatch of massmatrix size
        @test_throws ArgumentError VertexModel(f=identity, g=g_psm, dim=1, pdim=1, outdim=1, mass_matrix=[1 2;3 4])

        # passing of obs function
        @test_throws ArgumentError VertexModel(g=g_pff, outdim=1, obsf=identity)
        cf = VertexModel(g=g_pff, outdim=1, obsf=identity, obssym=[:foo, :bar])
        obssym(cf) == [:foo, :bar]

        # pass graph element
        cf = VertexModel(g=g_pff, outdim=1, obsf=identity, obssym=[:foo, :bar], vidx=7)
        @test cf.metadata[:graphelement] == 7
        cf = VertexModel(g=g_pff, outdim=1, obsf=identity, obssym=[:foo, :bar], graphelement=2)
        @test cf.metadata[:graphelement] == 2

        # passing of metadata
        @test _has_metadata([:a,:b,:c]) == false
        @test _has_metadata([:a=>1,:b,:c]) == true
        @test _has_metadata([:a=>1,:b=>2,:c=>3]) == true

        cf = VertexModel(g=g_pff, outsym=[:foo=>1, :bar], psym=[:a=>2, :b, :c=>7])
        @test get_default(cf, :foo) == 1
        @test get_defaults(cf, outsym(cf)) == [1, nothing]
        @test get_defaults(cf, psym(cf)) == [2, nothing, 7]

        @test_throws ArgumentError VertexModel(f=f, g=StateMask(1:1), sym=[:foo=>1]; def=[1])
        @test_throws ArgumentError VertexModel(f=f, g=StateMask(2:2), dim=2, psym=[:foo=>1]; pdef=[1])

        # test copy behavior of CopyConstructor
        set_graphelement!(cf, 1) # set metadata
        cf2 = VertexModel(cf, vidx=2)
        cf3 = VertexModel(cf, vidx=3, outsym=[:foo=>99, :bar=>99])
        @test get_graphelement(cf) == 1
        @test get_graphelement(cf2) == 2
        @test get_graphelement(cf3) == 3
        @test get_default(cf, :foo) == 1
        @test has_default(cf, :bar) == false
        @test get_default(cf2, :foo) == 1
        @test has_default(cf2, :bar) == false
        @test get_default(cf3, :foo) == 99
        @test get_default(cf3, :bar) == 99
    end

    @testset "EdgeModel Constructor" begin
        using NetworkDynamics
        using NetworkDynamics: Symmetric, infer_fftype
        f = (du, u, in1, in2, p, t) -> nothing
        g_pff = (o1, o2, in1, in2, p, t) -> nothing
        g_ff  = (o1, o2, u, in1, in2, p, t) -> nothing
        g_nff = (o1, o2, u, p, t) -> nothing
        g_psm = (o1, o2, u) -> nothing

        g_single_pff = (o2, in1, in2, p, t) -> nothing
        g_single_ff = (o2, u, in1, in2, p, t) -> nothing
        g_single_nff = (o2, u, p, t) -> nothing
        g_single_psm = (o2, u) -> nothing
        for c in (AntiSymmetric, Symmetric, Directed)
            T = EdgeModel
            dim = nothing # not used
            @test infer_fftype(T, c(g_single_pff), dim, false) == PureFeedForward()
            @test infer_fftype(T, c(g_single_ff), dim, false) == FeedForward()
            @test infer_fftype(T, c(g_single_nff), dim, false) == NoFeedForward()
            @test infer_fftype(T, c(g_single_psm), dim, false) == PureStateMap()
            @test infer_fftype(T, c(1:2), dim, false) == PureStateMap()
        end

        cf = EdgeModel(g=g_pff, outdim=1, insym=[:a])
        @test fftype(cf) == PureFeedForward()

        cf = EdgeModel(f=f, dim=1, g=g_nff, outdim=1, insym=[:a])
        @test fftype(cf) == NoFeedForward()

        @test_throws ArgumentError EdgeModel(f=f, sym=[:x,:y], g=StateMask([2,1]), outdim=1, insym=[:a])
        @test_throws ArgumentError EdgeModel(f=f, sym=[:x,:y], g=StateMask([2,1]), insym=[:a])

        cf = EdgeModel(f=f, sym=[:x,:y], g=AntiSymmetric(StateMask(1:2)))
        @test fftype(cf) == PureStateMap()
        @test NetworkDynamics.outsym(cf) == (; src=[:₋x, :₋y], dst=[:x, :y])

        cf = EdgeModel(f=f, sym=[:x,:y], g=g_ff, outdim=1, insym=[:a], name=:foo)
        @test fftype(cf) == FeedForward()
        @test NetworkDynamics.outdim(cf) == (;src=1, dst=1)
        @test cf.name == :foo
        @test cf.obsf == nothing
        @test cf.mass_matrix == LinearAlgebra.I
        @test pdim(cf) == 0

        # output sym generation
        cf = EdgeModel(f=f, sym=[:x,:y], g=AntiSymmetric(StateMask(1:2)))
        @test cf.outsym == (; src=[:₋x,:₋y], dst=[:x,:y])
        cf = EdgeModel(f=f, sym=[:x,:y], g=Fiducial(1:2, 2:-1:1))
        @test cf.outsym == (; src=[:x,:y], dst=[:y,:x])
        cf = EdgeModel(f=f, g=g_ff, dim=1, outsym=(;src=[:a=>2], dst=[:b=>4]))
        @test cf.outsym == (; src=[:a], dst=[:b])
        cf = EdgeModel(f=f, g=g_ff, dim=1, outdim=2)
        @test cf.outsym == (; src=[:src₊o₁, :src₊o₂], dst=[:dst₊o₁, :dst₊o₂])
        cf = EdgeModel(f=f, g=Directed(g_single_ff), dim=1, outdim=2)
        @test cf.outsym == (; src=[], dst=[:o₁, :o₂])
        cf = EdgeModel(f=f, g=Directed(1:2), dim=2, outdim=2)
        @test isempty(cf.outsym.src)
        @test cf.outsym.dst == cf.sym
        cf = EdgeModel(g=AntiSymmetric(g_single_pff), outdim=2)
        @test cf.outsym == (; src=[:₋o₁, :₋o₂], dst=[:o₁, :o₂])

        # input sym generation
        cf = EdgeModel(f=f, g=g_ff, dim=1, outdim=1, pdim=3, indim=2, name=:foo)
        @test length(cf.insym) == 2
        @test length(cf.psym) == 3
        @test cf.insym == (;src = [:src₊i₁, :src₊i₂], dst = [:dst₊i₁, :dst₊i₂])

        cf = EdgeModel(f=f, g=g_ff, dim=1, outdim=1, insym=[:foo])
        @test_throws ArgumentError EdgeModel(f=f, g=g_ff, dim=1, outdim=1, insym=(src=[:foo], dst=[:foo]))
    end
end

@testset "test dispatchT isbitstype" begin
    using InteractiveUtils
    using NetworkDynamics: EdgeModel, VertexModel, dispatchT, Symmetric

    for st in subtypes(EdgeModel)
        st = st{Symmetric}
        T = Type{dispatchT(st)}
        @test Core.Compiler.isconstType(T)
    end
    for st in subtypes(VertexModel)
        T = Type{dispatchT(st)}
        @test Core.Compiler.isconstType(T)
    end
end

@testset "test metadata constructors" begin
    using NetworkDynamics
    using NetworkDynamics: _fill_defaults, _split_metadata

    d1 = _split_metadata([:a=>1, :b=>2])[2]
    d2 = _split_metadata([:a=>(;default=1), :b=>2])[2]
    @test d1==d2

    d1 = _split_metadata([:a=>1, :b])[2]
    d2 = _split_metadata([:a=>(;default=1), :b])[2]
    @test d1==d2


    kwargs = Dict(:sym=>[:a,:b], :psym=>[:a,:d])
    @test_throws ArgumentError _fill_defaults(VertexModel, kwargs)

    kwargs = Dict(:sym=>[:a,:b], :dim=>3)
    @test_throws ArgumentError _fill_defaults(VertexModel, kwargs)

    kwargs = Dict(:sym=>[:a,:b], :dim=>3, :pdim=>0)
    @test_throws ArgumentError _fill_defaults(VertexModel, kwargs)

    kwargs = Dict(:sym=>[:a,:b], :pdim=>0, :psym=>[:c])
    @test_throws ArgumentError _fill_defaults(VertexModel, kwargs)

    # different length of sym/def
    kwargs = Dict(:sym=>[:a,:b],:def=>[1], :pdim=>0 )
    @test_throws ArgumentError _fill_defaults(VertexModel, kwargs)

    # different provision of defs
    kwargs = Dict(:sym=>[:a,:b=>2],:def=>[1,nothing], :pdim=>0, :g=>1:2, :outdim=>2, :f=>identity)
    _fill_defaults(VertexModel, kwargs)[:symmetadata]
    kwargs = Dict(:sym=>[:a=>2,:b],:def=>[1,nothing], :pdim=>0 )
    @test_throws ArgumentError _fill_defaults(VertexModel, kwargs)
end

@testset "test dealias and copy of components" begin
    using NetworkDynamics: aliasgroups
    f = (dv, v, ein, p, t) -> nothing
    g = (out, in, p, t) -> nothing
    ge = (out, src, dst, p, t) -> nothing

    v1 = VertexModel(;f, g=1:1, dim=2, metadata=Dict(:graphelement=>1), name=:v1)
    v2 = VertexModel(;f, g=1:1, dim=2, name=:v2, vidx=2)
    v3 = VertexModel(;f, g=1:1, dim=2, name=:v3, vidx=3)
    e1 = EdgeModel(; g=ge, outdim=1, graphelement=(;src=1,dst=2))
    e2 = EdgeModel(; g=ge, outdim=1, src=:v2, dst=:v3)
    e3 = EdgeModel(; g=ge, outdim=1, src=:v3, dst=:v1)

    @test isempty(aliasgroups([v1,v2,v3]))
    @test aliasgroups([v1, v1, v3]) == IdDict(v1 => [1,2])
    @test aliasgroups([v3, v1, v3]) == IdDict(v3 => [1,3])

    g = complete_graph(3)
    # with dealiasing / copying
    nw = Network(g, [v1,v1,v3],[e1,e2,e3]; dealias=true, check_graphelement=false)
    @test nw.im.vertexm[1].f == nw.im.vertexm[2].f
    @test nw.im.vertexm[1].metadata == nw.im.vertexm[2].metadata
    @test nw.im.vertexm[1].metadata !== nw.im.vertexm[2].metadata
    @test nw.im.vertexm[1].symmetadata == nw.im.vertexm[2].symmetadata
    @test nw.im.vertexm[1].symmetadata !== nw.im.vertexm[2].symmetadata
    s0 = NWState(nw)
    @test isnan(s0.v[1,1])
    set_default!(nw.im.vertexm[1], :v₁, 3)
    s1 = NWState(nw)
    @test s1.v[1,1] == 3

    # witout dealisasing
    nw = Network(g, [v1,v1,v3],[e1,e2,e1]; check_graphelement=false)
    @test nw.im.vertexm[1] === nw.im.vertexm[2]
    @test nw.im.edgem[1] === nw.im.edgem[3]
    @test keys(nw.im.aliased_vertexms) == Set([v1])
    @test keys(nw.im.aliased_edgems) == Set([e1])
    @test only(unique(values(nw.im.aliased_vertexms))) == (;idxs=[1,2], hash=hash(v1))
    @test only(unique(values(nw.im.aliased_edgems))) == (;idxs=[1,3], hash=hash(e1))
    s0 = NWState(nw)
    @test isnan(s0.v[1,1])
    prehash = hash(v1)
    set_default!(v1, :v₁, 3)
    posthash = hash(v1)
    @test prehash !== posthash
    @test NetworkDynamics.aliased_changed(nw; warn=false)
    s1 = NWState(nw)

    # test copy
    f = (dv, v, ein, p, t) -> nothing
    g = (out, in, p, t) -> nothing
    v = VertexModel(; f, g, sym=[:x=>(;default=1)], outdim=2, metadata=Dict(:graphelement=>1), name=:v1)
    v2 = copy(v)
    @test v !== v2
    @test v == v2
    @test isequal(v, v2)
    @test get_default(v, :x) == get_default(v2, :x) == 1
    set_default!(v, :x, 99)
    @test get_default(v, :x) == 99
    @test get_default(v2, :x) == 1
    @test v != v2
    @test v1 != v2
end

# Two metadata-value stand-ins: `DealiasImmutable` mimics an arbitrary third-party
# immutable-wrapper-of-mutable-state (no dealias override -> must be defensively
# deep-copied). `DealiasShared` mimics an MTK `System`/`Equation`: an immutable compile
# artifact that opts into sharing via a `dealias_metadata` method, exactly as the MTK
# extension does. See NetworkDynamics.dealias_metadata.
struct DealiasImmutable
    payload::Vector{Int}
end
struct DealiasShared
    payload::Vector{Int}
end
NetworkDynamics.dealias_metadata(x::DealiasShared) = x

@testset "component metadata dealiasing" begin
    # copy(::ComponentModel)/reconstruction dealiases metadata & symmetadata via
    # `dealias_metadata`: rebuild the container spine, deepcopy leaves by default
    # (defensive), copy nested ComponentModels, and share only types that opt in.
    dealias = NetworkDynamics.dealias_metadata

    # defensive default: an unknown immutable-wrapper is deep-copied, NOT shared
    imm = DealiasImmutable([1,2,3])
    @test dealias(imm) !== imm
    @test dealias(imm).payload !== imm.payload         # inner mutable state independent
    # opt-in sharing (the System/Equation pattern): a type with a method is shared as-is
    shared = DealiasShared([1,2,3])
    @test dealias(shared) === shared

    # mutable leaf -> deepcopy; ComponentModel -> copy (independent but equal)
    let v = [1,2,3]
        @test dealias(v) !== v && dealias(v) == v
    end
    inner = VertexModel(; g=(o,i,p,t)->nothing, outdim=1, name=:inner, check=false)
    @test dealias(inner) !== inner && dealias(inner) == inner

    # Symbol-keyed containers: fresh spine of the same type, elements dealiased
    d = Dict{Symbol,Any}(:a => shared, :b => [1,2,3])
    d2 = dealias(d)
    @test d2 isa Dict{Symbol,Any} && d2 !== d
    @test d2[:a] === d[:a]                              # opted-in element shared
    @test d2[:b] !== d[:b]                              # mutable element deep-copied
    nt = (x = shared, y = [1,2,3])
    nt2 = dealias(nt)
    @test nt2 isa NamedTuple{(:x,:y)} && nt2.x === nt.x && nt2.y !== nt.y
    @test dealias([shared, shared])[1] === shared       # vector: fresh, shared elements

    # the dict rule is restricted to AbstractDict{Symbol}: a non-Symbol dict is deep-
    # copied wholesale (defensive), so even an opted-in element inside is NOT shared
    @test dealias(Dict{String,Any}("a" => shared))["a"] !== shared

    # through copy(::ComponentModel)
    f = (dv, v, ein, p, t) -> nothing
    g = (out, in, p, t) -> nothing
    md = Dict{Symbol,Any}(:artifact=>shared, :user_data=>[10,20,30], :nested=>inner)
    v = VertexModel(; f, g, sym=[:x=>(;default=1)], outdim=2, metadata=md,
                    name=:vp, check=false)
    v2 = copy(v)
    m, m2 = NetworkDynamics.metadata(v), NetworkDynamics.metadata(v2)

    @test m2 !== m                          # fresh dict
    @test m2[:artifact] === m[:artifact]    # opted-in artifact shared (no deepcopy!)
    @test m2[:user_data] !== m[:user_data]  # mutable user data deep-copied, independent
    m2[:user_data][1] = -1
    @test m[:user_data][1] == 10            # original untouched
    @test m2[:nested] !== m[:nested]        # nested ComponentModel: copied, not aliased
    @test m2[:nested] == m[:nested]

    # symmetadata: fresh inner dicts, mutation of the copy is isolated
    sm, sm2 = NetworkDynamics.symmetadata(v), NetworkDynamics.symmetadata(v2)
    @test sm2 !== sm
    @test sm2[:x] !== sm[:x]
    set_default!(v2, :x, 99)
    @test get_default(v, :x) == 1
    @test get_default(v2, :x) == 99
end

@testset "copy(::Network)" begin
    using NetworkDynamics: getcomp
    vertexf = (dv, u, esum, p, t) -> (dv[1] = esum[1]; nothing)
    edgeg   = (out, src, dst, p, t) -> (out[1] = src[1] - dst[1]; nothing)
    v1 = VertexModel(; f=vertexf, g=[1], sym=[:x=>(;default=1.0)], insym=[:i], vidx=1, name=:v1, check=false)
    v2 = VertexModel(; f=vertexf, g=[1], sym=[:x=>(;default=2.0)], insym=[:i], vidx=2, name=:v2, check=false)
    v3 = VertexModel(; f=vertexf, g=[1], sym=[:x=>(;default=3.0)], insym=[:i], vidx=3, name=:v3, check=false)
    e1 = EdgeModel(; g=AntiSymmetric(edgeg), outsym=[:f], src=1, dst=2, check=false)
    e2 = EdgeModel(; g=AntiSymmetric(edgeg), outsym=[:f], src=1, dst=3, check=false)
    e3 = EdgeModel(; g=AntiSymmetric(edgeg), outsym=[:f], src=2, dst=3, check=false)
    nw = Network([v1,v2,v3], [e1,e2,e3])

    nw2 = copy(nw)
    @test nw2 isa Network
    @test nv(nw2) == nv(nw)
    @test ne(nw2) == ne(nw)
    # components are copied (independent objects) but structurally equal
    @test getcomp(nw2, VIndex(1)) !== getcomp(nw, VIndex(1))
    @test getcomp(nw2, VIndex(1)) == getcomp(nw, VIndex(1))
    @test getcomp(nw2, EIndex(1)) !== getcomp(nw, EIndex(1))
    # graph is shared (immutable), equivalent to but cheaper than deepcopy
    @test nw2.im.g === nw.im.g
    # mutating a component of the copy must not leak into the original
    set_default!(nw2, VIndex(1, :x), 42.0)
    @test get_default(getcomp(nw2, VIndex(1)), :x) == 42.0
    @test get_default(getcomp(nw, VIndex(1)), :x) == 1
end

@testset "test network-remake constructor" begin
    g = (out, in, p, t) -> nothing
    ge = (out, src, dst, p, t) -> nothing
    v1 = VertexModel(; g, outdim=2, metadata=Dict(:graphelement=>1), name=:v1)
    v2 = VertexModel(; g, outdim=2, name=:v2, vidx=2)
    v3 = VertexModel(; g, outdim=2, name=:v3, vidx=3)
    e1 = EdgeModel(; g=ge, outdim=1, graphelement=(;src=1,dst=2))
    e2 = EdgeModel(; g=ge, outdim=1, src=:v1, dst=:v3)
    e3 = EdgeModel(; g=ge, outdim=1, src=:v2, dst=:v3)

    g = complete_graph(3)
    nw = Network(g, [v1,v2,v3],[e1,e2,e3])
    nw2 = Network(nw)
    nw2 = Network(nw; g=path_graph(3), edgem=[e1, e3])

    for aggT in subtypes(NetworkDynamics.Aggregator)
        @show aggT
        @test hasmethod(NetworkDynamics.get_aggr_constructor, (aggT,))
    end
end

@testset "test conversion of ff vertex to non ff vertex" begin
    using NetworkDynamics: fftype, compfg
    e = EdgeModel(g=AntiSymmetric((e1, e2, v1, v2, p, t) -> nothing), outsym=[:i_r, :i_i])

    slackg = function(v, esum, (V,δ), t)
        v[1] = V*sin(δ)
        v[2] = V*cos(δ)
        nothing
    end
    v_pff = VertexModel(g=slackg, outsym=[:u_r, :u_i], psym=[:V, :δ], insym=[:i_r, :i_i])
    @test fftype(v_pff) == PureFeedForward()

    swingf = function(dv, (δ, ω), (i_r, i_i), (V,Pm,M,D), t)
        Pel = V*sin(δ)*i_r + V*cos(δ)*i_i
        dδ = ω
        dω = 1/M*(Pm - D*ω + Pel)
        dv .= dδ, dω
        nothing
    end
    swingg = function(o, (δ, _), (i_r, i_i), (V,), t)
        o[1] = V*sin(δ)
        o[2] = V*cos(δ)
        nothing
    end
    v_ff = VertexModel(f=swingf, g=swingg, sym=[:δ, :ω],
        outsym=[:u_r, :u_i], insym=[:i_r, :i_i], psym=[:V,:Pm,:M,:D])

    NetworkDynamics.CHECK_COMPONENT[] = true
    @test_throws ArgumentError Network(path_graph(2), v_pff, e)
    @test_throws ArgumentError Network(path_graph(2), v_ff, e)
    NetworkDynamics.CHECK_COMPONENT[] = false

    for v in [v_ff, v_pff]
        out = zeros(outdim(v))
        du = zeros(dim(v))
        u = rand(dim(v))
        p = rand(pdim(v))
        in = rand(indim(v))
        # compfg(v)((out,), du, u, (in,), p, NaN)
        b = @b $(compfg(v))($(out,), $du, $u, $(in,), $p, NaN)
        @test b.allocs == 0

        v2 = ff_to_constraint(v)
        out2 = zeros(outdim(v2))
        du2 = zeros(dim(v2))
        u2 = vcat(u, out)
        # compfg(v2)((out2,), du2, u2, (in,), p, NaN)
        b = @b $(compfg(v2))($(out2,), $du2, $u2, $(in,), $p, NaN)
        @test b.allocs == 0
        @test out ≈ out2
        @test du2 ≈ vcat(du, zeros(length(out)))
    end

    # a new g on reconstruction gets its feed forward type inferred, unless ff is given
    v_noff = VertexModel(; f=(du, u, in, p, t) -> (du[1] = in[1] - u[1]),
                         g=(o, u, p, t) -> (o[1] = u[1]), sym=[:u], outsym=[:o], insym=[:i])
    g_ff = (o, u, in, p, t) -> (o[1] = u[1] + in[1])
    @test fftype(v_noff) == NoFeedForward()
    @test fftype(VertexModel(v_noff; g=g_ff)) == FeedForward()
    @test fftype(VertexModel(v_noff; name=:renamed)) == NoFeedForward()
    @test fftype(VertexModel(v_noff; g=(args...) -> nothing, ff=NoFeedForward())) == NoFeedForward()
end

@__MODULE__()==Main ? includet(joinpath(pkgdir(NetworkDynamics), "test", "ComponentLibrary.jl")) : (const Lib = Main.Lib)
@testset "reconstruction drops the MTK metadata" begin
    vm = Lib.dqbus_pq_injector() # from MTK, with feed forward
    mtkkeys = NetworkDynamics.MTK_METADATA
    has_all(c) = all(k -> NetworkDynamics.has_metadata(c, k), mtkkeys)
    has_none(c) = !any(k -> NetworkDynamics.has_metadata(c, k), mtkkeys)
    @test has_all(vm)
    # the same functions under the same names keep it
    @test has_all(VertexModel(vm; name=:renamed))
    @test has_all(VertexModel(vm; f=vm.f, psym=psym(vm)))
    @test has_all(VertexModel(vm; g=vm.g))
    @test fftype(VertexModel(vm; g=vm.g)) == fftype(vm)
    # a new function or a new name means other equations
    @test has_none(VertexModel(vm; f=(args...) -> vm.f(args...)))
    @test has_none(VertexModel(vm; g=(args...) -> vm.g(args...), ff=NetworkDynamics.fftype(vm)))
    @test has_none(VertexModel(vm; obsf=(args...) -> vm.obsf(args...)))
    @test has_none(VertexModel(vm; insym=[:in_a, :in_b]))
    @test has_none(@test_logs (:warn,) match_mode=:any ff_to_constraint(vm))
    @test has_all(vm) # the original is left alone
end

@testset "Basic Coreloop Performance and cache creation" begin
    nw, s0 = Lib.powergridlike_network()
    du = zeros(dim(nw))
    u = uflat(s0)
    p = pflat(s0)
    t0 = NaN
    b = @b $(nw)($du, $u, $p, $t0)
    @test b.allocs == 0

    bc = NetworkDynamics.buffer_caches(nw)
    b = @b NetworkDynamics.get_buffers($nw, $bc, $u, $p, $0; initbufs=true)
    @test b.allocs == 0
    b = @b NetworkDynamics.get_buffers($nw, $bc, $u, $p, $0; initbufs=false)
    @test b.allocs == 0

    # a Dual time goes through the time buffer of the untyped network
    @test !NetworkDynamics.isfullytyped(nw)
    dualt = ForwardDiff.Dual{Nothing}(0.1, 1.0)
    dudual = zeros(typeof(dualt), dim(nw))
    b = @b $(nw)($dudual, $u, $p, $dualt)
    @test b.allocs == 0

    # the fully typed network gives the same result without the barrier
    nwt = Network(nw; fullytyped=true)
    @test NetworkDynamics.isfullytyped(nwt)
    @test NetworkDynamics.isfullytyped(copy(nwt))
    du_t = zeros(dim(nw))
    nw(du, u, p, 0.1); nwt(du_t, u, p, 0.1)
    @test du == du_t
    b = @b $(nwt)($du, $u, $p, $t0)
    @test b.allocs == 0
    nw(dudual, u, p, dualt); dudual_t = zero(dudual); nwt(dudual_t, u, p, dualt)
    @test dudual == dudual_t

    # test cache creation for different input types
    du32 = rand(Float32, length(du))
    u32 = rand(Float32, length(u))
    p32 = rand(Float32, length(p))

    @test_throws "caches are initialized" nw(du32, u32, p32, t0)

    # if t gets Float64 that does not change the cachetype type
    @test_throws "caches are initialized" nw(du32, u32, p32, Float32(t0))
    # if u or p get Float64 that promotes the cachetype to Float64
    @test eltype(NetworkDynamics.get_buffers(nw, u32, p, 0.0)[1]) == Float64
    @test eltype(NetworkDynamics.get_buffers(nw, u, p32, 0.0)[1]) == Float64

    # if t is a Dual, we need to promote indeed
    dualt0 = ForwardDiff.Dual(t0)
    CT = eltype(NetworkDynamics.get_buffers(nw, u32, p32, dualt0)[1])
    @test CT == typeof(dualt0)

    # if u or p are Duals, we need to promote too
    dualp32 = ForwardDiff.Dual.(p32, one.(p32))  # Dual{Nothing,Float32,1}; N=0 has no preallocated dual buffer
    CT = eltype(NetworkDynamics.get_buffers(nw, u32, dualp32, Float32(t0))[1])
    @test CT == typeof(dualp32[1])
end

NetworkDynamics.CHECK_COMPONENT[] = true
