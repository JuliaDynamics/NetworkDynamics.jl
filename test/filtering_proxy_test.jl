using NetworkDynamics
using NetworkDynamics: FilteringProxy, FrozenNWState, StateIdx, ParamIdx
import SymbolicIndexingInterface as SII
using Graphs
using Test

# :b is missing on vertex 3, :q only exists on vertex 1, vertices 2 and 3 share their name.
# :pal is an alias of the parameter :p.
function test_network()
    vertex(; kw...) = VertexModel(; f=(dv, v, esum, p, t) -> (dv .= 0; nothing),
        g=StateMask(1:1), indim=1, insym=[:i], kw...)
    v1 = vertex(; vidx=1, name=:gen, sym=[:a, :b], psym=[:p, :q],
        obsf=(o, u, esum, p, t) -> (o[1] = 10u[1]; o[2] = p[1]; nothing), obssym=[:o, :pal],
        aliasmap=Dict(:pal => :p))
    v2 = vertex(; vidx=2, name=:load, sym=[:b, :a], psym=[:p])
    v3 = vertex(; vidx=3, name=:load, sym=[:a], psym=[:r, :p])
    edge(src, dst) = EdgeModel(; src, dst, name=:line, psym=[:K], outsym=[:P],
        g=AntiSymmetric((o, vs, vd, p, t) -> (o[1] = p[1] * (vs[1] - vd[1]); nothing)))
    Network([v1, v2, v3], [edge(1, 2), edge(2, 3)])
end
nw = test_network()
state(p=collect(101.0:100+pdim(nw))) = NWState(nw, collect(1.0:dim(nw)), p)

# run a write on a fresh state, return what changed as [(comp, name) => newvalue, ...]
function written(write!)
    s, s0 = state(), state()
    write!(s)
    idxs = vcat(SII.variable_symbols(nw), SII.parameter_symbols(nw))
    [(i.compidx, i.subidx) => s[i] for i in idxs if s[i] != s0[i]]
end
matches(proxy) = [(i.compidx, i.subidx) for i in keys(proxy)]
s = state()

@testset "the values used below" begin
    @test s[[VIndex(1, :a), VIndex(1, :b)]] == [1, 2]
    @test s[[VIndex(2, :b), VIndex(2, :a), VIndex(3, :a)]] == [3, 4, 5]
    @test s[[VIndex(1, :p), VIndex(1, :q), VIndex(2, :p)]] == [101, 102, 103]
    @test s[[VIndex(3, :r), VIndex(3, :p)]] == [104, 105]
    @test s[[EIndex(1, :K), EIndex(2, :K)]] == [106, 107]
end

@testset "order and duplicates in lists" begin
    # reference: indexing without the proxy keeps the written order
    @test s[VIndex(1, [:b, :a])] == [2, 1]
    @test s[VIndex([3, 1], :a)] == [5, 1]
    @test s[VIndex(1, [:b, :b])] == [2, 2]

    # the proxy does the same
    @test s.v[1, [:b, :a]] == [2, 1]
    @test s.v[1, (:b, :a)] == [2, 1]
    @test s.v[1][[:b, :a]] == [2, 1]
    @test s.v[1, [2, 1]] == [2, 1]
    @test s.v[1, 2:-1:1] == [2, 1]
    @test s.v[1, StateIdx(2:-1:1)] == [2, 1]
    @test s.v[[3, 1], :a] == [5, 1]
    @test s.v[3:-1:1, :a] == [5, 4, 1]
    @test s.v[[:load, :gen], :a] == [4, 5, 1]
    @test s.e[[2, 1], :K] == [107, 106]
    @test s.e[[2=>3, 1=>2], :K] == [107, 106]

    @test written(s -> s.v[1, [:b, :a]] = [91, 92]) == [(1, :a) => 92, (1, :b) => 91]
    @test written(s -> s.v[1, [:b, :a]] .= [91, 92]) == [(1, :a) => 92, (1, :b) => 91]
    @test written(s -> s.v[1][[:b, :a]] = [91, 92]) == [(1, :a) => 92, (1, :b) => 91]
    @test written(s -> s.v[[3, 1], :a] = [91, 92]) == [(1, :a) => 92, (3, :a) => 91]
    @test written(s -> s.e[[2, 1], :K] = [91, 92]) == [(1, :K) => 92, (2, :K) => 91]

    # lists on both sides: components are the outer loop, variables the inner one
    @test s.v[[1, 2], [:a, :b]] == [1, 2, 4, 3]
    @test s.v[[2, 1], [:a, :b]] == [4, 3, 1, 2]
    @test written(s -> s.v[[2, 1], [:b]] = [91, 92]) == [(1, :b) => 92, (2, :b) => 91]
    # across states and parameters, vertices and edges
    @test s.v[1, [:p, :a]] == [101, 1]
    @test matches(FilteringProxy(s)([EIndex(1), VIndex(1)]).p) == [(1, :K), (1, :p), (1, :q)]
    # nested lists
    @test s.v[[[3, 2], 1], :a] == [5, 4, 1]
    @test s.v[1, [[:p, :b], :a]] == [101, 2, 1]
    # storage order within a pattern or colon
    @test s.v[2, ["a", :b]] == [4, 3]
    @test s.v[2, r"^(a|b)$"] == [3, 4]

    # within a component every symbol is taken once, at its first match
    @test s.v[1, [:b, :b]] == 2
    @test s.v[1, [:b, :a, :b]] == [2, 1]
    @test s.v[1, ["b", r"^a|b"]] == [2, 1]
    @test s.v[1, [:b, StateIdx(2), [r"b"]]] == 2
    @test s.v[:, [:a, :a]] == [1, 4, 5]
    @test written(s -> s.v[1, [:b, :a, :b]] = [91, 92]) == [(1, :a) => 92, (1, :b) => 91]
    # components are repeated, e.g. to look up the source vertex of every edge
    @test s.v[[1, 1, 2], :a] == [1, 1, 4]
    @test s.v[[1, 1, 2], [:a, :b, :a]] == [1, 2, 1, 2, 4, 3]
    @test s.v[[1, :gen], :a] == [1, 1]
    @test written(s -> s.v[[1, 1], :a] = [91, 92]) == [(1, :a) => 92]

    # with subindex inside, a VIndex goes past the proxy and keeps the order
    @test s.v[VIndex(1, [:b, :a])] == [2, 1]
    @test FilteringProxy(s)[[VIndex(3, :a), VIndex(1, :a)]] == [5, 1]
    @test written(s -> s.v[VIndex(1, [:b, :a])] = [91, 92]) == [(1, :a) => 92, (1, :b) => 91]
    # a list of them can only be read
    @test_throws "not a valid component filter" s.v[[VIndex(3, :a), VIndex(1, :a)]] = [91, 92]
end

@testset "generate_indices and vidxs use the same filters" begin
    pairs(idxs) = [(i.compidx, i.subidx) for i in idxs]
    @test pairs(vidxs(nw, [3, 1], :a)) == [(3, :a), (1, :a)]
    @test pairs(vidxs(nw, 1, [:p, :a])) == [(1, :p), (1, :a)]
    @test pairs(generate_indices(nw, VIndex(1, [:b, :a]))) == [(1, :b), (1, :a)]
    idxs, types = generate_indices(nw, VIndex(1), [:p, :a]; return_types=true)
    @test types == [:parameters, :states]
    idxs, types = generate_indices(nw, VIndex(1), [:p, :a, :p]; return_types=true)
    @test pairs(idxs) == [(1, :p), (1, :a)]
    @test types == [:parameters, :states]
    @test generate_indices(nw, VIndex([1, 1]), [:p, :a, :p]; just_count=true) == 4
    @test generate_indices(nw, VIndex([3, 1]), [:a, :b]; just_count=true) == 3
    # misses are dropped
    @test isempty(vidxs(nw, 1, :nope))
    @test isempty(vidxs(nw, 99, :a))
    # not a valid filter
    @test_throws "not a valid component filter" generate_indices(nw, VIndex(1=>2))
    @test_throws "not a valid variable filter" generate_indices(nw, VIndex(1), [1.5])
    @test pairs(vidxs(nw, :load, :a)) == [(2, :a), (3, :a)]
    # BUG: the :a and :b are ignored
    @test length(generate_indices(nw, [VIndex(1, :a), VIndex(2, :b)])) > 2
end

@testset "numeric subindices in lists" begin
    @test s.v[1, StateIdx(2)] == 2
    @test s.v[1, StateIdx(1:2)] == [1, 2]
    @test s[VIndex(1, [StateIdx(1), StateIdx(2)])] == [1, 2]
    @test s.v[1, [StateIdx(1), StateIdx(2)]] == [1, 2]
    @test s.v[1, [ParamIdx(2), :a]] == [102, 1]
    @test s.v[1, [:a, 2]] == [1, 2]
    @test s[VIndex(1, [:a, 2])] == [1, 2]
    # integers and colon mean states, or parameters if there are no states
    @test s.v[1, :] == [1, 2]
    @test s.p.v[1, :] == [101, 102]
    @test_throws "varfilter as Int" s.v[1].obs[:]
    @test_throws "No such index" s.e[1, 1] # no states
end

@testset "shape of the result: depends on the number of matches" begin
    # one component, one name
    @test s.v[1, :b] == 2
    @test s.v[:gen, :b] == 2
    # everything else is a scalar for one match and a vector otherwise
    @test s.v[1, 2] == 2
    @test s.v[1, [:b]] == 2
    @test s.v[[1], :b] == 2
    @test s.v[1, "b"] == 2
    @test s.v[:, :q] == 102      # only vertex 1 has a :q
    @test s.v[:, :b] == [2, 3]
    @test s.v[:, :nope] == []
    # without the proxy the type of the index decides
    @test s[VIndex(1, [:b])] == [2]
    @test s[VIndex([1], :b)] == [2]
end

@testset "reading something which does not exist" begin
    # a numbered component and a single variable have to exist
    @test_throws "No such index" s.v[1, :nope]
    @test_throws "No such index" s.v[1][:nope]
    @test_throws "No such index" s.v[1, StateIdx(9)]
    @test_throws "No such index" s.v[1, 9]
    @test_throws "No such index" s.v[99, :a]
    @test_throws "No such index" s.v[99, 1]
    # names are filters
    @test isempty(s.v[:gen, :nope])
    @test isempty(s.v[:nope, :a])
    @test isempty(s.v[:nope, 1])
    # lists, patterns and colon: dropped
    @test isempty(s.v[1, [:nope]])
    @test isempty(s.v[1, "nope"])
    @test isempty(s.v[:, :nope])
    @test isempty(s.v["nope", :a])
    @test s.v[1, [:b, :nope]] == 2
    @test s.v[[1, 99], :a] == 1
    @test s.v[[:gen, :nope], :a] == 1
    # without the proxy those throw
    @test_throws "Invalid symbol" s[VIndex(1, [:b, :nope])]
    @test_throws BoundsError s[VIndex([1, 99], :a)]
end

@testset "writing something which does not exist" begin
    # = always throws if there is no match at all
    @test_throws "No such index" s.v[1, :nope] = 1
    @test_throws "No such index" s.v[1, 9] = 1
    @test_throws "No such index" s.v[99, :a] = 1
    @test_throws "No such index" s.v[1, [:nope]] = [1]
    @test_throws "No such index" s.v[:, :nope] = 1
    @test_throws "No such index" s.v[:, :nope] = Float64[]
    # .= only for a numbered component and a single variable
    @test_throws "No such index" s.v[1, :nope] .= 1
    @test_throws "No such index" s.v[1, :nope] .+= 1
    @test_throws "No such index" s.v[1][:nope] .= 1
    @test_throws "No such index" s.v(1, :nope) .= 1
    @test_throws "No such index" s.v[1, 9] .= 1
    @test_throws "No such index" s.v[99, :a] .= 1
    # filters may match nothing
    @test written(s -> s.v[:gen, :nope] .= 91) == []
    @test written(s -> s.v[:nope, :a] .= 91) == []
    @test written(s -> s.v[1, [:nope]] .= 91) == []
    @test written(s -> s.v[:, :nope] .= 91) == []
    @test written(s -> s.v[:, :nope] .+= 1) == []
    # partial match: the missing one is dropped
    @test written(s -> s.v[:, :b] .= 91) == [(1, :b) => 91, (2, :b) => 91]
    @test written(s -> s.v[1, [:b, :nope]] .= 91) == [(1, :b) => 91]
    @test written(s -> s.v[1, [:b, :nope]] = 91) == [(1, :b) => 91]
    @test_throws DimensionMismatch s.v[[1, 2], [:b, :nope]] = [1, 2, 3, 4]
end

@testset "number of values in a write" begin
    # one to one, N to N
    @test written(s -> s.v[1, :a] = 91) == [(1, :a) => 91]
    @test written(s -> s.v[1, [:a, :b]] = [91, 92]) == [(1, :a) => 91, (1, :b) => 92]
    @test written(s -> s.v[1, [:a, :b]] = (91, 92)) == [(1, :a) => 91, (1, :b) => 92]
    @test written(s -> s.v[1, [:a, :b]] .= [91, 92]) == [(1, :a) => 91, (1, :b) => 92]
    # one to N only with .=
    @test_throws DimensionMismatch s.v[1, [:a, :b]] = 1
    @test written(s -> s.v[1, [:a, :b]] .= 91) == [(1, :a) => 91, (1, :b) => 91]
    @test written(s -> s.v[1, [:a, :b]] .= [91]) == [(1, :a) => 91, (1, :b) => 91]
    # N to M
    @test_throws DimensionMismatch s.v[:, :a] = [1, 2]
    @test_throws DimensionMismatch s.v[:, :a] .= [1, 2]
    @test_throws DimensionMismatch s.v[1, :a] = [1, 2]
    @test_throws DimensionMismatch s.v[1, :a] .= [1, 2]
    @test_throws DimensionMismatch s.v[:, :nope] .= [1, 2]
    # a filter with a single match takes the plain value and a collection
    @test written(s -> s.v[1, [:a]] = 91) == [(1, :a) => 91]
    @test written(s -> s.v[1, [:a]] = [91]) == [(1, :a) => 91]
    @test written(s -> s.v[1, [:a]] = (91,)) == [(1, :a) => 91]
    @test written(s -> s.v[[1], :a] = [91]) == [(1, :a) => 91]
    @test written(s -> s.v[:, :q] = [91]) == [(1, :q) => 91]
    @test written(s -> s.p.v[:, :q] = [91]) == [(1, :q) => 91]
    @test written(s -> s.v[1, [:a]] .= [91]) == [(1, :a) => 91]
    @test_throws DimensionMismatch s.v[1, [:a]] = [91, 92]
    @test_throws DimensionMismatch s.v[1, [:a]] = Float64[]
    # an exact index is always a plain value
    @test_throws MethodError s.v[1, :a] = [91]
end

@testset "a name shared by several components" begin
    # a name is a filter, it matches all of them
    @test s.v[:load, :a] == [4, 5]
    @test s.v[:load, [:a]] == [4, 5]
    @test s.v[:load, "a"] == [4, 5]
    @test s.v[:load, 1] == [3, 5]
    @test written(s -> s.v[:load, :a] .= 91) == [(2, :a) => 91, (3, :a) => 91]
    @test written(s -> s.v[:load, :a] = [91, 92]) == [(2, :a) => 91, (3, :a) => 92]
    @test_throws DimensionMismatch s.v[:load, :a] = 91
    # also if only one of them has the variable
    @test s.v[:load, :b] == 3
    @test written(s -> s.v[:load, :b] = 91) == [(2, :b) => 91]
    @test s.e[:line, :K] == [106, 107]
    @test s.e[:load=>:load, :K] == 107
    @test s.e[:load=>:load, [:K]] == 107
end

@testset "edges as pairs" begin
    @test s.e[1=>2, :K] == 106
    @test s.e[1=>2, [:K]] == 106
    # pairs are filters, too
    @test isempty(s.e[2=>1, :K])
    @test isempty(s.e[2=>1, [:K]])
    @test_throws "No such index" s.e[2=>1, :K] = 1
    @test written(s -> s.e[2=>1, :K] .= 91) == []
    # patterns inside the pair
    @test s.e[r"gen"=>r"load", :K] == 106
    @test s.e[r"gen"=>r"load", [:K]] == 106
    @test written(s -> s.e[r"gen"=>r"load", :K] = 91) == [(1, :K) => 91]
end

@testset "parallel edges" begin
    vertex(i) = VertexModel(; f=(dv, v, esum, p, t) -> (dv .= 0; nothing), g=StateMask(1:1),
        vidx=i, name=Symbol(:n, i), sym=[:a])
    edge(name) = EdgeModel(; src=1, dst=2, name, psym=[:K], outsym=[:P],
        g=AntiSymmetric((o, vs, vd, p, t) -> (o[1] = p[1] * (vs[1] - vd[1]); nothing)))
    parallel_nw = Network([vertex(1), vertex(2)], [edge(:e1), edge(:e2)])
    parallel = NWState(parallel_nw, [1.0, 2.0], [11.0, 12.0])
    @test parallel.e[1=>2, :K] == [11, 12]
    @test parallel.e[1=>2, [:K]] == [11, 12]
    parallel.e[1=>2, :K] .= 91
    @test parallel.e[:, :K] == [91, 91]
end

@testset "same output name on both ends of an edge" begin
    vertex(i) = VertexModel(; f=(dv, v, esum, p, t) -> (dv .= 0; nothing), g=StateMask(1:1),
        vidx=i, sym=[:a])
    edge = EdgeModel(; src=1, dst=2, outsym=[:P], psym=[:K],
        g=Symmetric((o, vs, vd, p, t) -> (o[1] = p[1] * (vs[1] - vd[1]); nothing)))
    sym_nw = Network([vertex(1), vertex(2)], [edge])
    sym_s = NWState(sym_nw, [1.0, 2.0], [3.0])
    @test eidxs(sym_nw, 1, :P) == [EIndex(1, :P)]
    @test sym_s.e[1, :P] == sym_s[EIndex(1, :P)] == -3
    @test sym_s.e[1, [:P]] == -3
end

@testset "type switches" begin
    @test s.v.p[1, 1] == s.p.v[1, 1] == 101
    @test s.v.p[1, [1, 2]] == [101, 102]
    @test_throws "varfilter as Int" s.v.out[1, 1]
    @test s.v.out[:, :a] == [1, 5] # the output of vertex 2 is :b
    @test s.v.obs[1, :o] == 10
    @test s.v.in[1, :i] == s.v[1, :i]
    @test_throws "No such index" s.v.s[1, ParamIdx(1)]
    # a VIndex with subindex ignores the switch when reading
    @test s.v.p[VIndex(1, :a)] == 1
    @test_throws "No such index" s.v.p[VIndex(1, :a)] = 1
    # the switch counts for explicit names, too
    @test_throws "No such index" s.v[1].s[:p]
    @test isempty(s.v[1].s[[:p]])
    @test isempty(s.v[1].s["p"])
    @test_throws "No such index" s.v[1].s[:p] = 1
    @test_throws "No such index" s.v[1].s[:p] .= 1
    @test written(s -> s.v[1].s[[:p]] .= 91) == []
    @test_throws "No such index" s.p.v[1, :a]
    @test isempty(s.p.v[1, [:a]])
end

@testset "aliased parameter" begin
    @test s.v[1, :pal] == s.v.obs[1, :pal] == 101
    @test s.v[1, [:pal]] == 101
    @test written(s -> s.v[1, :pal] = 91) == [(1, :p) => 91]
    @test written(s -> s.p[VIndex(1, :pal)] = 91) == [(1, :p) => 91]
    # an alias is an observable, so the parameter switch excludes it
    @test_throws "No such index" s.p.v[1, :pal]
    @test isempty(s.p.v[1, [:pal]])
    @test_throws "No such index" s.p.v[1, :pal] = 1
    @test_throws "No such index" s.p.v[1, :pal] .= 1
    # a pattern matching both names gives the parameter twice, on writes the last value wins
    @test s.v[1, "p"] == [101, 101]
    @test written(s -> s.v[1, "p"] = [91, 92]) == [(1, :p) => 92]
end

@testset "states, parameters and observables in one write" begin
    @test written(s -> s.v[1, [:a, :p]] = [91, 92]) == [(1, :a) => 91, (1, :p) => 92]
    @test_throws "Cannot create view" s.v[1, [:a, :p]] .= 91
    @test_throws "Cannot create view" s.v[1] .= 91
    @test_throws "Invalid symbol" s.v[1, :o] = 1
    @test_throws "observables are not allowed" s.v[1, :o] .= 1
end

@testset "refining step by step" begin
    @test s.v[1] isa FilteringProxy
    @test s.v(1, :a) isa FilteringProxy
    @test s.v(1, :a)[] == 1
    # a second variable filter replaces the first one
    @test matches(s.v(1)("a")("b")) == [(1, :b)]
    @test s.v(1, :a)[:b] == 2
    # empty lists
    @test isempty(s.v[1, Symbol[]])
    @test isempty(s.v[Int[], :a])
    @test isempty(s.v[Int[]]) # not a proxy
    # BUG: an empty list of variables replaces the component filter
    @test s.v(1, Symbol[]).compfilter == Symbol[]
    # no variable filter: reading gives a proxy or every type, writing works directly
    @test s.v[1].p isa FilteringProxy
    @test length(s.v[1][]) == 7
    @test written(s -> s.v.p[1] = [91, 92]) == [(1, :p) => 91, (1, :q) => 92]

    # writing through the call syntax
    @test written(s -> s.v(1, [:a, :b]) .= 91) == [(1, :a) => 91, (1, :b) => 91]
    @test written(s -> s.v(1, [:a, :b])[] = [91, 92]) == [(1, :a) => 91, (1, :b) => 92]
    @test written(s -> s.v(1, [:a, :b])[] .= [91, 92]) == [(1, :a) => 91, (1, :b) => 92]
    # a proxy is a vector in broadcasting
    @test written(s -> s.v[1].p .= 91) == [(1, :p) => 91, (1, :q) => 91]
    @test written(s -> s.v[1].p .= [91, 92]) == [(1, :p) => 91, (1, :q) => 92]
    @test written(s -> s.v(1, [:b, :a]) .= [91, 92]) == [(1, :a) => 92, (1, :b) => 91]
    @test written(s -> s.v(1, :a) .= [91]) == [(1, :a) => 91]
    @test written(s -> s.v(:gen, :nope) .= 91) == []
    @test written(s -> s.v[1].p .+= 1) == [(1, :p) => 102, (1, :q) => 103]
    @test written(s -> s.v(1, :a) .+= 1) == [(1, :a) => 2]
    @test s.v[1].p .+ 1 == [102, 103]
    @test_throws DimensionMismatch s.v[1].p .= [91, 92, 93]
    @test_throws DimensionMismatch s.v(1, :a) .= [91, 92]

    # a list of component indices
    fp = FilteringProxy(s)[[VIndex(3), VIndex(1)]]
    @test first.(matches(fp.s)) == [3, 1, 1]
    # BUG: cannot be refined any further
    @test_throws MethodError fp[:a]
    @test FilteringProxy(s)[VIndex([3, 1]), :a] == [5, 1]
    # BUG: a new component cannot replace the old one, ambiguous method
    @test_throws MethodError s.v[1][VIndex(2)]
end

@testset "other containers" begin
    frozen = FrozenNWState(state())
    @test frozen.v[1, [:b, :a]] == [2, 1]
    @test_throws "No such index" frozen.v[1, :nope]
    @test isempty(frozen.v[1, [:nope]])
    @test_throws "No such index" frozen.p.v[1, :a]
    @test isempty(frozen.p.v[1, [:a]])

    no_p = state(nothing)
    @test no_p.v[:, :a] == [1, 4, 5]
    @test_throws "No such index" no_p.v[1, :p]
    @test isempty(no_p.v[1, [:p]])
    no_p.v[1, :a] .= 91
    @test no_p.v[1, :a] == 91
    no_p.v[:, :a] .= 92
    @test no_p.v[:, :a] == [92, 92, 92]
    no_p.v[:, :nope] .= 93
    @test no_p.v[:, :] == [92, 2, 3, 92, 92]

    @test_throws "Cannot change a FrozenNWState" frozen.v[1, :a] = 1
    @test_throws "read only snapshot" frozen.v[1, :a] .= 1
end

@testset "show" begin
    str(proxy) = repr(MIME("text/plain"), proxy)
    @test contains(str(s.v(1, :a)), "VIndex(1, :a)")
    for proxy in [s.v(1, :nope), s.v(99, :a), s.v(:nope), s.v(1, [:nope]), s.v("nope")]
        @test contains(str(proxy), "No indices matching filter! Filtering for")
    end
    # never throws, also if the filter is not valid
    for proxy in [s.v.out(1, 1), s.v(1=>2), s.v(1, [1.5]), s.v([VIndex(1)])]
        @test contains(str(proxy), "Invalid filter!")
    end
end
