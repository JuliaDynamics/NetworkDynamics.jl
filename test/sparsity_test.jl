using NetworkDynamics
using SparseArrays
using Graphs
using OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqNonlinearSolve
using NonlinearSolve: NewtonRaphson
using LinearAlgebra: Diagonal
using SteadyStateDiffEq: SteadyStateDiffEq, SteadyStateProblem
using SciMLBase: solve
using ModelingToolkitBase
using ModelingToolkitBase: D_nounits as Dt, t_nounits as t
using InteractiveUtils: subtypes

@__MODULE__()==Main ? includet(joinpath(pkgdir(NetworkDynamics), "test", "ComponentLibrary.jl")) : (const Lib = Main.Lib)

@testset "basic tests" begin
    g = complete_graph(4)
    vf = [Lib.kuramoto_second(), Lib.diffusion_vertex(), Lib.kuramoto_second(), Lib.diffusion_vertex()]
    ef = [Lib.diffusion_odeedge(),
          Lib.kuramoto_edge(),
          Lib.kuramoto_edge(),
          Lib.diffusion_edge_fid(),
          Lib.diffusion_odeedge(),
          Lib.diffusion_edge_fid()]
    nw = Network(g, vf, ef)
    x0 = rand(dim(nw))
    _p0 = NWParameter(nw)
    _p0.e[2:3,:K] .= 1.0
    p0 = pflat(_p0)

    j1 = get_jac_prototype(nw)

    # prob = ODEProblem(nw, x0, (0.0, 1.0), p0)
    # _nw = ODEFunction(nw; jac_prototype=get_jac_prototype(nw))
    # prob_jac = ODEProblem(_nw, x0, (0.0, 1.0), p0)
    # @b solve($prob, $Rodas5P())
    # @b solve($prob_jac, $Rodas5P())

    @testset "test retrieval of jac prototype under different execution schemes" begin
        # KAAggregator is known to be broken
        _nw = Network(nw, aggregator=KAAggregator(+))
        @test_broken get_jac_prototype(_nw; make_compatible=false)

        styles = [KAExecution{true}(),
                  KAExecution{false}(),
                  SequentialExecution{true}(),
                  SequentialExecution{false}(),
                  PolyesterExecution{true}(),
                  PolyesterExecution{false}(),
                  ThreadedExecution{true}(),
                  ThreadedExecution{false}()]
        unmatchedstyles = filter(subtypes(NetworkDynamics.ExecutionStyle)) do abstractstyle
            !any(s -> s isa abstractstyle, styles)
        end
        @assert isempty(unmatchedstyles) "Some ExecutionStyle won't be tested: $unmatchedstyles"
        aggregators = [NetworkDynamics.NaiveAggregator,
                       KAAggregator,
                       SequentialAggregator,
                       PolyesterAggregator,
                       ThreadedAggregator,
                       SparseAggregator]
        unmatchedaggregators = filter(subtypes(NetworkDynamics.Aggregator)) do abstractaggregator
            !any(s -> s <: abstractaggregator, aggregators)
        end
        @assert isempty(unmatchedaggregators) "Some AggrgationStyle won't be tested: $unmatchedaggregators"

        exsaggs = [(ex, agg) for ex in styles for agg in aggregators]
        for (execution, aggregator) in exsaggs
            _nw = Network(nw; execution, aggregator=aggregator(+))
            j = get_jac_prototype(_nw)
            @test j == j1
        end
    end
end

@testset "test of remove conditional" begin
    @component function ConditionalNode(; name, defaults...)
        vars = @variables begin
            p(t)=1, [description="pressure at node"]
            q_nw(t), [description="flow from node to network"]
        end
        params = @parameters begin
            C=1, [description="capacitance of node"]
            q_external, [description="external flow into node"]
        end
        eqs = [
            C*Dt(p) ~ q_external + q_nw
        ]
        sys = System(eqs, t, vars, params; name)
        set_mtk_defaults(sys, defaults)
    end
    @named vmtk = ConditionalNode()

    @component function ValveToggle(; name, defaults...)
        vars = @variables begin
            p_src(t), [description="pressure at src"]
            p_dst(t), [description="pressure at dst"]
            q(t), [description="flow through valve"]
        end
        params = @parameters begin
            K=1, [description="conductance of valve"]
            active=1, [description="active state of valve"]
        end
        eqs = [
            q ~ ifelse(active > 0, K * (p_src - p_dst), 0)
        ]
        sys = System(eqs, t, vars, params; name)
        set_mtk_defaults(sys, defaults)
    end
    @named valvet_mtk = ValveToggle()

    g = wheel_graph(10)
    v = VertexModel(vmtk, [:q_nw], [:p])
    valvet = EdgeModel(valvet_mtk, [:p_src], [:p_dst], AntiSymmetric([:q]))

    nw = Network(g, v, valvet)
    j1 = get_jac_prototype(nw) # fails because of the conditional!

    nw_sparse = Network(nw)
    set_jac_prototype!(nw_sparse)

    s0 = NWState(nw_sparse)
    prob = ODEProblem(nw_sparse, uflat(s0), (0,10), pflat(s0))
    @test prob.f.jac_prototype === nw_sparse.jac_prototype # should be the same prototype

    function true_if_else_block(cond, t, f)
        if cond
            return t
        else
            return f
        end
    end
    Symbolics.@register_symbolic true_if_else_block(cond, t, f)
    @component function ValveToggle2(; name, defaults...)
        vars = @variables begin
            p_src(t), [description="pressure at src"]
            p_dst(t), [description="pressure at dst"]
            q(t), [description="flow through valve"]
        end
        params = @parameters begin
            K=1, [description="conductance of valve"]
            active=1, [description="active state of valve"]
        end
        eqs = [
            q ~ true_if_else_block(active > 0, K * (p_src - p_dst), 0)
        ]
        sys = System(eqs, t, vars, params; name)
        set_mtk_defaults(sys, defaults)
    end
    @named valvet2_mtk = ValveToggle2()
    valvet2 = EdgeModel(valvet2_mtk, [:p_src], [:p_dst], AntiSymmetric([:q]))
    nw2 = Network(g, v, valvet2)
    j2 = @test_logs (:warn, r"dense g function") get_jac_prototype(nw2) # falls back to dense
    @test j1 == j2 # no diff in that case
    @test_logs get_jac_prototype(nw2; warn=false)
    @test_logs (:warn, r"dense g function") Network(g, v, valvet2; sparse=true)
    @test_logs Network(g, v, valvet2; sparse=true, warn=false)
    @test_deprecated get_jac_prototype(nw2; verbose=false)

    @component function NestedValveToggle(; name, defaults...)
        vars = @variables begin
            p_src(t), [description="pressure at src"]
            p_dst(t), [description="pressure at dst"]
            q(t), [description="flow through valve"]
        end
        params = @parameters begin
            K=1, [description="conductance of valve"]
            active=1, [description="active state of valve"]
        end
        eqs = [
            q ~ ifelse(active > 0,
                       ifelse(p_src - p_dst > 0, K * (p_src - p_dst), 2 * K * (p_src - p_dst)),
                       0)
        ]
        sys = System(eqs, t, vars, params; name)
        set_mtk_defaults(sys, defaults)
    end
    @named nested_mtk = NestedValveToggle()
    nested = EdgeModel(nested_mtk, [:p_src], [:p_dst], AntiSymmetric([:q]))
    nw3 = Network(g, v, nested)
    j3 = @test_logs get_jac_prototype(nw3) # nested conditionals collapse from the inside out
    @test j1 == j3

    # the edges have no states, so a dense g gives the same pattern; check the batches instead
    compg(nw) = NetworkDynamics.get_compatible_batch(only(nw.layer.edgebatches), 1; warn=false, showerror=false).compg
    @test compg(nw) !== NetworkDynamics._generic_dense_edgeg
    @test compg(nw2) === NetworkDynamics._generic_dense_edgeg
    @test compg(nw3) !== NetworkDynamics._generic_dense_edgeg
end

@testset "conditionals with sunk CSE assignments" begin
    # CSE moves `k*sin(x) + i` into the true branch of the generated `if`, so the arms hold
    # assignments and not just values
    @component function BranchyNode(; name, defaults...)
        vars = @variables begin
            x(t)=1
            y(t)=1
            i(t)
            o(t)
        end
        params = @parameters begin
            k=1
            active=1
        end
        eqs = [
            Dt(x) ~ ifelse(active > 0, k*sin(x) + i, -x)
            Dt(y) ~ -y
            o ~ x
        ]
        sys = System(eqs, t, vars, params; name)
        set_mtk_defaults(sys, defaults)
    end
    @named bn = BranchyNode()
    v = VertexModel(bn, [:i], [:o])
    e = EdgeModel(g=AntiSymmetric((o,vs,vd,p,t)->(o[1]=vs[1]-vd[1])), outdim=1, pdim=0)
    nw = Network(path_graph(2), v, e)

    batch = NetworkDynamics.get_compatible_batch(only(nw.vertexbatches), 1; warn=false, showerror=false)
    @test batch.compf !== NetworkDynamics._generic_dense_f

    # states are [y₁, x₁, y₂, x₂], a dense f would couple y to x and to the neighbour
    @test variable_symbols(nw) == [VIndex(1, :y), VIndex(1, :x), VIndex(2, :y), VIndex(2, :x)]
    @test Matrix(get_jac_prototype(nw; warn=false)) == Bool[1 0 0 0
                                                              0 1 0 1
                                                              0 0 1 0
                                                              0 1 0 1]

    # CSE computes the condition above the `if`. Once the `if` is gone that line is unread,
    # and it has to go too, since the tracer has no `&`.
    @component function AndNode(; name, defaults...)
        vars = @variables begin
            x(t)=1
            y(t)=1
            i(t)
            o(t)
        end
        params = @parameters begin
            k=1
            active=1
        end
        eqs = [
            Dt(x) ~ ifelse((active > 0) & (x > 0), k*sin(x) + i, -x)
            Dt(y) ~ -y
            o ~ x
        ]
        sys = System(eqs, t, vars, params; name)
        set_mtk_defaults(sys, defaults)
    end
    @named an = AndNode()
    nw_and = Network(path_graph(2), VertexModel(an, [:i], [:o]), e)
    batch = NetworkDynamics.get_compatible_batch(only(nw_and.vertexbatches), 1; warn=false, showerror=false)
    @test batch.compf !== NetworkDynamics._generic_dense_f
    @test Matrix(get_jac_prototype(nw_and; warn=false)) == Bool[1 0 0 0
                                                                  0 1 0 1
                                                                  0 0 1 0
                                                                  0 1 0 1]

    # an MTK edge with separate src and dst outputs has its g in a `MultipleOutputWrapper`
    @component function TwoSidedValve(; name, defaults...)
        vars = @variables begin
            p_src(t)
            p_dst(t)
            q_src(t)
            q_dst(t)
        end
        params = @parameters begin
            active=1
        end
        eqs = [
            q_dst ~ ifelse(active > 0, sin(p_src - p_dst), 0)
            q_src ~ -q_dst
        ]
        sys = System(eqs, t, vars, params; name)
        set_mtk_defaults(sys, defaults)
    end
    @named tsv = TwoSidedValve()
    etsv = EdgeModel(tsv, [:p_src], [:p_dst], [:q_src], [:q_dst])
    @test etsv.g isa NetworkDynamics.MultipleOutputWrapper
    nw_tsv = Network(path_graph(2), VertexModel(bn, [:i], [:o]), etsv)
    batch = NetworkDynamics.get_compatible_batch(only(nw_tsv.layer.edgebatches), 1; warn=false, showerror=false)
    @test batch.compg !== NetworkDynamics._generic_dense_edgeg
end

@testset "stored prototype has a full diagonal" begin
    # vertex 1 has no incoming edge, so dx1 truly does not depend on x1
    v = VertexModel(f=(dx,x,in,p,t)->(dx[1]=in[1]), g=1, dim=1, pdim=0, sym=[:x], insym=[:i])
    e = EdgeModel(g=Directed((o,vs,vd,p,t)->(o[1]=vs[1])), outdim=1, pdim=0)
    nw = Network(path_digraph(3), v, e)

    # get_jac_prototype reports that faithfully, set_jac_prototype! fills it up for the solver
    @test Matrix(get_jac_prototype(nw)) == Bool[0 0 0; 1 0 0; 0 1 0]
    set_jac_prototype!(nw)
    @test Matrix(nw.jac_prototype) == Bool[1 0 0; 1 1 0; 0 1 1]

    # a hand written prototype gets the same treatment
    nw2 = Network(path_digraph(3), v, e)
    set_jac_prototype!(nw2, sparse(Bool[0 0 0; 1 0 0; 0 1 0]))
    @test Matrix(nw2.jac_prototype) == Bool[1 0 0; 1 1 0; 0 1 1]
end

@testset "check without defaults" begin
    # neither x nor a have a default, a check at the NaN point would flag every entry
    v = VertexModel(f=(dx,x,in,p,t)->(dx[1]=p[1]*x[1]*in[1]), g=1, dim=1, sym=[:x], psym=[:a], insym=[:i])
    e = EdgeModel(g=AntiSymmetric((o,vs,vd,p,t)->(o[1]=vs[1]-vd[1])), outdim=1, pdim=0)
    nw = Network(path_graph(3), v, e)
    @test all(isnan, uflat(NWState(nw)))
    @test get_jac_prototype(nw; check=true) == get_jac_prototype(nw; check=false)

    # 0/0 at the check point fills the row with NaN, which is skipped with a warning
    vnan = VertexModel(f=(dx,x,in,p,t)->(dx[1]=(p[1]-1)/(p[1]-1)*x[1]*in[1]), g=1, dim=1, sym=[:x], psym=[:a], insym=[:i])
    nwnan = Network(path_graph(3), vnan, e)
    jnan = @test_logs (:warn, r"NaN entries") get_jac_prototype(nwnan; check=true)
    @test jnan == get_jac_prototype(nwnan; check=false)
end

@testset "selection on parameters and time" begin
    # ifelse on a plain float picks one branch, the pattern has to hold for both
    e = EdgeModel(g=AntiSymmetric((o,vs,vd,p,t)->(o[1]=vs[1]-vd[1])), outdim=1, pdim=0)
    # the defaults pick the uncoupled branch, a trace at the values would miss the coupling
    vp = VertexModel(f=(dx,x,in,p,t)->(dx[1]=ifelse(p[1] > 0, in[1], 0.0) - x[1]), g=1, dim=1, sym=[:x=>0], psym=[:on=>0], insym=[:i])
    vt = VertexModel(f=(dx,x,in,p,t)->(dx[1]=ifelse(t > 1, in[1], 0.0) - x[1]), g=1, dim=1, sym=[:x=>0], insym=[:i])
    coupled = Bool[1 1 0; 1 1 1; 0 1 1]
    # no logs, so neither a dense fallback nor a NaN row at the check point
    jp = @test_logs get_jac_prototype(Network(path_graph(3), vp, e); check=true)
    jt = @test_logs get_jac_prototype(Network(path_graph(3), vt, e); check=true)
    @test Matrix(jp) == coupled
    @test Matrix(jt) == coupled

    # a NaN time would turn the whole row NaN at the check point
    vsin = VertexModel(f=(dx,x,in,p,t)->(dx[1]=sin(t)*x[1] + in[1]), g=1, dim=1, sym=[:x=>0], insym=[:i])
    @test_logs get_jac_prototype(Network(path_graph(3), vsin, e); check=true)
end

@testset "sparse keyword" begin
    v = VertexModel(f=(dx,x,in,p,t)->(dx[1]=in[1]), g=1, dim=1, pdim=0, sym=[:x], insym=[:i])
    e = EdgeModel(g=Directed((o,vs,vd,p,t)->(o[1]=vs[1])), outdim=1, pdim=0)

    nw = Network(path_digraph(3), v, e)
    @test isnothing(nw.jac_prototype)

    nw_sparse = Network(path_digraph(3), v, e; sparse=true)
    @test Matrix(nw_sparse.jac_prototype) == Bool[1 0 0; 1 1 0; 0 1 1]

    # the copy constructor forwards it like any other kwarg
    @test Matrix(Network(nw; sparse=true).jac_prototype) == Bool[1 0 0; 1 1 0; 0 1 1]

    # ... and a network built from a sparse one stays sparse, structure change or not
    @test Network(nw_sparse).jac_prototype == nw_sparse.jac_prototype
    nw_big = Network(nw_sparse; g=path_digraph(4), vertexm=v, edgem=e)
    @test Matrix(nw_big.jac_prototype) == Bool[1 0 0 0; 1 1 0 0; 0 1 1 0; 0 0 1 1]
    @test isnothing(Network(nw_sparse; sparse=false).jac_prototype)

    @test_throws ArgumentError Network(path_digraph(3), v, e; sparse=:auto)
end


@testset "test filter conditionals" begin
    compare_expr(a, b) = Base.remove_linenums!(a) == Base.remove_linenums!(b)

    assigment = :(dest = if cond; truepath; else; falsepath; end)
    # target = :(dest = ifelse(cond, begin
    #     truepath
    # end, begin
    #     falsepath
    # end))
    target = :(dest = begin
        truepath
    end + begin
        falsepath
    end)
    @test compare_expr(NetworkDynamics.filter_conditionals_expr(assigment), target)

    nested = :(dest = if cond; if cond2; inner1; else; inner2; end; else; falsepath; end)
    nested_target = :(dest = begin
        begin
            inner1
        end + begin
            inner2
        end
    end + begin
        falsepath
    end)
    @test compare_expr(NetworkDynamics.filter_conditionals_expr(nested), nested_target)

    with_elseif = :(if cond; truepath; elseif cond2; true2; else; falsepath; end)
    elseif_target = :(begin
        truepath
    end + (begin
        true2
    end + begin
        falsepath
    end))
    @test compare_expr(NetworkDynamics.filter_conditionals_expr(with_elseif), elseif_target)

    # both branches must be a single value expression, otherwise summing them is meaningless
    multi_statement = :(dest = if cond; truepath1; truepath2; else; falsepath; end)
    @test_throws NetworkDynamics.RemainingConditionalsException NetworkDynamics.filter_conditionals_expr(multi_statement)

    with_assignment = :(dest = if cond; x = truepath; else; x = falsepath; end)
    @test_throws NetworkDynamics.RemainingConditionalsException NetworkDynamics.filter_conditionals_expr(with_assignment)

    # without an else branch there is nothing to sum
    without_else = :(dest = if cond; truepath; end)
    @test_throws NetworkDynamics.RemainingConditionalsException NetworkDynamics.filter_conditionals_expr(without_else)

    # assignments to names which are assigned nowhere else may run unconditionally
    sunk = :(dest = if cond; a = f(x); a + 1; else; b = g(y); b; end)
    sunk_target = :(dest = begin
        a = f(x)
        a + 1
    end + begin
        b = g(y)
        b
    end)
    @test compare_expr(NetworkDynamics.filter_conditionals_expr(sunk), sunk_target)

    sunk_nested = :(dest = if cond; a = if cond2; c = f(x); c; else; y; end; a; else; z; end)
    sunk_nested_target = :(dest = begin
        a = begin
            c = f(x)
            c
        end + begin
            y
        end
        a
    end + begin
        z
    end)
    @test compare_expr(NetworkDynamics.filter_conditionals_expr(sunk_nested), sunk_nested_target)

    # but not if the name is assigned elsewhere too, the later readers would miss a dependency
    reassigned = :(begin; a = h(u); dest = if cond; a = f(x); a; else; y; end; out = a; end)
    @test_throws NetworkDynamics.RemainingConditionalsException NetworkDynamics.filter_conditionals_expr(reassigned)

    # writes into arrays are never moved out of their branch
    arraywrite = :(dest = if cond; out[1] = f(x); x; else; y; end)
    @test_throws NetworkDynamics.RemainingConditionalsException NetworkDynamics.filter_conditionals_expr(arraywrite)
end

@testset "fixpoint solver selection" begin
    g = watts_strogatz(100, 4, 0.1; seed=1)
    v = VertexModel(; f=(dv, x, esum, p, t) -> (dv[1] = p[1] - x[1]^3 + esum[1]; nothing),
                    g=1:1, dim=1, pdim=1, sym=[:x], psym=[:p => 0.1])
    e = EdgeModel(; g=AntiSymmetric((e, vs, vd, p, t) -> (e[1] = p[1]*(vs[1] - vd[1]); nothing)),
                  outdim=1, pdim=1, psym=[:k => 1.0])
    nw = Network(g, v, e)

    @test NetworkDynamics.default_fixpoint_alg(nw) isa SteadyStateDiffEq.SSRootfind
    s_ref = find_fixpoint(nw)

    set_jac_prototype!(nw; warn=false)
    @test !(NetworkDynamics.default_fixpoint_alg(nw) isa SteadyStateDiffEq.SSRootfind)
    @test uflat(find_fixpoint(nw)) ≈ uflat(s_ref) rtol=1e-6

    # nothing means "you decide", an explicit alg still wins
    @test uflat(find_fixpoint(nw; alg=nothing)) ≈ uflat(s_ref) rtol=1e-6
    @test uflat(find_fixpoint(nw; alg=SteadyStateDiffEq.SSRootfind())) ≈ uflat(s_ref) rtol=1e-6

    # the chosen alg must actually build jacobians rather than falling into Broyden
    s0 = NWState(nw; ufill=0.1)
    prob = SteadyStateProblem(NetworkDynamics.NetworkFixedT(nw, NaN), uflat(s0), pflat(s0))
    @test solve(prob, NetworkDynamics.default_fixpoint_alg(nw)).stats.njacs > 0
    @test solve(prob, SteadyStateDiffEq.SSRootfind()).stats.njacs == 0

    # ...and it must do so with sparse coloring, not dense AD
    @test_logs solve(prob, NetworkDynamics.default_fixpoint_alg(nw))
end


@testset "DAE initialization solver selection" begin
    # one differential state x and one algebraic state y per vertex
    g = watts_strogatz(100, 4, 0.1; seed=1)
    vf = function(dv, v, esum, p, t)
        dv[1] = -v[1] + v[2] + esum[1]
        dv[2] = v[2]^3 + v[2] - v[1] - p[1]
        nothing
    end
    v = VertexModel(; f=vf, g=1:1, dim=2, pdim=1, sym=[:x, :y], psym=[:p => 0.5],
                    mass_matrix=Diagonal([1.0, 0.0]))
    e = EdgeModel(; g=AntiSymmetric((e, vs, vd, p, t) -> (e[1] = p[1]*(vs[1] - vd[1]); nothing)),
                  outdim=1, pdim=1, psym=[:k => 1.0])
    nw = Network(g, v, e)

    # without a pattern the dense Newton path has to work as well
    let s0 = NWState(nw)
        s0.v[:, :x] .= 0.1
        s0.v[:, :y] .= 0.0
        integ = init(ODEProblem(nw, uflat(s0), (0.0, 1.0), pflat(s0)), Rodas5P())
        y = integ.u[2:2:end]
        x = integ.u[1:2:end]
        @test maximum(abs, y.^3 .+ y .- x .- 0.5) < 1e-8
    end

    set_jac_prototype!(nw; warn=false)

    # y=0 is inconsistent, so the initialization actually has to solve
    s0 = NWState(nw)
    s0.v[:, :x] .= 0.1
    s0.v[:, :y] .= 0.0

    integ = init(ODEProblem(nw, uflat(s0), (0.0, 1.0), pflat(s0)), Rodas5P())
    y = integ.u[2:2:end]
    x = integ.u[1:2:end]
    @test maximum(abs, y.^3 .+ y .- x .- 0.5) < 1e-8   # constraints satisfied

    # A `jac_prototype` makes the solver wrap its AD choice in `AutoSparse`. Upstream has to
    # look through that wrapper to see that the initialization residual will be called with
    # Duals, otherwise a ForwardDiff-based `nlsolve` writes Duals into Float64 buffers.
    @test begin
        prob = ODEProblem(nw, uflat(s0), (0.0, 1.0), pflat(s0);
                          initializealg=BrownFullBasicInit(nlsolve=NewtonRaphson()))
        init(prob, Rodas5P())
        true
    end
end
