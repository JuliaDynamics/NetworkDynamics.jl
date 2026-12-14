using NetworkDynamics
using Graphs
using OrdinaryDiffEqTsit5
using Chairmarks
using Test
using Symbolics
using StableRNGs
import SymbolicIndexingInterface as SII
using NetworkDynamics: VIndex, EIndex, VPIndex, EPIndex, _resolve_colon, FilteringProxy

# either bind Lib from Main or, if executed interactively in main, use revise to load
@__MODULE__()==Main ? includet(joinpath(pkgdir(NetworkDynamics), "test", "ComponentLibrary.jl")) : (const Lib = Main.Lib)

@testset "small test network" begin
    g = complete_graph(3)
    vf = Lib.kuramoto_second()
    ef = Lib.kuramoto_edge()
    nw = Network(g, vf, ef)
    u0 = rand(dim(nw))
    p = rand(pdim(nw))

    SII.default_values(nw)
    prob = ODEProblem(nw, u0, (0,10), p)
    sol = solve(prob, Tsit5())

    @test SII.is_variable(nw, VIndex(1,:δ))
    @test !SII.is_variable(nw, VIndex(1,:F))
    @test_throws BoundsError !SII.is_variable(nw, VIndex(10,:F))

    @test sol[VIndex(1,:δ)] == sol[1,:]
    @test sol[VIndex(1,:ω)] == sol[2,:]
    @test sol[VIndex(3,:ω)] == sol[6,:]

    @test SII.is_variable(nw, VIndex(1:3,:ω))
    @test collect(VIndex(1, [:δ,:ω])) == [VIndex(1,:δ), VIndex(1,:ω)]
    @test collect(VIndex(1, [:δ,2])) == [VIndex(1,:δ), VIndex(1,2)]
    @test collect(VIndex(1, 1:2)) == [VIndex(1,1), VIndex(1,2)]
    @test collect(VIndex(1:5, 2)) == [VIndex(i,2) for i in 1:5]
    @test collect(VIndex([1,3], :δ)) == [VIndex(1,:δ), VIndex(3,:δ)]
    @test_throws MethodError collect(VIndex(1:2, 1:5))
    @test SII.is_variable(nw, VIndex(3,[1,:ω]))
    @test !SII.is_variable(nw, VIndex(3,[1,:ω,:foobar]))

    # test indexing of multipe variables
    @test sol[VIndex(1:3,:ω),1] == u0[[2,4,6]]
    @test sol[VIndex(3,[:δ,:ω]),1] == u0[[5,6]]
    @test sol[VIndex(3,[:ω,:δ]),1] == u0[[6,5]]
    @test sol[VIndex(3,[1,:ω]),1] == u0[[5,6]]

    @test NetworkDynamics.observed_symbols(nw) == [EIndex(1, :₋P), EIndex(1, :P), EIndex(2, :₋P), EIndex(2, :P), EIndex(3, :₋P), EIndex(3, :P)]

    @test SII.parameter_symbols(nw) == [VIndex(1, :M),
                                        VIndex(1, :D),
                                        VIndex(1, :Pm),
                                        VIndex(2, :M),
                                        VIndex(2, :D),
                                        VIndex(2, :Pm),
                                        VIndex(3, :M),
                                        VIndex(3, :D),
                                        VIndex(3, :Pm),
                                        EIndex(1, :K),
                                        EIndex(2, :K),
                                        EIndex(3, :K)]
    SII.all_variable_symbols(nw)

    @test filter(s->SII.is_observed(nw,s), SII.all_symbols(nw)) == NetworkDynamics.observed_symbols(nw)
    @test filter(s->SII.is_parameter(nw,s), SII.all_symbols(nw)) == SII.parameter_symbols(nw)
    @test filter(s->SII.is_variable(nw,s), SII.all_symbols(nw)) == SII.variable_symbols(nw)

    # An observable lives on two timeseries here, the continuous states and the discrete
    # parameters. SII refused that combination until 0.3.53; since then it evaluates the
    # observable at every saved time, using the parameters in effect at that time.
    if pkgversion(SII) ≥ v"0.3.53"
        @test sol[EIndex(1,:P)] ≈ sol(sol.t, idxs=EIndex(1,:P)).u
        @test sol[EIndex(2,:P)] ≈ sol(sol.t, idxs=EIndex(2,:P)).u
        @test sol[EIndex(3,:P)] ≈ sol(sol.t, idxs=EIndex(3,:P)).u
        @test sol[EIndex(1:3,:P)] == sol[[EIndex(1,:P),EIndex(2,:P),EIndex(3,:P)]]
    else
        @test_broken sol[EIndex(1,:P)] isa Vector
        @test_broken sol[EIndex(2,:P)] isa Vector
        @test_broken sol[EIndex(3,:P)] isa Vector
        @test_broken sol[EIndex(1:3,:P)] == sol[[EIndex(1,:P),EIndex(2,:P),EIndex(3,:P)]]
    end
    @test sol(sol.t, idxs=EIndex(1:3,:P)) == sol(sol.t, idxs=[EIndex(1,:P),EIndex(2,:P),EIndex(3,:P)])
    @test sol(sol.t, idxs=EIndex(1:3,:₋P)) == sol(sol.t, idxs=[EIndex(1,:₋P),EIndex(2,:₋P),EIndex(3,:₋P)])
    @test sol(sol.t, idxs=EIndex(1,:P)).u == -1* sol(sol.t, idxs=EIndex(1,:₋P)).u
end


####
#### more complex problem
####
@testset "Test more complex problem" begin
    g = complete_graph(4)
    vf = [Lib.kuramoto_second(), Lib.diffusion_vertex(), Lib.kuramoto_second(), Lib.diffusion_vertex()]
    ef = [Lib.diffusion_odeedge(),
        Lib.kuramoto_edge(),
        Lib.kuramoto_edge(),
        Lib.diffusion_edge_fid(),
        Lib.diffusion_odeedge(),
        Lib.diffusion_edge_fid()]
    nw = Network(g, vf, ef)
    prob = ODEProblem(nw, rand(dim(nw)), (0,1), rand(pdim(nw)))
    Main.test_execution_styles(prob) # testing all ex styles #src
    sol = solve(prob, Tsit5())

    @test SII.variable_index.(Ref(nw), SII.variable_symbols(nw)) == 1:dim(nw)
    @test SII.parameter_index.(Ref(nw), SII.parameter_symbols(nw)) == 1:pdim(nw)

    ####
    #### State tests
    ####
    @testset "State Tests" begin
        s = NWState(sol, 1.0)
        @test SII.getu(s, EIndex(1,:e_dst))(s) == uflat(s)[7]
        @test SII.getp(s, VPIndex(1,:M))(s) ==pflat(s)[1]
        @test SII.getp(s, VIndex(1,:M))(s) ==pflat(s)[1]

        @test SII.is_variable(nw, EIndex(1,:e_dst))
        @test SII.variable_index(nw, EIndex(1,:e_dst)) == 7

        @test map(idx->s[idx], SII.variable_symbols(nw)) == uflat(s)
        @test map(idx->s[idx], SII.parameter_symbols(nw)) == pflat(s)
        NetworkDynamics.observed_symbols(nw) .=> map(idx->s[idx], NetworkDynamics.observed_symbols(nw))

        @test s[VPIndex(1,:M)] != 1.0
        s[VPIndex(1,:M)] = 1
        @test s[VPIndex(1,:M)] == 1.0
        s.v[1,:M] = 42
        @test s[VIndex(1,:M)] == 42
        @test s.v[1]["δ"] == s[VIndex(1,:δ)]

        @test s[VIndex(1,2)] != 1.0
        s[VIndex(1,2)] = 1.0
        @test s[VIndex(1,2)] == 1.0

        @test s.v[1,1] == s[VIndex(1,1)]
        s.v[1,1] = 15
        @test s.v[1,1] == s[VIndex(1,1)] == 15

        @test s.e[5,:e_src] == s[EIndex(5,:e_src)]
        s.e[5,:e_src] = 13.5
        @test s.e[5,:e_src] == s[EIndex(5,:e_src)] == 13.5

        @test s.p.v[1,1] == s[VPIndex(1,1)]
        s.p.v[1,1] = 10
        @test s.p.v[1,1] == s[VPIndex(1,1)] == 10

        @test s.p.e[1,1] == s[EPIndex(1,1)]
        s.p.e[1,1] = 10
        @test s.p.e[1,1] == s[EPIndex(1,1)] == 10

        @test s.v[[1,3],:δ] == s.v[[1,3]][:δ]
        s.v[[1,3],:δ] = (17, 9)
        @test s.v[[1,3],:δ] == s.v[[1,3]][:δ] == [17,9]
        @test s.v[[1,3],:δ] == s[vidxs(s,:,"δ")]
        @test_throws DimensionMismatch s.v[[1,3],:δ] = 1
        @test_throws DimensionMismatch s.p.e[[1,5], :τ] = 1

        s.p.e[1,:τ] = 7
        s.p.e(1,:τ)
        @test s.p.e[1,:τ] == 7

        s.e.p[1,:τ] = 2
        @test s.e.p[1,:τ] == 2

        @test_throws DimensionMismatch s.p.e[[1,5], :τ] = 1
        @test_throws DimensionMismatch s.p.e[[1,5], :τ] = (1,2,3)

        s.p.e[[1,5], :τ] = (1,1)
        @test s.p.e[[1,5], :τ] == [1,1]
        s.v[[1,3],:δ] .= (1,2)
        @test s.v[[1,3],:δ] == [1,2]
        @test_throws DimensionMismatch s.v[1,:δ] = (1,2)
        @test_throws DimensionMismatch s.p.e[1,:τ] = [1,2]
        @test_throws DimensionMismatch s[vidxs(s,:,"δ")] = 1
        @test s.p[vpidxs(s,:,"M")] == s.p[[VIndex(1,:M), VIndex(3,:M)]]

        s.p[vpidxs(s,:,"M")] .= 4
        @test s[vpidxs(s,:,"M")] == [4,4]
        s[vpidxs(s,:,"M")] .= 5
        @test s[vpidxs(s,:,"M")] == [5,5]

        s_no_p = NWState(sol, sol(1.0))
        show(stdout, MIME"text/plain"(), s_no_p.v.p)
        just_p = NWParameter(nw)
        show(stdout, MIME"text/plain"(), FilteringProxy(just_p).s)
        @test_throws ErrorException FilteringProxy(just_p).s.v[:, "δ"]
        @test FilteringProxy(s_no_p).s.v[:]["δ"] == FilteringProxy(s_no_p).s.v[:, "δ"]

        s.v[1, :]
        s.v[1][:]
        s.v[1]
        s.v[:]
        s.v(r"[mM]")

        show(stdout, MIME"text/plain"(), s.v[r"[mM]"])
        show(stdout, MIME"text/plain"(), s.v["moto"])
        show(stdout, MIME"text/plain"(), s.e[[1,"ode", r"fid", :kuramoto_edge]])

        show(stdout, MIME"text/plain"(), s.e[[1,"ode", r"fid", :kuramoto_edge]]("dst"))
        show(stdout, MIME"text/plain"(), s.e[[1,"ode", r"fid", :kuramoto_edge]](:e_dst))

        # Test FilteringProxy show methods with various combinations
        show(stdout, MIME"text/plain"(), FilteringProxy(s).v[r"δ"])
        show(stdout, MIME"text/plain"(), FilteringProxy(s).v[["δ", r"ω", 1]])
        show(stdout, MIME"text/plain"(), FilteringProxy(s).e[("K", r"τ")])
        @test_throws ArgumentError FilteringProxy(s)([1, VIndex(2)])
        show(stdout, MIME"text/plain"(), FilteringProxy(s)([VIndex(r"δ"), EIndex("K")]))
        show(stdout, MIME"text/plain"(), FilteringProxy(s)([VIndex([r"δ", "ω", 1]), EIndex("K")]))
        show(stdout, MIME"text/plain"(), FilteringProxy(s)(VIndex([1, "δ", r"ω"])))
        show(stdout, MIME"text/plain"(), FilteringProxy(s).v[VIndex(:)])
        show(stdout, MIME"text/plain"(), FilteringProxy(s)((VIndex(r"δ"), EIndex([1, "K"]))))
        show(stdout, MIME"text/plain"(), FilteringProxy(s).e[[1, "ode", r"fid"]])
        show(stdout, MIME"text/plain"(), FilteringProxy(FilteringProxy(s), s=true, p=false).v)

        @test s.v[:][] == values(s.v[:])
        using NetworkDynamics: FilteringProxy
        f_sp = FilteringProxy(FilteringProxy(s), s=true, p=true)
        @test f_sp[VIndex(:)][:] == f_sp[VIndex(:)][StateIdx(:)]
        f_p = FilteringProxy(FilteringProxy(s), s=false, p=true)
        @test f_p[VIndex(:)][:] == f_sp[VIndex(:)][ParamIdx(:)]

        @test f_sp[VIndex(:)][(1,2)] == f_sp[VIndex(:)][[1,2]]

        # test vector valued ambiguity
        s.v[(1,2)]
        s.v[:][(1,2)]
        s.v[:][[1,2]]

        # test dotview for empty getindex
        s.v(1, StateIdx(:)) .= 2
        @test s.v[1, StateIdx(:)] == [2, 2]
        s.v(1, StateIdx(:))[] .= 3
        @test s.v[1, StateIdx(:)] == [3, 3]
        s.v(1, StateIdx(:))[] = [4,5]
        @test s.v[1, StateIdx(:)] == [4, 5]
        s.v[1, StateIdx(:)] = [7,8]
        @test s.v[1, StateIdx(:)] == [7, 8]

        s.v(varfilter=r"foo")
        FilteringProxy(s)(varfilter="foo")
        NetworkDynamics._explain_compfilter(VIndex(1:2))
        NetworkDynamics._explain_compfilter(VIndex(:concrete_name))
        NetworkDynamics._explain_compfilter([VIndex(:concrete_name), EIndex(:)])
        NetworkDynamics._explain_compfilter([VIndex(:concrete_name), EIndex(r"foo")])
        NetworkDynamics._explain_compfilter(VIndex(["foo", r"bar"]))
        s.v["foo"]
        s.e[:](r"unmatched_regex")
        s.v[["foo", 1:2, r"bar"]](["foo", :bar])
    end

    @testset "Test colon indexing" begin
        s = NWState(sol, 1.0)
        @test NetworkDynamics._resolve_colon(nw, VIndex(:, :δ)) == VIndex(1:nv(g), :δ)
        @test NetworkDynamics._resolve_colon(nw, EIndex(:, :δ)) == EIndex(1:ne(g), :δ)
        @test NetworkDynamics._resolve_colon(nw, VPIndex(:, :δ)) == VPIndex(1:nv(g), :δ)
        @test NetworkDynamics._resolve_colon(nw, EPIndex(:, :δ)) == EPIndex(1:ne(g), :δ)
        @test NetworkDynamics._resolve_colon(nw, VIndex(3, :)) == VIndex(3, 1:2)
        @test NetworkDynamics._resolve_colon(nw, VPIndex(3, :)) == VPIndex(3, 1:3)
        @test NetworkDynamics._resolve_colon(nw, EIndex(4, :)) == EIndex(4, 1:0)
        @test NetworkDynamics._resolve_colon(nw, EPIndex(4, :)) == EPIndex(4, 1:1)

        @inferred NetworkDynamics._resolve_colon(nw, VIndex(:, :δ))
        @inferred NetworkDynamics._resolve_colon(nw, EIndex(:, :δ))
        @inferred NetworkDynamics._resolve_colon(nw, VPIndex(:, :δ))
        @inferred NetworkDynamics._resolve_colon(nw, EPIndex(:, :δ))
        @inferred NetworkDynamics._resolve_colon(nw, VIndex(3, :))
        @inferred NetworkDynamics._resolve_colon(nw, VPIndex(3, :))
        @inferred NetworkDynamics._resolve_colon(nw, EIndex(4, :))
        @inferred NetworkDynamics._resolve_colon(nw, EPIndex(4, :))

        for et in [VIndex, EIndex, VPIndex, EPIndex]
            collect(et(1:2,:δ))
            collect(et(1,1:5))
            collect(et(1,[:foo, :bar]))
            repr.(et(1:2,:δ))
            repr.(et(1,:δ))
        end

        @test s[[VIndex(1,1), VPIndex(1,2)]] == [s[VIndex(1,1)], s[VPIndex(1,2)]] == [uflat(s)[1], pflat(s)[2]]
        @test s[(VIndex(1,1), VPIndex(1,2))] == (s[VIndex(1,1)], s[VPIndex(1,2)]) == (uflat(s)[1], pflat(s)[2])
        @test s[[VIndex(1,1), VIndex(1,2)]] == [s[VIndex(1,1)], s[VIndex(1,2)]] == [uflat(s)[1], uflat(s)[2]]
        @test s[(VIndex(1,1), VIndex(1,2))] == (s[VIndex(1,1)], s[VIndex(1,2)]) == (uflat(s)[1], uflat(s)[2])

        @test s[VIndex(:,1)] == s[VIndex(1:4,1)]
        @test_broken s[EIndex(:,1)] == s[EIndex(1:6,1)]

                # variable     variable     observed     observed
        mixedidx = [VIndex(1,1), EIndex(1,1), EIndex(2,:P), EIndex(3,:P)]
        @test SII.is_observed.(s, mixedidx) == [0,0,1,1]
        @test SII.is_variable.(s, mixedidx) == [1,1,0,0]
        s[mixedidx] # -> calls observed for all indices

        mixedidx = [VIndex(1,1), EIndex(1,1), EIndex(2,:P)]
        @test SII.is_observed.(s, mixedidx) == [0,0,1]
        @test SII.is_variable.(s, mixedidx) == [1,1,0]
        s[mixedidx] # -> calls observed for all indices

        @test_broken s[EIndex(:,1)]
        idx = EIndex(:,1)

        @test !SII.is_variable(s, EIndex(:,1))

        using NetworkDynamics: _expand_and_collect
        @test _expand_and_collect(nw, VIndex(1,1)) == VIndex(1,1)
        @test _expand_and_collect(nw, VIndex(:,1)) == collect(VIndex(1:nv(g),1))
        @test _expand_and_collect(nw, [VIndex(:,1)]) == collect(VIndex(1:nv(g),1))
        @test _expand_and_collect(nw, [EIndex(4,5), VIndex(:,1)]) == vcat(EIndex(4,5), collect(VIndex(1:nv(g),1)))
        @test _expand_and_collect(nw, [EIndex(1:2,5), VIndex(:,1)]) == vcat(collect(EIndex(1:2,5)), collect(VIndex(1:nv(g),1)))
    end


    @testset "Test performance of different index types" begin
        s = NWState(sol, 1.0)
        idxtypes = [
            VIndex(1,1), # variable
            EIndex(1,1), # variable
            EIndex(2,:P), # observed
            VPIndex(1,1), # parameter
            EPIndex(1,1), # parameter
            VIndex(1,1:1), # variable bc
            EIndex(1,1:1), # variable bc
            EIndex(2,[:P,:₋P]), # observed bc # does not work with ranges anymore
            VPIndex(1,1:1), # parameter bc
            EPIndex(1,1:1), # parameter bc
            VIndex(1,:), # variable bc
            # EIndex(1,:), # observed bc
            # EIndex(2,:), # variable bc
            VPIndex(1,:), # parameter bc
            EPIndex(1,:), # parameter bc
            VIndex(:,1), # variable bc first
            # EIndex(:,1), # observed bc first
            # EIndex(:,1), # variable bc first
            # VPIndex(:,1), # parameter bc first
            EPIndex(:,1), # parameter bc first
            VIndex(1:3,1), # variable bc first
            EIndex(2:3,:P), # variable bc first # observables require symbols now
            VPIndex([1,3],1), # parameter bc first
            EPIndex(1:3,1), # parameter bc first
            VIndex(1,[ParamIdx(1), ParamIdx(2)]),
        ]

        using NetworkDynamics: _is_variable
        for idx in idxtypes
            println("Test $idx")
            s[idx]
            # @inferred SII.is_variable(s, idx)
        end

        # is_xxx methods
        @info "Test is_variable"
        for idx in idxtypes
            b = @b SII.is_variable($s,$idx)
            if b.allocs != 0
                println(idx, " => ", b.allocs, " allocations")
            end
            @test b.allocs==0
        end
        @info "Test is_parameter"
        for idx in idxtypes
            b = @b SII.is_parameter($s,$idx)
            if b.allocs != 0
                println(idx, " => ", b.allocs, " allocations")
            end
            @test b.allocs==0
        end
        @info "Test is_observed"
        for idx in idxtypes
            b = @b SII.is_observed($s,$idx)
            if b.allocs != 0
                println(idx, " => ", b.allocs, " allocations")
            end
            @test b.allocs==0
        end

        # index methods
        @info "Test variable_index"
        for idx in idxtypes
            SII.is_variable(s, idx) || continue
            b = @b SII.variable_index($s,$idx)
            if b.allocs != 0
                println(idx, " => ", b.allocs, " allocations")
            end
            @test b.allocs <= 4 # 2 for the array, 2 if the broadcast was compiled un-inlined earlier
        end
        @info "Test parameter_index"
        for idx in idxtypes
            SII.is_parameter(s, idx) || continue
            b = @b SII.parameter_index($s,$idx)
            if b.allocs != 0
                println(idx, " => ", b.allocs, " allocations")
            end
            @test b.allocs <= 4 # 2 for the array, 2 if the broadcast was compiled un-inlined earlier
        end
        @info "Test observed"
        for idx in idxtypes
            SII.is_observed(s, idx) || continue
            b = @b SII.observed($s,$idx)
            if b.allocs != 0
                println(idx, " => ", b.allocs, " allocations")
            end
            if VERSION ≥ v"1.11"
                @test b.allocs <= 21
            end
        end

        @info "Test state getindex call"
        for idx in idxtypes
            # HACK: _expand_and_collect to workaround https://github.com/SciML/SymbolicIndexingInterface.jl/issues/94
            _idx = NetworkDynamics._expand_and_collect(s, idx)
            getter = SII.getu(s, _idx)
            b = @b $(SII.getu)($s, $_idx)
            if b.allocs != 0
                println(rpad(idx,21), "=> ", b.allocs, " allocations to generate getter")
            end
            b = @b $getter($s)
            v = getter(s)
            if v isa Number
                @test b.allocs <= 0
                b.allocs != 0 && println(idx, " => ", b.allocs, " allocations to call getter")
            elseif v isa AbstractArray
                @test b.allocs <= 2
                b.allocs > 2 && println(idx, " => ", b.allocs, " allocations to call getter")
            else
                @test false
            end
        end
    end

    @testset "Test NWState/Parameter Construction" begin
        # tests for state/parameter constructing/conversion
        using NetworkDynamics: _init_flat, filltype
        T = Vector{Float64}
        @test isequal(_init_flat(T, 10, filltype(T)), [NaN for _ in 1:10])
        T = Vector{Int64}
        @test _init_flat(T, 10, filltype(T)) == zeros(10)
        T = Vector{Union{Int64, Nothing}}
        @test _init_flat(T, 10, filltype(T)) == [nothing for _ in 1:10]
        T = Vector{Union{Int64, Missing}}
        @test isequal(_init_flat(T, 10, filltype(T)), [missing for _ in 1:10])
        @test isequal(pflat(NWState(nw)), pflat(NWParameter(nw)))
        p = NWParameter(nw)
        @test isequal(pflat(@test_logs (:warn, r"deprecated") NWState(p; ufill=0)), pflat(p))

        # NWParameter(s) copies s.p
        s = NWState(sol, 0.5)
        p2 = NWParameter(s)
        @test pflat(p2) == pflat(s) && pflat(p2) !== pflat(s)
        @test_throws ArgumentError NWParameter(NWState(nw, uflat(s)))

        # NWState(p, u) keeps p
        s = NWState(p2, uflat(s))
        @test s.p === p2

        # NWState(prob) and NWParameter(prob) copy the values of prob
        s = NWState(prob)
        @test uflat(s) == prob.u0 && uflat(s) !== prob.u0
        @test pflat(s) == prob.p && pflat(s) !== prob.p
        @test s.t == prob.tspan[1]
        p3 = NWParameter(prob)
        @test pflat(p3) == prob.p && pflat(p3) !== prob.p
        # keywords don't fall through to the deprecated metadata constructor
        s32 = @test_logs NWState(prob; utype=Vector{Float32}, ptype=Vector{Float32})
        @test uflat(s32) isa Vector{Float32} && uflat(s32) ≈ prob.u0
        @test pflat(s32) isa Vector{Float32} && pflat(s32) ≈ prob.p
        @test pflat(@test_logs NWParameter(prob; ptype=Vector{Float32})) isa Vector{Float32}
        int = init(prob, Tsit5())
        @test_throws ArgumentError NWState(int; utype=Vector{Float32})
        @test_throws ArgumentError NWParameter(int; ptype=Vector{Float32})

        # anything else is deprecated for the metadata constructors
        @test_logs (:warn, r"deprecated") NWState(sol)
        @test_logs (:warn, r"deprecated") NWParameter(sol)
        @test_logs (:warn, r"deprecated") NWState(NWState(nw).v)
        @test isequal(uflat(@test_logs (:warn,) NWState(sol)), uflat(NWState(nw)))
    end

    @testset "Test NWParameter/NWstate access" begin
        p = NWParameter(nw)
        p.e[2:3,:K] .= 0
        @test p.e[2:3,:K] == [0,0]
        p.e[2:3,:K] = [0,0]
        @test p.e[2:3,:K] == [0,0]

        @test eltype(p) == Float64
        p2 = NWParameter(p; ptype=Vector{Union{Float64,Nothing}})
        @test eltype(p2) == Union{Float64,Nothing}

        p3 = NWParameter(p)
        p.v[1,:M] = 42
        @test p3.v[1,:M] != 42

        s = NWState(nw)
        s[:] .= 1
        s2 = NWState(s, utype=Vector{Float64})
        @test eltype(s2) == Float64

        s.p[:] .= 0
        s3 = NWState(s, utype=Vector{Int}, ptype=Vector{Int})
        @test eltype(NetworkDynamics.uflat(s3)) == Int
        @test eltype(NetworkDynamics.uflat(s3)) == Int
    end
end

@testset "Test index generator methods" begin
    using NetworkDynamics: vidxs, eidxs, vpidxs, epidxs
    fv = (du, u, ein, p, t) -> nothing
    n1 = VertexModel(; f=fv, g=1:2, sym=[:u, :v], psym=[:p1, :p2], name=:VF)
    n2 = VertexModel(; f=fv, g=1:2, sym=[:x1, :x2], psym=[:p1, :p2], obsf=identity, obssym=[:obs1, :obs2], name=:VF)
    n3 = VertexModel(; f=fv, g=1:2, dim=3, name=:Vertex3)

    gss = (odst, vsrc, vdst, p, t) -> nothing
    gfid = (osrc, odst, vsrc, vdst, p ,t) -> nothing
    e1 = EdgeModel(; g=AntiSymmetric(gss), outsym=[:e1])
    e2 = EdgeModel(; g=gfid, outsym=(src=:esrc, dst=:edst))
    g = path_graph(3)
    nw = Network(g, [n1, n2, n3], [e1, e2])

    @test vidxs(nw) == [VIndex(1, :u),
                        VIndex(1, :v),
                        VIndex(1, :p1),
                        VIndex(1, :p2),
                        VIndex(2, :x1),
                        VIndex(2, :x2),
                        VIndex(2, :p1),
                        VIndex(2, :p2),
                        VIndex(2, :obs1),
                        VIndex(2, :obs2),
                        VIndex(3, :v₁),
                        VIndex(3, :v₂),
                        VIndex(3, :v₃)]
    @test eidxs(nw) == [EIndex(1, :₋e1),
                        EIndex(1, :e1),
                        EIndex(2, :esrc),
                        EIndex(2, :edst)]

    @test vidxs(nw, 1) == [VIndex(1, :u), VIndex(1, :v), VIndex(1, :p1), VIndex(1, :p2)]
    @test vidxs(nw, :VF) == [VIndex(1, :u),
                             VIndex(1, :v),
                             VIndex(1, :p1),
                             VIndex(1, :p2),
                             VIndex(2, :x1),
                             VIndex(2, :x2),
                             VIndex(2, :p1),
                             VIndex(2, :p2),
                             VIndex(2, :obs1),
                             VIndex(2, :obs2)]
    @test vidxs(nw, "3") == [VIndex(3, :v₁),
                             VIndex(3, :v₂),
                             VIndex(3, :v₃)]
    @test vidxs(nw, :, "v") == [VIndex(1, :v),
                                VIndex(3, :v₁),
                                VIndex(3, :v₂),
                                VIndex(3, :v₃)]
    @test vidxs(nw, 2, "v") == VIndex[]
    @test vpidxs(nw,:,"p") == vpidxs(nw,:,:) == [VPIndex(1, :p1),
                                                 VPIndex(1, :p2),
                                                 VPIndex(2, :p1),
                                                 VPIndex(2, :p2)]
    @test epidxs(nw,:,:) == EIndex[]
end

@testset "Timseries parameter test" begin
    fv = (du, u, ein, p, t) -> nothing
    n1 = VertexModel(; f=fv, g=1:2, sym=[:u, :v], psym=[:p1, :p2])
    n2 = VertexModel(; f=fv, g=1:2, sym=[:x1, :x2], psym=[:p1, :p2], obsf=identity, obssym=[:obs1, :obs2])
    n3 = VertexModel(; f=fv, g=1:2, dim=3, name=:Vertex3)

    gss = (odst, vsrc, vdst, p, t) -> nothing
    gfid = (osrc, odst, vsrc, vdst, p ,t) -> nothing
    e1 = EdgeModel(; g=AntiSymmetric(gss), outsym=[:e1])
    e2 = EdgeModel(; g=gfid, outsym=(src=:esrc, dst=:edst))
    g = path_graph(3)
    nw = Network(g, [n1, n2, n3], [e1, e2])

    @test SII.get_all_timeseries_indexes(nw, :t) == Set([SII.ContinuousTimeseries()])
    # https://github.com/SciML/SymbolicIndexingInterface.jl/issues/95
    @test_broken SII.get_all_timeseries_indexes(nw, :x) == Set()

    @test SII.get_all_timeseries_indexes(nw, VIndex(1,:u)) == Set([SII.ContinuousTimeseries()])
    @test SII.get_all_timeseries_indexes(nw, VPIndex(1,:p1)) == Set([1])
    @test SII.get_all_timeseries_indexes(nw, [VIndex(1,:u), VPIndex(1,:p1)]) == Set([SII.ContinuousTimeseries(), 1])
end

@testset "ParameterLog" begin
    PL = NetworkDynamics.ParameterLog
    # p₂ changes three times, p₁ and p₄ once, p₃ never
    ps = [[1.0, 2, 3, 4], [1.0, 5, 3, 4], [1.0, 6, 3, 0], [1.0, 5, 3, 0], [7.0, 5, 3, 0]]
    log = PL(ps[1])
    foreach(p -> push!(log, p), ps[2:end])
    @test length(log) == 5
    @test log.tracks[1] == [(5, 7.0)]
    @test log.tracks[2] == [(2, 5.0), (3, 6.0), (4, 5.0)]
    @test !isassigned(log.tracks, 3)
    @test log.tracks[4] == [(3, 0.0)]
    @test log[3][2] == 6.0
    @test all(collect(log[n]) == ps[n] for n in eachindex(ps)) # single entries
    @test all(copy(log[n]) == ps[n] for n in eachindex(ps))    # full rebuild

    # a save without changes adds a snapshot but no entries
    push!(log, ps[end])
    @test length(log) == 6
    @test log[6] == ps[end]
    @test length(log.tracks[2]) == 3

    # the log keeps its own copy of the pushed values
    p = [7.0, 5, 9, 0]
    push!(log, p)
    p[3] = 100
    @test log[7][3] == 9.0

    c = copy(log)
    push!(c, zeros(4))
    @test length(log) == 7 && length(c) == 8
    @test log[7] == [7.0, 5, 9, 0]

    @test_throws DimensionMismatch push!(log, zeros(5))
    @test length(log) == 7 # a failed push leaves the log untouched
    @test_throws BoundsError log[8]

    # compare against dense copies, NaN and signed zeros included
    rng = StableRNG(1)
    P = 50
    p = rand(rng, P)
    dense = [copy(p)]
    log = PL(p)
    for _ in 2:200
        for _ in 1:rand(rng, 0:3)
            p[rand(rng, 1:P)] = rand(rng, (NaN, 0.0, -0.0, rand(rng)))
        end
        push!(dense, copy(p))
        push!(log, p)
    end
    @test all(isequal(collect(log[n]), dense[n]) for n in eachindex(dense))
    @test all(isequal(copy(log[n]), dense[n]) for n in eachindex(dense))
end

# test named vertices and edges
@testset "test sym indices for named edges/vertices" begin
    v1 = Lib.kuramoto_second(name=:v1)
    v2 = Lib.kuramoto_second(name=:v2)
    v3 = Lib.kuramoto_second(name=:v3)
    e1 = Lib.kuramoto_edge(name=:e1)
    e2 = Lib.kuramoto_edge(name=:e2)
    e3 = Lib.kuramoto_edge(name=:e3)
    g = complete_graph(3)
    nw = Network(g, [v1, v2, v3], [e1, e2, e3])
    s = NWState(nw, collect(1:dim(nw)), collect(dim(nw)+1:dim(nw)+pdim(nw)))
    @test isempty(s.v[:v, 1])
    @test s.v[:v1, 1] == s[VIndex(1,1)]
    @test s.v[:v2, 1] == s[VIndex(2,1)]
    @test s.v[:v3, 1] == s[VIndex(3,1)]
    @test s.e[:e1, :P] == s[EIndex(1,:P)]
    @test s.e[:e2, :P] == s[EIndex(2,:P)]
    @test s.e[:e3, :P] == s[EIndex(3,:P)]
    @test isempty(s.p.v[:v, 1])
    @test s.p.v[:v1, 1] == s[VPIndex(1,1)]
    @test s.p.v[:v2, 1] == s[VPIndex(2,1)]
    @test s.p.v[:v3, 1] == s[VPIndex(3,1)]
    @test s.p.e[:e1, 1] == s[EPIndex(1,1)]
    @test s.p.e[:e2, 1] == s[EPIndex(2,1)]
    @test s.p.e[:e3, 1] == s[EPIndex(3,1)]
end

# test observed for inputs
@testset "test observing of model input" begin
    v1 = Lib.kuramoto_second(name=:v1, vidx=1, insym=[:Pin])
    v2 = Lib.kuramoto_second(name=:v2, vidx=2, insym=[:Pin])
    v3 = Lib.kuramoto_second(name=:v3, vidx=3, insym=[:Pin])
    e1 = Lib.kuramoto_edge(name=:e1, src=1, dst=2, insym=[:δin])
    e2 = Lib.kuramoto_edge(name=:e2, src=2, dst=3, insym=[:δin])
    nw = Network([v1,v2,v3], [e1,e2])
    s = NWState(nw, rand(dim(nw)), rand(pdim(nw)))
    @test s[VIndex(:v1, :Pin)] == s[EIndex(:e1, :₋P)]
    @test s[VIndex(:v2, :Pin)] == s[EIndex(:e1, :P)] + s[EIndex(:e2, :₋P)]
    @test s[VIndex(:v3, :Pin)] == s[EIndex(:e2, :P)]
    @test s[EIndex(:e1, :src₊δin)] == s[VIndex(:v1, :δ)]
    @test s[EIndex(:e1, :dst₊δin)] == s[VIndex(:v2, :δ)]
    @test s[EIndex(:e2, :src₊δin)] == s[VIndex(:v2, :δ)]
    @test s[EIndex(:e2, :dst₊δin)] == s[VIndex(:v3, :δ)]
end

@testset "test observed expressions" begin
    v1 = Lib.kuramoto_second(name=:v1, vidx=1, insym=[:Pin])
    v2 = Lib.kuramoto_second(name=:v2, vidx=2, insym=[:Pin])
    v3 = Lib.kuramoto_second(name=:v3, vidx=3, insym=[:Pin])
    e1 = Lib.kuramoto_edge(name=:e1, src=1, dst=2, insym=[:δin])
    e2 = Lib.kuramoto_edge(name=:e2, src=2, dst=3, insym=[:δin])
    nw = Network([v1,v2,v3], [e1,e2])
    s = NWState(nw, rand(dim(nw)), rand(pdim(nw)))

    obsex = @obsex(VIndex(1,:δ) + VIndex(2,:δ))
    @test s[obsex] == s[VIndex(1,:δ)] + s[VIndex(2,:δ)]
    @test s[@obsex VIndex(1,:δ) - EIndex(:e1, :src₊δin)] == 0

    @test SII.getname(@obsex(VIndex(1,:δ) + VIndex(2,:δ))) == Symbol("v1₊δ+v2₊δ")
    @test SII.getname(@obsex(δ²=VIndex(1,:δ)^2)) == :δ²

    @test s[@obsex(vidxs(s, :, :δ) .- VIndex(1, :δ))] == [0, s[VIndex(2,:δ)] - s[VIndex(1,:δ)], s[VIndex(3,:δ)] - s[VIndex(1,:δ)]]

    obsex = @obsex(δ_rel = vidxs(s, :, :δ) .- VIndex(1, :δ))
end

@testset "test performace of created observed functions" begin
    v1 = Lib.kuramoto_second(name=:v1, vidx=1, insym=[:Pin])
    v2 = Lib.swing_mtk(name=:v2, vidx=2)
    v3 = Lib.swing_mtk(name=:v3, vidx=3)
    set_default!(v2, :Pmech, -1.0)
    set_default!(v3, :Pmech, 0)
    e1 = Lib.kuramoto_edge(name=:e12, src=1, dst=2)
    e2 = Lib.kuramoto_edge(name=:e23, src=2, dst=3)
    set_default!(e1, :K, 1.0)
    set_default!(e2, :K, 1.0)
    nw = Network([v1,v2,v3],[e1,e2])

    s = NWState(nw)
    # normal state, observed and output state
    idxs1 = [VIndex(1,:δ), VIndex(2, :Pdamping), VIndex(3,:Pdamping), EIndex(1,:P), VIndex(2,:P)]
    idxs2 = [VIndex(1,:δ), VIndex(2,:θ)]
    # full call
    # @b $s[$idxs1] # 134 106 94 101 130 174
    # @b $s[$idxs2] # 31  31 34 40 44

    # scalar call
    # @b $s[$(VIndex(2,:Pdamping))] # 28 58 59

    # @b SII.observed($nw, $(VIndex(2,:Pdamping))) # 15 39 40
    # @b SII.observed($nw, $(VIndex(2,:θ))) # 7 5 14 15

    b = @b SII.observed($nw, $idxs1) # 69 36 42 30 37 47 64 if VERSION ≥ v"1.11"
    if VERSION ≥ v"1.11"
        @test b.allocs <= 97
    end
    b = @b SII.observed($nw, $idxs2) # 12 7 10 5 14
    if VERSION ≥ v"1.11"
        @test b.allocs <= 17 # one is the boxed `buffer_caches` of the untyped network
    end

    obsf1 = SII.observed(nw, idxs1)
    obsf2 = SII.observed(nw, idxs2)
    # @b $obsf1($(rand(dim(nw))), $(rand(pdim(nw))), NaN) # 81ns 2 allocs
    # @b $obsf2($(rand(dim(nw))), $(rand(pdim(nw))), NaN) # 34ns 2 allocs
    b = @b $obsf1($(rand(dim(nw))), $(rand(pdim(nw))), NaN, $(zeros(length(idxs1)))) # 64ns 0 allocs
    @test b.allocs == 0
    b = @b $obsf2($(rand(dim(nw))), $(rand(pdim(nw))), NaN, $(zeros(length(idxs2)))) # 17ns 0 allocs
    @test b.allocs == 0
end

@testset "observed closure type does not depend on the network" begin
    vslack = Lib.dqbus_slack()
    vpv = Lib.dqbus_pv(Pset=1.5, Vset=1.0)
    vpq = Lib.dqbus_pq(Pset=-1.0, Qset=-0.1)
    vswing = Lib.dqbus_swing()
    e = Lib.dqline(X=0.1, R=0.01)
    # same models at other positions, other topology, and an extra model nobody observes
    nw1 = Network(path_graph(4), [vslack, vpv, vpq, vswing], e; dealias=true)
    nw2 = Network(cycle_graph(6), [vpq, vswing, vpv, Lib.dqbus_swing_and_load(), vslack, vpq], e; dealias=true)
    @test typeof(nw1) == typeof(nw2)
    @test typeof(nw1.core) != typeof(nw2.core)

    function closure_types(syms1, syms2)
        f1, f2 = SII.observed(nw1, syms1), SII.observed(nw2, syms2)
        @test !occursin(string(typeof(nw1.core)), string(typeof(f1)))
        @test !occursin(string(typeof(nw2.core)), string(typeof(f2)))
        typeof(f1), typeof(f2)
    end

    # one observed model plus a state, an input and an output
    T1, T2 = closure_types(
        [VIndex(3, :Pinj), VIndex(3, :u_mag), VIndex(4, :θ), VIndex(2, :i_r), VIndex(3, :u_r)],
        [VIndex(1, :Pinj), VIndex(6, :u_mag), VIndex(2, :θ), VIndex(3, :i_r), VIndex(6, :u_r)])
    @test T1 == T2
    T1, T2 = closure_types(VIndex(3, :Pinj), VIndex(6, :Pinj))
    @test T1 == T2

    # several observed models, vertices and edges: the batches are sorted by type
    T1, T2 = closure_types(
        [VIndex(3, :Pinj), VIndex(2, :Qinj), VIndex(1, :u_mag), EIndex(1, :src_P)],
        [VIndex(6, :Pinj), VIndex(3, :Qinj), VIndex(5, :u_mag), EIndex(4, :src_P)])
    @test T1 == T2

    # a fully typed network puts its core into the closure
    nw1t = Network(nw1; fullytyped=true)
    @test occursin(string(typeof(nw1t.core)), string(typeof(SII.observed(nw1t, VIndex(3, :Pinj)))))
end

@testset "test edge indexing with Pair syntax" begin
    # Create a simple network with named vertices for testing
    v1 = Lib.kuramoto_second(name=:v1)
    v2 = Lib.kuramoto_second(name=:v2)
    v3 = Lib.kuramoto_second(name=:v3)
    e12 = Lib.kuramoto_edge(name=:e12)
    e23 = Lib.kuramoto_edge(name=:e23)
    g = path_graph(3)
    nw = Network(g, [v1, v2, v3], [e12, e23])

    # Basic pair syntax tests
    @test SII.is_observed(nw, EIndex(1=>2, :P))
    @test SII.is_observed(nw, EIndex(:v1=>:v2, :P))
    @test SII.is_parameter(nw, EPIndex(1=>2, :K))
    @test SII.is_parameter(nw, EPIndex(:v1=>:v2, :K))

    # Test that pairs resolve to regular indices
    @test SII.parameter_index(nw, EPIndex(1=>2, :K)) == SII.parameter_index(nw, EPIndex(1, :K))
    @test SII.parameter_index(nw, EPIndex(:v1=>:v2, :K)) == SII.parameter_index(nw, EPIndex(1, :K))
    @test SII.parameter_index(nw, EPIndex(:v1=>2, :K)) == SII.parameter_index(nw, EPIndex(1, :K))

    # Error cases
    @test_throws ArgumentError SII.parameter_index(nw, EPIndex(1=>3, :K))  # no direct edge
    @test_throws ArgumentError SII.parameter_index(nw, EPIndex(:nonexistent=>:v2, :K))  # invalid vertex

    # Test with solution and state objects
    u0 = rand(dim(nw))
    p = rand(pdim(nw))
    prob = ODEProblem(nw, u0, (0.0, 1.0), p)
    sol = solve(prob, Tsit5())
    s = NWState(nw, u0, p)

    # Solution indexing
    @test sol([0.1, 0.5], idxs=EIndex(1=>2, :P)).u ≈ sol([0.1, 0.5], idxs=EIndex(1, :P)).u
    @test sol([0.1, 0.5], idxs=EIndex(:v1=>:v2, :P)).u ≈ sol([0.1, 0.5], idxs=EIndex(1, :P)).u

    # State access
    @test s[EIndex(1=>2, :P)] == s[EIndex(1, :P)]
    @test s[EIndex(:v1=>:v2, :P)] == s[EIndex(1, :P)]
    @test s[EPIndex(1=>2, :K)] == s[EPIndex(1, :K)]
    @test s[EPIndex(:v1=>:v2, :K)] == s[EPIndex(1, :K)]

    # Proxy syntax
    @test s.e[1=>2, :P] == s[EIndex(1, :P)]
    @test s.e[:v1=>:v2, :P] == s[EIndex(1, :P)]
    s.p.e[1=>2, :K] = 2.71
    @test s.p.e[1, :K] == 2.71
    @test s.p[EPIndex(1=>2, :K)] == 2.71

    # Multiple edge access
    edges_int = [EIndex(1=>2, :P), EIndex(2=>3, :P)]
    edges_named = [EIndex(:v1=>:v2, :P), EIndex(:v2=>:v3, :P)]
    edges_regular = [EIndex(1, :P), EIndex(2, :P)]
    @test s[edges_int] == s[edges_regular]
    @test s[edges_named] == s[edges_regular]

    # naming
    @test SII.getname(EIndex(1=>2, :P)) == :v1ₜₒv2₊P
    @test SII.getname(EIndex(:a=>:b, :P)) == :aₜₒb₊P
    @test SII.getname(EIndex(:a=>2, :P)) == :aₜₒv2₊P
    @test SII.getname(EIndex(1=>:b, :P)) == :v1ₜₒb₊P
end

@testset "test comparioson of NWState/NWPara" begin
    # Create test network
    g = path_graph(2)
    vf = Lib.kuramoto_second()
    ef = Lib.kuramoto_edge()
    nw = Network(g, vf, ef)

    # Test NWParameter comparison
    p1 = NWParameter(nw; default=false)
    pflat(p1) .= [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]

    p2 = NWParameter(nw; default=false)
    pflat(p2) .= [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]

    p3 = NWParameter(nw; default=false)
    pflat(p3) .= [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.1]  # slightly different

    # Test exact equality
    @test p1 == p2
    @test p1 != p3

    # Test approximate equality
    @test isapprox(p1, p2)
    @test isapprox(p1, p3; atol=0.2)
    @test !isapprox(p1, p3; atol=0.05)

    # Test NWState comparison
    s1 = NWState(nw; default=false)
    uflat(s1) .= [0.1, 0.2, 0.3, 0.4]  # state values
    pflat(s1) .= [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]  # parameter values

    s2 = NWState(nw; default=false)
    uflat(s2) .= [0.1, 0.2, 0.3, 0.4]
    pflat(s2) .= [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]

    s3 = NWState(nw; default=false)
    uflat(s3) .= [0.1, 0.2, 0.3, 0.41]  # slightly different state
    pflat(s3) .= [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]

    # Test exact equality
    @test s1 == s2
    @test s1 != s3

    # Test approximate equality
    @test isapprox(s1, s2)
    @test isapprox(s1, s3; atol=0.02)
    @test !isapprox(s1, s3; atol=0.005)
end

@testset "convenience getindex methods" begin
    g = path_graph(2)
    vf1 = Lib.kuramoto_second()
    vf2 = Lib.kuramoto_first()
    ef = Lib.kuramoto_edge()
    nw = Network(g, [vf1, vf2], ef)

    @test nw[VPIndex(1)] === nw[VIndex(1)]
    @test get_default(nw, VPIndex(1, :M)) == get_default(nw, VIndex(1, :M))

    @test nw[VIndex(:)] == [nw[VIndex(1)], nw[VIndex(2)]]
    @test nw[VIndex(:)] !== nw.im.vertexm
    @test nw[EIndex(:)] == [nw[EIndex(1)]]
    @test nw[EIndex(:)] !== nw.im.edgem
    veccopy = nw[VIndex(:)]
    veccopy[1] = nw[VIndex(2)]
    @test veccopy[1] != nw[VIndex(1)]
    set_default!(veccopy[1], :ω, 42)
    @test get_default(nw[VIndex(2)], :ω) == 42

    @test nw[[VIndex(1), VIndex(2)]] == nw[VIndex(:)]
    @test nw[[VIndex(2), VIndex(1)]] == reverse(nw[VIndex(:)])
end

@testset "test PIdx/XIdx constructors" begin
    @test VIndex(1,1) == VIndex(1, StateIdx(1))
    @test VPIndex(1,1) == VPIndex(1, ParamIdx(1))
    @test EIndex(:foo, [1,:bar]) == EIndex(:foo, [StateIdx(1), :bar])
    @test EIndex(:foo, 1:5) == EIndex(:foo, StateIdx(1:5))

    @test SII.getname(EIndex(1, 1)) == :e1₊x1
    @test SII.getname(EPIndex(112, 17)) == :e112₊p17

    @test VIndex(1,:) == VIndex(1, StateIdx(:))
    @test VPIndex(1,:) == VIndex(1, ParamIdx(:))

    @test NetworkDynamics._hascolon(VIndex(1,:))
    @test NetworkDynamics._hascolon(VIndex(:,:foo))
end

@testset "index generation generate_indices" begin
    g = cycle_graph(5)
    v1 = Lib.dqbus_swing_and_load()
    v2 = Lib.dqbus_swing()
    v3 = Lib.dqbus_pq()
    v4 = Lib.dqbus_pq()
    v5 = Lib.dqbus_pq()
    e = Lib.dqline(X=0.1, R=0.01)
    nw = Network(g, [v1, v2, v3, v4, v5], e; dealias=true)

    s = NWState(nw)
    @test_throws "observables are not allowed" s.e[1].obs[""] .= 1

    @test_throws "observables are not allowed" s.e[1].obs .= 1

    # broadcasting should work for non-observables
    s.e[1].p .= 1
    @test values(s.e[1].p) == [1,1,1]

    generate_indices(nw, nothing, "i_r")

    generate_indices(nw, VIndex(:), nothing; return_types=true)
    generate_indices(nw, [VIndex(:)], nothing)
    generate_indices(nw, [VIndex(:), EIndex(:)], nothing)
    generate_indices(nw, [VIndex(:), EIndex(1), EIndex(2)], nothing)

    generate_indices(nw, VIndex(:pq), nothing)
    generate_indices(nw, VIndex("p"), nothing)
    generate_indices(nw, VIndex("load"), nothing)
    generate_indices(nw, VIndex("swing"), nothing)
end

@testset "test deprecated *idxs methods" begin
    @test_throws "cannot be `:`" vidxs(:, :foo)
    @test_throws "cannot be `:`" vidxs(1, :)
    @test vidxs(1, :foo) == [VIndex(1,:foo)]
    @test vidxs(1:2, :foo) == [VIndex(1,:foo), VIndex(2,:foo)]
    @test vidxs(1, [1,2]) == [VIndex(1,1), VIndex(1,2)]
    @test vidxs([1,3], [:foo, 2]) == [VIndex(1,:foo), VIndex(1,2), VIndex(3,:foo), VIndex(3,2)]
    @test epidxs(1, 1) == [EPIndex(1, 1)]
    @test vpidxs(1, 1) == [VPIndex(1, 1)]
    @test eidxs(1, 1) == [EIndex(1, 1)]
end

@testset "NWState guess and apply_formulas keywords" begin
    # Vertex: params r, phi have defaults; states x, y have guesses + init formula
    fv = (du, u, ein, p, t) -> nothing
    v = VertexModel(; f=fv, g=1:2, sym=[:x, :y], psym=[:r => 2.0, :phi => π/4])
    set_guess!(v, :x, 0.5)
    set_guess!(v, :y, 0.5)
    set_initformula!(v, @initformula begin
        :x = :r * cos(:phi)
        :y = :r * sin(:phi)
    end)
    nw = Network(path_graph(2), v, Lib.diffusion_edge())

    @testset "default=false: everything NaN" begin
        s = NWState(nw; default=false)
        @test isnan(s[VIndex(1, :x)])
        @test isnan(s[VIndex(1, :y)])
        @test isnan(s[VPIndex(1, :r)])
    end

    @testset "apply_formulas=false: only raw defaults, no formulas" begin
        s = NWState(nw; apply_formulas=false)
        # params have defaults
        @test s[VIndex(1, :r)] == 2.0
        @test s[VIndex(1, :phi)] == π/4
        # states have no defaults → NaN (no formulas applied)
        @test isnan(s[VIndex(1, :x)])
        @test isnan(s[VIndex(1, :y)])
    end

    @testset "default behavior (apply_formulas=true): defaults + init formulas" begin
        s = NWState(nw)
        # params filled from defaults
        @test s[VPIndex(1, :r)] == 2.0
        @test s[VPIndex(1, :phi)] == π/4
        # states computed via init formula (params are available as inputs)
        @test s[VIndex(1, :x)] ≈ 2.0 * cos(π/4)
        @test s[VIndex(1, :y)] ≈ 2.0 * sin(π/4)
    end

    @testset "guess=true, apply_formulas=false: defaults + guesses, no formulas" begin
        s = NWState(nw; guess=true, apply_formulas=false)
        @test s[VPIndex(1, :r)] == 2.0
        # states filled from guesses (no formula to override)
        @test s[VIndex(1, :x)] == 0.5
        @test s[VIndex(1, :y)] == 0.5
    end

    @testset "guess=true, apply_formulas=true: full hierarchy" begin
        s = NWState(nw; guess=true)
        # init formulas fire first (params available), so formula values win over guesses
        @test s[VIndex(1, :x)] ≈ 2.0 * cos(π/4)
        @test s[VIndex(1, :y)] ≈ 2.0 * sin(π/4)
    end

    @testset "init formula skipped when inputs are NaN" begin
        # vertex where formula inputs have no defaults → formula can't fire
        v2 = VertexModel(; f=fv, g=1:2, sym=[:a, :b], psym=[:p1])
        set_initformula!(v2, @initformula begin
            :b = :a + :p1
        end)
        nw2 = Network(path_graph(2), v2, Lib.diffusion_edge())
        s = NWState(nw2)
        # :a and :p1 are NaN → formula skipped → :b stays NaN
        @test isnan(s[VIndex(1, :a)])
        @test isnan(s[VIndex(1, :b)])
    end

    @testset "defaults take priority over guesses" begin
        v3 = VertexModel(; f=fv, g=1, sym=[:x => 10.0])
        set_guess!(v3, :x, 99.0)
        nw3 = Network(path_graph(2), v3, Lib.diffusion_edge())
        s = NWState(nw3; guess=true)
        @test s[VIndex(1, :x)] == 10.0  # default wins
    end

    @testset "guess formulas fill values from guesses" begin
        # :a has a guess, :b has no guess/default but a guess formula deriving from :a
        v4 = VertexModel(; f=fv, g=1:2, sym=[:a, :b], psym=Symbol[])
        set_guess!(v4, :a, 3.0)
        set_guessformula!(v4, @guessformula begin
            :b = 2 * :a
        end)
        nw4 = Network(path_graph(2), v4, Lib.diffusion_edge())

        # without guess: both NaN (no defaults, no formulas fire)
        s = NWState(nw4)
        @test isnan(s[VIndex(1, :a)])
        @test isnan(s[VIndex(1, :b)])

        # guess=true, apply_formulas=false: only raw guess for :a, :b stays NaN
        s = NWState(nw4; guess=true, apply_formulas=false, verbose=true)
        @test s[VIndex(1, :a)] == 3.0
        @test isnan(s[VIndex(1, :b)])

        # guess=true, apply_formulas=true: guess formula derives :b from :a
        s = NWState(nw4; guess=true)
        @test s[VIndex(1, :a)] == 3.0
        @test s[VIndex(1, :b)] == 6.0
    end

    @testset "init formulas and guess formulas interact correctly" begin
        # :r has default, :x has init formula from :r, :y has guess formula from :x
        v5 = VertexModel(; f=fv, g=1:2, sym=[:x, :y], psym=[:r => 5.0])
        set_initformula!(v5, @initformula begin
            :x = 2 * :r
        end)
        set_guessformula!(v5, @guessformula begin
            :y = :x + 1
        end)
        nw5 = Network(path_graph(2), v5, Lib.diffusion_edge())

        # default: init formula fires (:x = 10), but guess formula doesn't (guess=false)
        s = NWState(nw5; verbose=true)
        @test s[VIndex(1, :x)] == 10.0
        @test isnan(s[VIndex(1, :y)])

        # guess=true: init formula fills :x=10, then guess formula fills :y=11
        s = NWState(nw5; guess=true)
        @test s[VIndex(1, :x)] == 10.0
        @test s[VIndex(1, :y)] == 11.0
    end

    @testset "guess=:states: guesses land on states only" begin
        # :x only a guess, :y from a guess formula reading the parameter guess :k,
        # :k only a guess, :k2 from a guess formula, :r a default
        v6 = VertexModel(; f=fv, g=1:2, sym=[:x, :y], psym=[:k, :k2, :r => 2.0])
        set_guess!(v6, :x, 0.5)
        set_guess!(v6, :k, 3.0)
        set_guessformula!(v6, @guessformula begin
            :y = :k + 1
            :k2 = 2 * :x
        end)
        nw6 = Network(path_graph(2), v6, Lib.diffusion_edge())

        s = NWState(nw6; guess=:states)
        @test s[VIndex(1, :x)] == 0.5
        @test s[VIndex(1, :y)] == 4.0
        @test isnan(s[VIndex(1, :k)])
        @test isnan(s[VIndex(1, :k2)])
        @test s[VIndex(1, :r)] == 2.0

        s = NWState(nw6; guess=true)
        @test s[VIndex(1, :k)] == 3.0
        @test s[VIndex(1, :k2)] == 1.0

        @test_throws ArgumentError NWState(nw6; guess=:all)
        @test_throws ArgumentError NWState(nw6; guess=0)
    end
end

@testset "test equal methods for index types" begin
    @test VIndex(1) != EIndex(1)
    @test VIndex(Any[1,2,3], 1) == VIndex([1,2,3], 1)
    @test typeof(VIndex(Any[1,2,3], 1)) != typeof(VIndex([1,2,3], 1))
    @test ParamIdx(1:2) == ParamIdx([1,2])
    @test VIndex(1, 1:2) == VIndex(1, [1,2])
end

@testset "FrozenNWState" begin
    FrozenNWState = NetworkDynamics.FrozenNWState
    nw, s0 = Lib.powergridlike_network()
    s0 = NWState(nw, uflat(s0), pflat(s0), 0.0)
    s = FrozenNWState(s0)
    @test s.t == s0.t
    @test s.uflat == uflat(s0) && s.uflat !== uflat(s0)
    @test s.pflat == pflat(s0) && s.pflat !== pflat(s0)

    # every way of reading gives the same values as the normal state
    allidxs = vcat(vidxs(nw), eidxs(nw), vpidxs(nw), epidxs(nw))
    @test isequal(s[allidxs], s0[allidxs])
    for idx in allidxs
        @test isequal(s[idx], s0[idx])
    end
    @test isequal(s[(allidxs[1], allidxs[end])], s0[(allidxs[1], allidxs[end])])
    @test isequal(s[vpidxs(nw)], s0[vpidxs(nw)])
    @test isequal(s.e[1, :src_P], s0.e[1, :src_P])
    @test isequal(s.e[:, :src_P], s0.e[:, :src_P])
    @test isequal(s.v[2, :u_mag], s0.v[2, :u_mag])
    @test isequal(s.e[1, :X], s0.e[1, :X])
    @test isequal(s.e.p[1, :X], s0.p.e[1, :X])
    @test isequal(s.p.e[1, :X], s0.p.e[1, :X])
    @test isequal(s.p.e[:, :X], s0.p.e[:, :X])
    @test isequal(s.p[epidxs(nw)[1]], s0.p[epidxs(nw)[1]])
    @test isequal(s.p[EIndex(1, :X)], s0.p[EIndex(1, :X)])
    @test isequal(s.p[vpidxs(nw)], s0.p[vpidxs(nw)])
    @test_throws "read only" s.p.e[1, :X] = 1.0
    obsex = @obsex(EIndex(1, :src_P) + EIndex(2, :src_P))
    @test isequal(s[obsex], s0[obsex])
    @test isequal(s[[obsex, obsex]], s0[[obsex, obsex]])
    # direct indexing with colon and array indices
    for idx in (VIndex(1, :), VIndex(:, 1), VIndex(1:2, 1), EIndex(1, [:R, :X]), VPIndex(1, :), EPIndex(:, 1))
        @test isequal(s[idx], s0[idx])
    end

    # reading does not evaluate the network: its buffers stay untouched
    netout() = NetworkDynamics.PreallocationTools.get_tmp(nw.caches.output, Float64)
    NetworkDynamics.get_buffers(nw, uflat(s0), pflat(s0), 0.0; initbufs=false)
    @test all(isnan, netout())
    s[allidxs]
    s.e[1, :src_P]
    s[obsex]
    @test all(isnan, netout())

    # the snapshot is independent of the state it was made from and of later network calls
    ref = s[allidxs]
    s0.v[1, 1] = s0.v[1, 1] + 1
    s0.p.e[1, :X] = 2 * s0.p.e[1, :X]
    nw(zeros(dim(nw)), uflat(s0), pflat(s0), 1.0)
    @test isequal(s[allidxs], ref)
    @test !isequal(s0[allidxs], ref)

    # read only
    @test_throws "read only" s.v[1, 1] = 1.0
    @test_throws "read only" s[allidxs[1]] = 1.0
    @test_throws "read only" s.e[1, :X] = 1.0
    @test_throws "read only" s.v[1:2, 1] .= 1.0
    @test_throws "read only" s[[EIndex(1, :X)]] .= 1.0
    @test_throws "read only" s[EIndex(1:2, :X)] .= 1.0
    @test_throws "read only" view(s, EIndex(1, :X))
    @test_throws "without parameters" FrozenNWState(NWState(nw, uflat(s0), nothing))

    # the observed function called with buffers stays allocation free
    obsf = SII.observed(nw, eidxs(nw, :, :src_P))
    out = zeros(length(eidxs(nw, :, :src_P)))
    b = @b $obsf($(s.uflat), $(s.pflat), 0.0, $out; buffers=$(s.buffers))
    @test b.allocs == 0
    @test occursin("FrozenNWState", repr(MIME"text/plain"(), s))
    @test occursin("FrozenNWState", repr(MIME"text/plain"(), s.v))

    # a state without time
    snot = FrozenNWState(NWState(nw, uflat(s0), pflat(s0)))
    @test isequal(snot[allidxs], NWState(nw, uflat(s0), pflat(s0))[allidxs])
end
