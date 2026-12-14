using NetworkDynamics
using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as Dt
using SciMLBase
using ForwardDiff
using DynamicQuantities: @u_str, @us_str

@__MODULE__()==Main ? includet(joinpath(pkgdir(NetworkDynamics), "test", "ComponentLibrary.jl")) : (const Lib = Main.Lib)

@testset "test utils" begin
    @testset "subscript" begin
        using NetworkDynamics: subscript
        @test subscript(10) == "₁₀"
        @test subscript(5) == "₅"
    end

    @testset "style symbol array" begin
        using NetworkDynamics: stylesymbolarray
        syms = [:a, :b, :c]
        defaults = [1, 2, nothing]
        stylesymbolarray(syms, defaults, Dict(1 => :red, 2 => :orange))
        stylesymbolarray(syms, defaults, Dict(1 => :red, 2 => :red))
        NetworkDynamics.ND_FACES
    end

    @testset "Test Component Library" begin
        using NetworkDynamics: compg
        a = Lib.diffusion_edge()
        b = Lib.diffusion_edge()
        @test compg(a) == compg(b)
        a = Lib.diffusion_edge_closure()
        b = Lib.diffusion_edge_closure()
        @test compg(a) != compg(b)

        fid = Lib.diffusion_edge_fid()
        ode = Lib.diffusion_odeedge()

        odevert = Lib.diffusion_vertex()

        kura_edge   = Lib.kuramoto_edge()
        kura_second = Lib.kuramoto_second()
    end

    @testset "find_identical" begin
        using NetworkDynamics: _find_identical_components

        v1 = Lib.kuramoto_second()
        @test _find_identical_components([v1 for _ in 1:10]) == [collect(1:10)]
        v2 = Lib.diffusion_vertex()
        v3 = Lib.kuramoto_first()

        # v2 and v3 are equal when it comes to the function!!
        vs = [v1,v2,v3,v2,v2,v1,v1,v3]

        @test _find_identical_components(vs) == [[1,6,7],[2,4,5],[3,8]]

        es = [Lib.diffusion_edge(),
              Lib.diffusion_edge_closure(),
              Lib.diffusion_edge_closure(),
              Lib.diffusion_edge_fid()]
        @test _find_identical_components(es) == [[1], [2], [3], [4]]
    end

    @testset "algin strings" begin
        using NetworkDynamics: align_strings

        align_strings(["1 &=> 2", ":foobar &=> 8"])

        align_strings(["1 &=> 2 & k->4",
                       ":foobar &=> 8"])

        align_strings(["1 &=> 2 & k &-> 4",
                       ":foobar &=> 8 & :a &-> 4"])

        align_strings([":a &=> 2 & k &-> 4",
                       ":foobar &=> 8 & :a &-> 4"])

        align_strings(["row &with\n&line break", "second &row"])
    end

    @testset "unique_mappings" begin
         using NetworkDynamics: unique_mappings
         a = [1,2,3]
         b = [1,2,3]
         @test unique_mappings(a, b) == Dict(1=>1, 2=>2, 3=>3)
         a = [:a, :b, :c]
         b = [1,2,3]
         @test unique_mappings(a, b) == Dict(:a=>1, :b=>2, :c=>3)
         a = [:a, :b, :c]
         b = [1,1,3]
         @test unique_mappings(a, b) == Dict(:a=>1, :b=>1, :c=>3)
         a = [:a, :a, :c]
         b = [1,1,3]
         @test unique_mappings(a, b) == Dict(:c=>3)
         a = [:a, :a, :c]
         b = [1,1,-3]
         @test unique_mappings(abs, a, b) == Dict(:c=>3)
    end

    @testset "flatrange to compbine ranges" begin
        using NetworkDynamics: flatrange
        r1 = 1:10
        r2 = 11:12
        @test flatrange((src=r1,dst=r2)) == 1:12
        @test flatrange(r1) == r1
        r3 = 12:13
        @test_throws AssertionError flatrange((src=r1,dst=r3))
    end

    @testset "significant digits print" begin
        using NetworkDynamics: str_significant
        @test str_significant(0.0; sigdigits=3) == "0"
        @test str_significant(1.23456789; sigdigits=3) == "1.23"
        @test str_significant(9.81; sigdigits=3) == "9.81"
        @test str_significant(9.81; sigdigits=2) == "9.8"
        @test str_significant(1002.1; sigdigits=3) == "1e3"
        @test str_significant(0.00000122; sigdigits=3) == "1.22e-6"
        @test str_significant(-123.294191; sigdigits=5) == "-123.29"
    end

    @testset "cachetype" begin
        using NetworkDynamics: cachetype

        # basic single-arg cases
        @test cachetype(1.0) == Float64
        @test cachetype(1f0) == Float32
        @test cachetype([1.0, 2.0]) == Float64
        @test cachetype(nothing) == Nothing
        @test cachetype(SciMLBase.NullParameters()) == Nothing

        # multi-arg promotion
        @test cachetype([1.0], [1f0]) == Float64
        @test cachetype(nothing, [1.0]) == Float64
        @test cachetype(SciMLBase.NullParameters(), [1.0]) == Float64
        @test cachetype([1.0], SciMLBase.NullParameters()) == Float64
        @test cachetype(nothing, SciMLBase.NullParameters(), [1f0]) == Float32

        # ForwardDiff dual numbers - single and array
        d = ForwardDiff.Dual(1.0, 1.0)
        @test cachetype(d) == typeof(d)
        @test cachetype([d, d]) == typeof(d)
        @test cachetype(SciMLBase.NullParameters(), d) == typeof(d)
        @test cachetype(SciMLBase.NullParameters(), [d]) == typeof(d)
        @test cachetype(nothing, [d]) == typeof(d)
        @test cachetype(SciMLBase.NullParameters(), nothing, [d]) == typeof(d)
    end

    @testset "batch stride" begin
        using NetworkDynamics: BatchStride, _fullstride, _fullrange, _range
        using Static

        b1 = BatchStride(2, 3)
        b2 = BatchStride(2, (3, 1))

        @test _fullstride(b1) == 3
        @test _fullstride(b2) == 4
        Test.@inferred _fullstride(b1)
        Test.@inferred _fullstride(b2)

        @test _fullrange(b1, 2) == 2:(2*3+2-1)
        @test _fullrange(b2, 2) == 2:(2*(3+1)+2-1)

        @test _range(b1, 1) == 2:4
        @test _range(b1, 2) == 5:7
        @test _range(b2, 1, 1) == 2:4
        @test _range(b2, 1, 2) == 5:5
        @test _range(b2, 2, 1) == 6:8
        @test _range(b2, 2, 2) == 9:9

        # named batch stride
        bn = BatchStride(2, (;src=3, dst=1))
        @test _fullstride(bn) == 4
        Test.@inferred _fullstride(bn)
        @test _fullrange(bn, 2) == 2:(2*(3+1)+2-1)
        @test _range(bn, 1, 1) == 2:4
        @test _range(bn, 1, 2) == 5:5
        @test _range(bn, 2, 1) == 6:8
        @test _range(bn, 2, 2) == 9:9
    end

    @testset "set_mtk_defaults: symbolic values become parameter bindings" begin
        # A symbolic value must be routed to the system's `bindings` rather than its
        # initial conditions, mirroring `@parameters K = K_e`. Otherwise a parameter with
        # a symbolic value survives compilation instead of being demoted to an observable.
        @component function _bind_inner(; name, defaults...)
            @parameters K T
            @variables begin
                u(t)
                y(t)
                x(t), [guess=0]
            end
            sys = System([T*Dt(x) ~ K*u - x, y ~ x], t; name)
            sys = set_mtk_defaults(sys, defaults)
        end
        @component function _bind_outer(; name, bind::Bool)
            pars = @parameters K_e = 2.0
            vars = @variables u(t) y(t)
            # `K` is bound to the parent's parameter, `T` gets a plain numeric default
            @named inner = _bind_inner(; K = bind ? K_e : 3.0, T = 0.5)
            System([inner.u ~ u, y ~ inner.y], t, vars, pars; name, systems=[inner])
        end

        @named out = _bind_outer(; bind=true)
        vm = VertexModel(out, [:u], [:y]; verbose=false)
        # the bound parameter is demoted to an observable, the free one survives
        @test :K_e ∈ psym(vm)
        @test :inner₊K ∈ obssym(vm)
        @test :inner₊K ∉ psym(vm)
        # a numeric value still lands as an ordinary default on a real parameter
        @test :inner₊T ∈ psym(vm)
        @test get_default(vm, :inner₊T) == 0.5

        # purely numeric values must not create any bindings
        @named plain = _bind_outer(; bind=false)
        vmp = VertexModel(plain, [:u], [:y]; verbose=false)
        @test :inner₊K ∈ psym(vmp)
        @test get_default(vmp, :inner₊K) == 3.0
    end

    @testset "set_mtk_defaults does not mutate the system it is given" begin
        # `get_initial_conditions` hands back the live dict, so the numeric path is the one
        # that can leak: both paths must leave `sys` as it was and carry the change out on
        # the returned system
        @variables x(t)
        @parameters K T
        sys = System([Dt(x) ~ -K*x + T], t, [x], [K, T]; name=:nomut)

        numeric = NetworkDynamics.set_mtk_defaults(sys, (; K = 2.0))
        # values come back wrapped, so unwrap before comparing (`==` would stay symbolic)
        @test unwrap_const(ModelingToolkitBase.get_initial_conditions(numeric)[K]) == 2.0
        @test isempty(ModelingToolkitBase.get_initial_conditions(sys))

        symbolic = NetworkDynamics.set_mtk_defaults(sys, (; K = T))
        @test isempty(ModelingToolkitBase.get_initial_conditions(sys))
        @test isempty(ModelingToolkitBase.get_bindings(sys))
        @test !isempty(ModelingToolkitBase.get_bindings(symbolic))
    end

    @testset "Test set_mtk_defaults" begin
        @component function inner(; name, defaults...)
            @parameters a
            @variables begin
                x(t)
                y(t)
            end
            eqs = [
                Dt(x) ~ -a*x + y
                Dt(y) ~ -y + x
            ]
            sys = System(eqs, t; name)
            sys = set_mtk_defaults(sys, defaults)
        end
        @component function outer(; name, defaults...)
            @variables z(t)
            systems = @named begin
                in = inner()
            end
            eqs = [
                z ~ in.x
                in.y ~ 0
            ]
            sys = System(eqs, t; name, systems)
            sys = set_mtk_defaults(sys, defaults)
        end

        function _defaults(sys)
            defs = ModelingToolkitBase.initial_conditions(sys)
            Dict(ModelingToolkitBase.getname(k)=>unwrap_const(v) for (k,v) in defs)
        end

        @named in = inner()
        @test isempty(_defaults(in))
        @named in = inner(; x=2)
        @test _defaults(in)[:x] == 2
        @named out = outer()
        @test isempty(_defaults(out))
        @named out = outer(; in₊x=3)
        @test _defaults(out)[:in₊x] == 3
        @named out = outer(; in₊a=5, in₊x=4, z=10)
        @test _defaults(out)[:in₊a] == 5
        @test _defaults(out)[:in₊x] == 4
        @test _defaults(out)[:z] == 10
    end

    @testset "set_mtk_defaults converts quantities to the declared unit" begin
        @variables x(t) [unit=u"km"] y(t) [unit=u"m"] z(t)
        @parameters P [unit=us"MW"]
        sys = System([Dt(x) ~ 0, Dt(y) ~ 0, Dt(z) ~ 0], t, [x, y, z], [P]; name=:units)

        function _default(sys, sym)
            unwrap_const(ModelingToolkitBase.get_initial_conditions(sys)[sym])
        end
        @test _default(set_mtk_defaults(sys, (; x = 5u"km")), x) ≈ 5
        @test _default(set_mtk_defaults(sys, (; x = 3u"m")), x) ≈ 0.003
        @test _default(set_mtk_defaults(sys, (; y = 2u"km")), y) ≈ 2000
        @test _default(set_mtk_defaults(sys, (; P = 2u"kW")), P) ≈ 0.002
        @test _default(set_mtk_defaults(sys, (; P = 2us"kW")), P) ≈ 0.002
        @test_throws "cannot be converted" set_mtk_defaults(sys, (; x = 1u"s"))
        @test_throws "declares no unit" set_mtk_defaults(sys, (; z = 1u"m"))
    end
end
