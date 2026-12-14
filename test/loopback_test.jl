using Test
using NetworkDynamics
using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D
using OrdinaryDiffEqTsit5
using Graphs

# Shared components used by both implementations

@component function NWTerminal(; name, defaults...)
    vars = @variables begin
        v(t), [description="Voltage at node"]
        i(t), [description="Current flowing into node"]
    end
    sys = System(Equation[], t, vars, []; name)
    set_mtk_defaults(sys, defaults)
end

@component function VoltageSource(; name, defaults...)
    @named p = NWTerminal()
    params = @parameters begin
        V = 1.0
    end
    vars = @variables begin
        i(t), [description="produced current by ideal voltage source (observable)"]
    end
    eqs = [
        i ~ -p.i
        p.v ~ V
    ]
    sys = System(eqs, t, vars, params; name, systems=[p])
    set_mtk_defaults(sys, defaults)
end
@named vs = VoltageSource()
vs_vertex = VertexModel(vs, [:p₊i], [:p₊v])

@component function Resistor(; name, defaults...)
    @named src = NWTerminal()
    @named dst = NWTerminal()
    params = @parameters begin
        R = 1
    end
    eqs = [
        dst.i ~ (src.v - dst.v)/R
        src.i ~ -dst.i
    ]
    sys = System(eqs, t, [], params; name, systems=[src, dst])
    set_mtk_defaults(sys, defaults)
end
@named resistor = Resistor()

# Part A: Modeling with Injector Nodes and LoopbackConnection

@component function Capacitor(; name, defaults...)
    @named p = NWTerminal(; v=0)
    params = @parameters begin
        C = 1.0
    end
    eqs = [
        D(p.v) ~ p.i / C
    ]
    sys = System(eqs, t, [], params; name, systems=[p])
    set_mtk_defaults(sys, defaults)
end
@named cap = Capacitor()
hub_vertex = VertexModel(cap, [:p₊i], [:p₊v], name=:hub)

@component function ResistorInjector(; name, defaults...)
    @named p = NWTerminal()
    params = @parameters begin
        R = 100.0
    end
    eqs = [
        p.i ~ p.v/R
    ]
    sys = System(eqs, t, [], params; name, systems=[p])
    set_mtk_defaults(sys, defaults)
end
@named resistor_inj = ResistorInjector()
Rinj_vertex = VertexModel(resistor_inj, [:p₊v], [:p₊i], name=:R_injector, ff_to_constraint=false)

@component function InductorInjector(; name, defaults...)
    @named p = NWTerminal()
    params = @parameters begin
        L = 0.1
    end
    eqs = [
        D(p.i) ~ p.v / L
    ]
    sys = System(eqs, t, [], params; name, systems=[p])
    set_mtk_defaults(sys, defaults)
end
@named inductor_inj = InductorInjector()
Linj_vertex = VertexModel(inductor_inj, [:p₊v], [:p₊i], name=:L_injector, ff_to_constraint=false)

edges1 = [
    LoopbackConnection(potential=[:u], flow=[:i], src=:R_injector, dst=:hub, name=:R_loopback),
    LoopbackConnection(potential=[:u], flow=[:i], src=:L_injector, dst=:hub, name=:L_loopback),
    EdgeModel(resistor, [:src₊v], [:dst₊v], [:src₊i], [:dst₊i]; src=:vs, dst=:hub)
]
vertices1 = [vs_vertex, hub_vertex, Rinj_vertex, Linj_vertex]
nw1 = Network(vertices1, edges1; warn_order=false)

using NetworkDynamics: is_injector, injector_vidxs, cluster_hub, loopback_eidxs, is_loopback,
                       resolvecompidx
@testset "loopback topology queries" begin
    @test injector_vidxs(nw1) == [VIndex(3), VIndex(4)]
    @test [is_injector(nw1, VIndex(n)) for n in (:vs, :hub, :R_injector, :L_injector)] == [false, false, true, true]
    @test cluster_hub(nw1, VIndex(:R_injector)) == VIndex(2)
    @test cluster_hub(nw1, 4) == VIndex(2)
    @test cluster_hub(nw1, VIndex(:hub)) == VIndex(2)
    @test cluster_hub(nw1, VIndex(:vs)) == VIndex(1)
    lbnames = Set(nw1.im.edgem[resolvecompidx(nw1, e)].name for e in loopback_eidxs(nw1))
    @test lbnames == Set([:R_loopback, :L_loopback])
    @test is_loopback(nw1, EIndex(:R_loopback))
    @test !is_loopback(nw1, EIndex(:vs => :hub))
end

s0_1 = NWState(nw1)
s0_1.v[:hub, :p₊v] = 0.0
s0_1.v[:L_injector, :p₊i] = 0.0

prob1 = ODEProblem(nw1, s0_1, (0.0, 10.0))
Main.test_execution_styles(prob1) # testing all ex styles #src
sol1 = solve(prob1, Tsit5(), saveat=0.1)
@test SciMLBase.successful_retcode(sol1)

# Part B: Modeling with a Single VertexModel

@component function CRLModel(; name, defaults...)
    @named cap = Capacitor()
    @named resistor = ResistorInjector()
    @named inductor = InductorInjector()
    vars = @variables begin
        v(t), [description="Voltage at node"]
        i(t)=0, [description="Current flowing into node"]
    end
    eqs = [
        0 ~ resistor.p.i + inductor.p.i + cap.p.i - i
        v ~ cap.p.v
        v ~ resistor.p.v
        v ~ inductor.p.v
    ]
    sys = System(eqs, t, vars, []; name, systems=[cap, resistor, inductor])
    set_mtk_defaults(sys, defaults)
end
@named crl_model = CRLModel()
crl_vertex = VertexModel(crl_model, [:i], [:v], name=:CRL_vertex)

edges2 = [
    EdgeModel(resistor, [:src₊v], [:dst₊v], [:src₊i], [:dst₊i]; src=:vs, dst=:CRL_vertex)
]
vertices2 = [vs_vertex, crl_vertex]
nw2 = Network(vertices2, edges2; warn_order=false)

s0_2 = NWState(nw2)
s0_2[VIndex(:CRL_vertex, :cap₊p₊v)] = 0.0
s0_2[VIndex(:CRL_vertex, :inductor₊p₊i)] = 0.0

prob2 = ODEProblem(nw2, s0_2, (0.0, 10.0))
Main.test_execution_styles(prob2) # testing all ex styles #src
sol2 = solve(prob2, Tsit5(), saveat=0.1)
@test SciMLBase.successful_retcode(sol2)

@test sol1[VIndex(2,:p₊v)] ≈ sol2[VIndex(2, :cap₊p₊v)] atol=1e-5
@test sol1[VIndex(4,:p₊i)] ≈ sol2[VIndex(2, :inductor₊p₊i)] atol=1e-5

# Injector with states AND feed forward: its f has to run as well
let
    hubf(du, u, i, p, t) = (du[1] = i[1] - u[1]; nothing)
    hub = VertexModel(f=hubf, g=1, sym=[:v], insym=[:i], name=:hub)
    injf(du, u, v, p, t) = (du[1] = 1 - u[1]; nothing)
    injg(y, u, v, p, t) = (y[1] = u[1] + 0.1*v[1]; nothing)
    inj = VertexModel(f=injf, g=injg, sym=[:x], insym=[:v], outsym=[:i], name=:inj)
    @test NetworkDynamics.hasff(inj)

    g = SimpleDiGraph(2); add_edge!(g, 2, 1)
    lb = LoopbackConnection(; potential=[:v], flow=[:i], src=:inj, dst=:hub)
    nw = Network(g, [hub, inj], [lb])

    s0 = NWState(nw)
    s0.v[:hub, :v] = 0.5
    s0.v[:inj, :x] = 0.2
    du = zeros(dim(nw))
    nw(du, uflat(s0), pflat(s0), 0.0)
    # the loopback flips the sign of the injected current
    @test du == [-(0.2 + 0.1*0.5) - 0.5, 1 - 0.2]

    prob = ODEProblem(nw, s0, (0.0, 10.0))
    Main.test_execution_styles(prob) # testing all ex styles #src
    sol = solve(prob, Tsit5())
    @test sol[VIndex(:inj, :x)][end] ≈ 1 - 0.8*exp(-10) rtol=1e-4
end
