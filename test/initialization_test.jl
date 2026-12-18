using NetworkDynamics, Graphs
using SteadyStateDiffEq, OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqNonlinearSolve
using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as Dt
using SymbolicIndexingInterface: SymbolicIndexingInterface as SII
using Chairmarks
using NonlinearSolve
using SciMLLogging
using NetworkDynamics: SubtaskError

@__MODULE__()==Main ? includet(joinpath(pkgdir(NetworkDynamics), "test", "ComponentLibrary.jl")) : (const Lib = Main.Lib)

@testset "test find_fixpoint" begin
    function swing_equation!(dv, v, esum, (M, P, D), t)
        dv[1] = v[2]
        dv[2] = 1/M *(P - D * v[2] + esum[1])
        nothing
    end
    swing_vertex = VertexModel(f=swing_equation!, g=1, sym=[:θ, :ω], psym=[:M=>1, :P, :D=>0.1])

    function powerflow!(e, v_s, v_d, (K,), t)
        e[1] = K * sin(v_s[1] - v_d[1])
    end
    powerflow_edge = EdgeModel(g=AntiSymmetric(powerflow!); outdim=1, psym=[:K=>6])
    g = watts_strogatz(4, 2, 0.0)

    nd = Network(g, swing_vertex, powerflow_edge)
    p = NWParameter(nd)
    p.v[1:4, :P] = [1, -1, 1, -1]

    s0 = find_fixpoint(nd, p)
    @test pflat(s0) == pflat(p)

    s1 = find_fixpoint(nd, p; alg=DynamicSS(Rodas5P()))
    @test isapprox(diff(s0.v[1:nv(g),:θ]), diff(s1.v[1:nv(g),:θ]); atol=1e-8)

    # tolerances reach the solver: a loose one stops it well short of the default
    s2 = find_fixpoint(nd, p; abstol=1e-2, reltol=1e-2)
    resid(s) = (du = zeros(length(uflat(s))); nd(du, uflat(s), pflat(s), NaN); maximum(abs, du))
    @test resid(s2) > resid(s0)
end

@component function InitSwing(; name, defaults...)
    vars = @variables begin
        u_r(t)=1, [description="bus d-voltage", output=true]
        u_i(t)=0.1, [description="bus q-voltage", output=true]
        i_r(t)=1, [description="bus d-current (flowing into bus)", input=true]
        i_i(t)=0.1, [description="bus d-current (flowing into bus)", input=true]
        ω(t), [guess=0.0, description="Rotor frequency"]
        θ(t), [guess=0.0, bounds=(-π, π), description="Rotor angle"]
        Pel(t), [guess=1, description="Electrical Power injected into the grid"]
    end
    params = @parameters begin
        M=0.005, [description="Inertia"]
        D=0.1, [description="Damping"]
        V, [description="Voltage magnitude", guess=1, bounds=(0,Inf)]
        ω_ref=0, [description="Reference frequency"]
        Pm, [guess=0.1,description="Mechanical Power"]
        aux, [description="Auxiliary, unused parameter"]
    end
    eqs = [
        Dt(θ) ~ ω - ω_ref
        Dt(ω) ~ 1/M * (Pm - D*ω - Pel)
        Pel ~ u_r*i_r + u_i*i_i
        u_r ~ V*cos(θ)
        u_i ~ V*sin(θ)
    ]
    sys = System(eqs, t, vars, params; name)
    set_mtk_defaults(sys, defaults)
end

@testset "test component initialization" begin
    sys = InitSwing(name=:swing)
    vf = VertexModel(sys, [:i_r, :i_i], [:u_r, :u_i])

    @test vf.symmetadata[:u_r][:default] == 1
    @test vf.symmetadata[:u_i][:default] == 0.1
    @test vf.symmetadata[:Pm][:guess] == 0.1
    @test vf.symmetadata[:θ][:bounds] == (-π, π)
    @test vf.symmetadata[:i_r][:default] == 1
    @test vf.symmetadata[:i_i][:default] == 0.1
    @test filter(p->NetworkDynamics.is_unused(vf, p), psym(vf)) == [:aux]
    @test NetworkDynamics.has_default_or_init(vf, :aux) == false

    NetworkDynamics.initialize_component!(vf; verbose=true)
    @test NetworkDynamics.init_residual(vf) < 1e-8

    @test_throws ComponentInitError NetworkDynamics.initialize_component!(vf, tol=0.0; verbose=true)
    # the failed init leaves no init values behind
    @test isempty(get_inits_dict(vf))
    NetworkDynamics.initialize_component!(vf; verbose=false)

    # make empty problem (no free vars)
    vf_comp = copy(vf)
    set_default!(vf_comp, :Pm, get_init(vf_comp, :Pm))
    set_default!(vf_comp, :θ, get_init(vf_comp, :θ))
    set_default!(vf_comp, :ω, get_init(vf_comp, :ω))
    set_default!(vf_comp, :V, get_init(vf_comp, :V))

    NetworkDynamics.initialize_component!(vf_comp; verbose=true)
    dump_initial_state(vf)
    dump_initial_state(vf_comp)

    # check with wrong default/ on observed
    vf_def = copy(vf)
    set_default!(vf_def, :Pel, -100)
    set_bounds!(vf_def, :Pel, (-Inf, 0))

    buf = IOBuffer()
    NetworkDynamics.initialize_component!(vf_def; verbose=false, io=buf)
    out = String(take!(buf))
    @test contains(out, r"has broken bounds")
    @test contains(out, r"has observables that differ")

    vf_conflict = copy(vf)
    defaults = NetworkDynamics.get_defaults_dict(vf_conflict)
    # Modify the defaults dictionary to create conflicting values
    defaults[:u_r] = 0.0
    defaults[:u_i] = 1.0

    # Test that the metadata synchronization works with conflicting defaults
    NetworkDynamics.initialize_component!(vf_conflict;
        defaults=defaults,
        verbose=true)

    # Verify the metadata was updated and values were applied correctly
    @test get_default(vf_conflict, :u_r) == 0.0
    @test get_default(vf_conflict, :u_i) == 1.0
    @test get_init(vf_conflict, :V)  ≈ 1
    @test get_init(vf_conflict, :θ) % 2pi ≈ pi/2

    # change metadtaa by providing custom input
    vf_sync = copy(vf)
    custom_defaults = NetworkDynamics.get_defaults_dict(vf_sync)
    custom_guesses = NetworkDynamics.get_guesses_dict(vf_sync)
    custom_bounds = NetworkDynamics.get_bounds_dict(vf_sync)

    delete!(custom_defaults, :u_r) # removed
    custom_defaults[:θ] = 0.0      # additional
    custom_defaults[:u_i] = 0.0      # changed

    delete!(custom_guesses, :θ)    # removed
    custom_guesses[:u_r] = 0.1     # additional
    custom_guesses[:ω] = 1.1       # changed

    delete!(custom_bounds, :θ)       # removed
    custom_bounds[:u_r] = (0.0, 1.1) # additional

    # Initialize with custom metadata
    NetworkDynamics.initialize_component!(vf_sync;
        defaults=custom_defaults,
        guesses=custom_guesses,
        bounds=custom_bounds,
        verbose=true
    )

    # Direct comparison to verify metadata synchronization
    @test NetworkDynamics.get_defaults_dict(vf_sync) == custom_defaults
    @test NetworkDynamics.get_guesses_dict(vf_sync) == custom_guesses
    @test NetworkDynamics.get_bounds_dict(vf_sync) == custom_bounds
end

@component function SauerPaiMachine(; name, defaults...)
    params = @parameters begin
        R_s=0, [description="stator resistance"]
        X_d=2.0, [description="d-axis synchronous reactance"]
        X_q=2.0, [description="q-axis synchronous reactance"]
        X′_d=0.3, [description="d-axis transient reactance"]
        X′_q=0.3, [description="q-axis transient reactance"]
        X″_d=0.2, [description="d-axis subtransient reactance"]
        X″_q=0.2, [description="q-axis subtransient reactance"]
        X_ls=0.172, [description="stator leakage reactance"]
        T′_d0=6.66667, [description="d-axis transient time constant"]
        T″_d0=0.075, [description="d-axis subtransient time constant"]
        T′_q0=6.66667, [description="q-axis transient time constant"]
        T″_q0=0.075, [description="q-axis subtransient time constant"]
        H=1.3, [description="inertia constant"]
        D=0, [description="direct shaft damping"]
        # System and machine base
        S_b=100, [description="System power basis in MVA"]
        V_b=110, [description="System voltage basis in kV"]
        ω_b=2*pi*50, [description="System base frequency in rad/s"]
        Sn=200, [description="Machine power rating in MVA"]
        Vn=120, [description="Machine voltage rating in kV"]
        # input/parameter switches
        vf, [guess=1, bounds=(0,Inf), description="field voltage"]
        τ_m, [guess=1, bounds=(0, Inf), description="mechanical torque"]
    end
    vars = @variables begin
        # inputs
        u_r(t)=1, [description="bus d-voltage", output=true]
        u_i(t)=0, [description="bus q-voltage", output=true]
        i_r(t)=-0.5, [description="bus d-current (flowing into bus)", input=true]
        i_i(t)=0, [description="bus d-current (flowing into bus)", input=true]
        ψ_d(t), [description="d-axis flux linkage"]
        ψ_q(t), [description="q-axis flux linkage"]
        ψ″_d(t), [guess=-1, description="flux linkage assosciated with X″_d"]
        ψ″_q(t), [guess=0, description="flux linkage assosciated with X″_q"]
        I_d(t), [guess=0, description="d-axis current"]
        I_q(t), [guess=0, description="q-axis current"]
        V_d(t), [guess=0, description="d-axis voltage"]
        V_q(t), [guess=1, description="q-axis voltage"]
        E′_d(t), [guess=0, description="transient voltage behind transient reactance in d-axis"]
        E′_q(t), [guess=-1, description="transient voltage behind transient reactance in q-axis"]
        δ(t), [guess=0, description="rotor angle"]
        ω(t), [guess=1, description="rotor speed"]
        τ_e(t), [bounds=(0, Inf), description="electrical torque"]
        i_mag(t), [description="terminal current magnitude"]
        i_arg(t), [description="terminal current angle"]
    end
    γ_d1 = (X″_d - X_ls)/(X′_d - X_ls)
    γ_q1 = (X″_q - X_ls)/(X′_q - X_ls)
    γ_d2 = (X′_d-X″_d)/(X′_d-X_ls)^2 # ~ (1 - γ_d1)/(X′_d - X_ls)
    γ_q2 = (X′_q-X″_q)/(X′_q-X_ls)^2 # ~ (1 - γ_q1)/(X′_q - X_ls)
    T_to_loc(α)  = [ sin(α) -cos(α);
                     cos(α)  sin(α)]
    T_to_glob(α) = [ sin(α)  cos(α);
                    -cos(α)  sin(α)]
    eqs = [
        [u_r, u_i] .~ T_to_glob(δ)*[V_d, V_q] * (Vn/V_b)
        [I_d, I_q] .~ -T_to_loc(δ)*[i_r, i_i] * ((S_b/V_b)/(Sn/Vn))

        τ_e ~ ψ_d*I_q - ψ_q*I_d
        Dt(δ) ~ ω_b*(ω - 1)
        2*H * Dt(ω) ~ τ_m  - τ_e - D*(ω - 1)
        V_d ~ -R_s*I_d - ω * ψ_q
        V_q ~ -R_s*I_q + ω * ψ_d

        T′_d0 * Dt(E′_q) ~ -E′_q - (X_d - X′_d)*(I_d - γ_d2*ψ″_d - (1-γ_d1)*I_d + γ_d2*E′_q) + vf
        T′_q0 * Dt(E′_d) ~ -E′_d + (X_q - X′_q)*(I_q - γ_q2*ψ″_q - (1-γ_q1)*I_q - γ_q2*E′_d)
        T″_d0 * Dt(ψ″_d) ~ -ψ″_d + E′_q - (X′_d - X_ls)*I_d
        T″_q0 * Dt(ψ″_q) ~ -ψ″_q - E′_d - (X′_q - X_ls)*I_q

        ψ_d ~ -X″_d*I_d + γ_d1*E′_q + (1-γ_d1)*ψ″_d
        ψ_q ~ -X″_q*I_q - γ_q1*E′_d + (1-γ_q1)*ψ″_q
        i_mag ~ i_r^2 + i_i^2
        i_arg ~ atan(i_i, i_r)
    ]
    sys = System(eqs, t, vars, params; name)
    set_mtk_defaults(sys, defaults)
end

@testset "test component initialization with bounds" begin
    sys = SauerPaiMachine(name=:swing)
    vf = VertexModel(sys, [:i_r, :i_i], [:u_r, :u_i]; verbose=false)

    @test get_initial_state(vf, sym(vf)) == [nothing, nothing, nothing, nothing, nothing, nothing, 1.0, 0.0]
    @test get_initial_state(vf, insym(vf)) == [-0.5, 0.0]
    @test get_initial_state(vf, outsym(vf)) == [1.0, 0.0]
    get_initial_state(vf, psym(vf)) # evaluates
    get_initial_state(vf, obssym(vf)) # no error

    NetworkDynamics.initialize_component!(vf; verbose=true)
    @test get_initial_state(vf, :vf) > 1
    @test !any(isnothing, get_initial_state(vf, obssym(vf)))

    # known bad seed which validates the constraint
    set_guess!(vf, :E′_d,  -0.31205)
    set_guess!(vf, :E′_q,   1.3396)
    set_guess!(vf, :δ,      0.4516)
    set_guess!(vf, :ψ″_d,   0.50574)
    set_guess!(vf, :ψ″_q,   1.353)
    set_guess!(vf, :ω,     -1.55)

    buf = IOBuffer()
    NetworkDynamics.initialize_component!(vf; verbose=false, apply_bound_transformation=false, io=buf)
    out = String(take!(buf))
    @test contains(out, r"has broken bounds")

    @test get_initial_state(vf, :vf) < 1 # does not conserve
    NetworkDynamics.initialize_component!(vf; verbose=true, apply_bound_transformation=true)
    @test get_initial_state(vf, :vf) > 1 # conserves

    # no lets try to force it negative
    set_bounds!(vf, :vf, (-Inf, 0))
    set_guess!(vf, :vf, -1)
    NetworkDynamics.initialize_component!(vf; verbose=true)
    @test get_initial_state(vf, :vf) < 1

    # check performance
    prob, _ = NetworkDynamics.initialization_problem(vf,
        get_defaults_dict(vf), get_guesses_dict(vf), get_bounds_dict(vf);
        apply_bound_transformation=true);
    du = zeros(length(prob.f.resid_prototype));
    b = @b $(prob.f)($du, $(prob.u0), nothing) evals=2
    @test b.allocs == 0
end

@testset "guess sitting exactly on a bound" begin
    # The bound transformation is stationary at zero, so a guess of exactly 0 gives the solver a
    # variable it cannot move at all -- it stays on the bound whatever the residual asks for.
    # Lagrange multipliers of a complementarity formulation are the typical case: `guess=0`,
    # `bounds=(0, Inf)`.
    function multiplier_vertex(; target=0.5, bounds=(0, Inf))
        vm = VertexModel(; f=(dx, x, in, p, t) -> (dx[1] = p[1] - target; nothing),
                           g=1, sym=[:x => 0.0], psym=[:λ], insym=[:i], name=:on_bound)
        set_default!(vm, :i, 0.0)
        set_guess!(vm, :λ, 0.0)
        set_bounds!(vm, :λ, bounds)
        vm
    end

    s = initialize_component(multiplier_vertex(); verbose=false)
    @test s[:λ] ≈ 0.5

    # the offset is only for the transformed variables, and only reported when it happens
    buf = IOBuffer()
    initialize_component(multiplier_vertex(); verbose=true, io=buf)
    @test contains(String(take!(buf)), "sits on the bound")

    vm = multiplier_vertex()
    set_guess!(vm, :λ, 0.1)
    initialize_component(vm; verbose=true, io=buf)
    @test !contains(String(take!(buf)), "sits on the bound")

    # without the transformation the guess is not a stationary point and stays untouched
    initialize_component(multiplier_vertex(); verbose=true, io=buf,
                         apply_bound_transformation=false)
    @test !contains(String(take!(buf)), "sits on the bound")

    # same thing mirrored onto the negative side
    vm = multiplier_vertex(; target=-0.5, bounds=(-Inf, 0))
    @test initialize_component(vm; verbose=false)[:λ] ≈ -0.5
end

@component function StaticPowerLine(; name, defaults...)
    vars = @variables begin
        srcθ(t), [description = "voltage angle at src end", input=true]
        dstθ(t), [description = "voltage angle at dst end", input=true]
        P(t), [description = "flow towards node at dst end", output=true]
        Δθ(t)
    end
    params = @parameters begin
        active = 1, [description = "line active"]
        K = 1.63, [description = "Line conductance"]
        limit = 1, [description = "Line limit"]
    end
    eqs = [
        Δθ ~ srcθ - dstθ
        P ~ active*K*sin(Δθ)
    ]
    sys = System(eqs, t, vars, params; name)
    set_mtk_defaults(sys, defaults)
end

@testset "Test edge initialization" begin
    em = EdgeModel(StaticPowerLine(name=:line_mtk), [:srcθ], [:dstθ], AntiSymmetric([:P]))

    state = initialize_component(em;
        defaults=Dict(:K=>1.63, :active=>1, :srcθ=>0.1, :dstθ=>0),
        guesses=Dict(:P=>0.0, :₋P=>0.0),
        verbose=true)

    @test iszero(sum(get_initial_state(em, state, [:P, :₋P])))
    @test iszero(init_residual(em, state))

    # test init_residual with missing state:
    state_minimal = Dict(
        :P => state[:P],
        :₋P =>state[:₋P],
        :K => state[:K],
        :active => state[:active],
        :dstθ => state[:dstθ],
        :srcθ=> state[:srcθ],
    )
    @test init_residual(em, state_minimal) == 0
    delete!(state_minimal, :P)
    @test_throws ArgumentError init_residual(em, state_minimal)

    state2 = initialize_component(em;
        default_overrides=Dict(:srcθ=>0.0, :dstθ=>0.1),
        guess_overrides=Dict(:P=>0.0, :₋P=>0.0),
        verbose=true)
    @test state2[:P]  == -state[:P]
    @test state2[:₋P] == -state[:₋P]

    em_mut = copy(em)
    initialize_component!(em_mut;
        default_overrides=Dict(:srcθ=>0.0, :dstθ=>0.1),
        guess_overrides=Dict(:P=>0.0, :₋P=>0.0),
        verbose=true)
    @test get_guess(em_mut, :P) == 0.0
    @test get_guess(em_mut, :₋P) == 0.0
    @test get_default(em_mut, :srcθ) == 0.0
    @test get_default(em_mut, :dstθ) == 0.1
    @test NetworkDynamics.writeback_style(em_mut) == :traditional
    @test NetworkDynamics.writeback_style(em) === nothing
end

@testset "snapshot writeback" begin
    using NetworkDynamics: writeback_style, set_writeback_style!, delete_writeback_style!, init_snapshot, delete_init_snapshot!
    em = Lib.line_mtk()
    default_overrides = Dict(:srcθ=>0.2, :dstθ=>0.1, :K=>2.0)
    guess_overrides = Dict(:P=>0.0, :₋P=>0.0)
    bound_overrides = Dict(:P=>(-5.0, 5.0))
    snapshot!(c; kw...) = initialize_component!(c; writeback=:snapshot, verbose=false, kw...)
    isinit(c) = !isnothing(init_snapshot(c))

    # the result is one snapshot entry, the model metadata stays as authored
    s_ref = initialize_component(em; default_overrides, guess_overrides, verbose=false)
    em_snap = copy(em)
    snapshot!(em_snap; default_overrides, guess_overrides, bound_overrides)
    @test em_snap.symmetadata == em.symmetadata
    @test writeback_style(em_snap) == :snapshot
    @test init_snapshot(em_snap) == s_ref
    @test init_snapshot(em) === nothing
    @test get_default(em_snap, :K) == 1.63
    @test get_initial_state(em_snap, :K) == 2.0
    @test NetworkDynamics.get_default_or_init(em_snap, :K) == 2.0
    @test NetworkDynamics.has_default_or_init(em_snap, :P)
    @test all(NetworkDynamics.get_defaults_or_inits_dict(em_snap)[k] == v for (k, v) in s_ref)

    # the same call gives the same result again, and so does a call without keyword
    snapshot!(em_snap; default_overrides, guess_overrides, bound_overrides)
    @test init_snapshot(em_snap) == s_ref
    @test_logs initialize_component!(em_snap; default_overrides, guess_overrides, verbose=false)
    @test init_snapshot(em_snap) == s_ref
    @test em_snap.symmetadata == em.symmetadata
    @test writeback_style(em_snap) == :snapshot

    # a default freed for the run stays the default of the model
    em_free = copy(em)
    snapshot!(em_free; default_overrides=Dict(:srcθ=>0.2, :dstθ=>0.1, :K=>nothing, :P=>0.1),
        guess_overrides=Dict(:K=>1.0, :₋P=>0.0))
    @test get_default(em_free, :K) == 1.63
    @test get_initial_state(em_free, :K) ≈ 0.1/sin(0.1)

    # a failed init leaves the model metadata alone and drops an old snapshot, the style is set anyway
    em_fail = copy(em)
    @test_throws NetworkDynamics.ComponentInitError snapshot!(em_fail; default_overrides)
    @test em_fail.symmetadata == em.symmetadata
    @test writeback_style(em_fail) == :snapshot
    @test !isinit(em_fail)
    # so a retry without keyword is snapshot style again
    @test_logs initialize_component!(em_fail; default_overrides, guess_overrides, verbose=false)
    @test init_snapshot(em_fail) == s_ref
    @test em_fail.symmetadata == em.symmetadata
    em_keep = copy(em_snap)
    @test_throws NetworkDynamics.ComponentInitError snapshot!(em_keep; default_overrides)
    @test !isinit(em_keep)

    # the snapshot goes when the init problem changes, the style stays
    set_default!(em_snap, :K, 2.0) # the snapshot's value
    set_guess!(em_snap, :P, 0.1)
    set_bounds!(em_snap, :P, (-1.0, 1.0))
    @test isinit(em_snap)
    set_default!(em_snap, :K, 3.0)
    @test !isinit(em_snap)
    @test writeback_style(em_snap) == :snapshot
    @test get_initial_state(em_snap, :K) == 3.0
    # without snapshot a free symbol has no value, also not through init
    @test_throws "has neither a value in the init snapshot nor a default" NetworkDynamics.get_default_or_init(em_snap, :P)
    @test !NetworkDynamics.has_default_or_init(em_snap, :P)

    snapshot!(em_snap; default_overrides, guess_overrides)
    delete_default!(em_snap, :limit)
    @test !isinit(em_snap)
    snapshot!(em_snap; default_overrides, guess_overrides)
    add_initformula!(em_snap, @initformula :limit = 2 * :K)
    @test !isinit(em_snap)
    snapshot!(em_snap; default_overrides, guess_overrides)
    @test get_initial_state(em_snap, :limit) == 4.0
    set_initconstraint!(em_snap, @initconstraint :P - 0.1)
    @test !isinit(em_snap)
    set_initconstraint!(em_snap, @initconstraint :P - 2*sin(0.1)) # holds for the overrides
    snapshot!(em_snap; default_overrides, guess_overrides)
    delete_initconstraints!(em_snap)
    @test !isinit(em_snap)
    snapshot!(em_snap; default_overrides, guess_overrides)
    delete_initformulas!(em_snap)
    @test !isinit(em_snap)
    set_default!(em_snap, :limit, 1.0)
    snapshot!(em_snap; default_overrides, guess_overrides)
    strip_defaults!(em_snap)
    @test !isinit(em_snap)

    # default_from acts like an init formula
    em_df = copy(em)
    snapshot!(em_df; default_overrides, guess_overrides)
    set_default_from!(em_df, :K, (:src, :K))
    @test !isinit(em_df)
    snapshot!(em_df; default_overrides, guess_overrides)
    set_default_from!(em_df, :K, (:src, :K)) # same source, same problem
    @test isinit(em_df)
    set_default_from!(em_df, :K, (:dst, :K))
    @test !isinit(em_df)
    snapshot!(em_df; default_overrides, guess_overrides)
    delete_default_from!(em_df, :K)
    @test !isinit(em_df)
    set_default_from!(em_df, :K, (:src, :K))
    snapshot!(em_df; default_overrides, guess_overrides)
    strip_default_from!(em_df)
    @test !isinit(em_df)

    # the init accessors throw on a snapshot style component, also after a wipe
    @test_throws "stores its init result as a snapshot" set_init!(em_snap, :P, 0.1)
    @test_throws ArgumentError get_init(em_snap, :P)
    @test_throws ArgumentError delete_init!(em_snap, :P)
    @test_throws ArgumentError strip_inits!(em_snap)
    @test_throws ArgumentError set_init!(em_snap, r"^P$", 0.1)
    @test_throws ArgumentError get_init(em_snap, r"^P$")
    @test_throws ArgumentError set_metadata!(em_snap, :P, :init, 0.1)
    @test !has_init(em_snap, :P)
    @test isempty(get_inits_dict(em_snap))

    # the style is sticky, an undeclared component takes it from its first init
    em_trad = copy(em)
    initialize_component!(em_trad; default_overrides, guess_overrides, verbose=false)
    @test writeback_style(em_trad) == :traditional
    @test_logs initialize_component!(em_trad; verbose=false)
    @test writeback_style(em_trad) == :traditional
    @test has_init(em_trad, :P)
    # an explicit switch warns in both directions
    @test_logs (:warn, r"switches its style") snapshot!(em_trad)
    @test writeback_style(em_trad) == :snapshot
    @test isinit(em_trad)
    @test isempty(get_inits_dict(em_trad))
    @test_logs (:warn, r"switches its style") initialize_component!(em_trad; writeback=:traditional, verbose=false)
    @test writeback_style(em_trad) == :traditional
    @test !isinit(em_trad)
    @test has_init(em_trad, :P)
    @test_throws ArgumentError initialize_component!(em_trad; writeback=:foo, verbose=false)

    # a switch takes effect before the solve, so it holds even if the solve fails
    failed(f) = try f(); false catch e; e isa NetworkDynamics.ComponentInitError end
    em_sw = copy(em_trad)
    @test @test_logs (:warn, r"switches its style") failed(() -> snapshot!(em_sw; guesses=Dict{Symbol,Float64}()))
    @test writeback_style(em_sw) == :snapshot
    @test isempty(get_inits_dict(em_sw))
    @test !isinit(em_sw)
    @test get_guesses_dict(em_sw) == get_guesses_dict(em_trad)
    em_sw = copy(em)
    snapshot!(em_sw; default_overrides, guess_overrides)
    @test @test_logs (:warn, r"switches its style") failed(() -> initialize_component!(em_sw;
        writeback=:traditional, default_overrides, verbose=false))
    @test writeback_style(em_sw) == :traditional
    @test !isinit(em_sw)

    # a failed traditional init drops the init values of the earlier one
    em_tfail = copy(em_trad)
    @test !isempty(get_inits_dict(em_tfail))
    @test failed(() -> initialize_component!(em_tfail; guesses=Dict{Symbol,Float64}(), verbose=false))
    @test isempty(get_inits_dict(em_tfail))

    # dump_initial_state shows the snapshot, unless the caller passes defaults or inits
    em_dump = copy(em)
    snapshot!(em_dump; default_overrides, guess_overrides)
    @test contains(sprint(io -> dump_initial_state(io, em_dump)), r"K\s+=\s+2\s")
    shown = sprint(io -> dump_initial_state(io, em_dump, get_defaults_dict(em_dump)))
    @test contains(shown, r"K\s+=\s+1.63\s")
    @test contains(shown, r"P\s+=\s+uninitialized")

    # declaring the style up front
    em_decl = copy(em_trad)
    @test_throws ArgumentError set_writeback_style!(em_decl, :foo)
    set_writeback_style!(em_decl, :snapshot)
    @test all(smd -> !haskey(smd, :init), values(em_decl.symmetadata))
    @test_logs initialize_component!(em_decl; verbose=false)
    @test isinit(em_decl)
    set_writeback_style!(em_decl, :traditional)
    @test !isinit(em_decl)
    @test writeback_style(em_decl) == :traditional

    # copy carries snapshot and style, delete_init_snapshot! keeps the style
    em_del = copy(em)
    snapshot!(em_del; default_overrides, guess_overrides)
    em_copy = copy(em_del)
    @test init_snapshot(em_copy) == init_snapshot(em_del)
    @test init_snapshot(em_copy) !== init_snapshot(em_del)
    @test writeback_style(em_copy) == :snapshot
    @test delete_init_snapshot!(em_del)
    @test !delete_init_snapshot!(em_del)
    @test !isinit(em_del)
    @test writeback_style(em_del) == :snapshot
    @test_throws ArgumentError set_init!(em_del, :P, 0.1)
    @test isinit(em_copy)

    # delete_writeback_style! is the way back to an undeclared component
    delete_writeback_style!(em_copy)
    @test writeback_style(em_copy) === nothing
    @test !isinit(em_copy)
    @test em_copy.symmetadata == em.symmetadata
    set_init!(em_copy, :P, 0.1)
    @test get_init(em_copy, :P) == 0.1
    @test_logs initialize_component!(em_copy; writeback=:traditional, default_overrides,
        guess_overrides, verbose=false)
    @test writeback_style(em_copy) == :traditional
    # which also drops the init values of a traditional init
    @test !isempty(get_inits_dict(em_copy))
    delete_writeback_style!(em_copy)
    @test isempty(get_inits_dict(em_copy))
end

@testset "snapshot writeback without MTK" begin
    using NetworkDynamics: writeback_style, init_snapshot, delete_init_snapshot!
    # dx = a - b*x + esum, steady state x = a/b for esum = 0
    function relax!(dx, x, esum, (a, b), t)
        dx[1] = a - b * x[1] + esum[1]
        nothing
    end
    couple!(e, vs, vd, (k,), t) = (e[1] = k * (vs[1] - vd[1]); nothing)
    function build()
        mkv() = VertexModel(; f=relax!, g=1:1, sym=[:x], psym=[:a => 1.0, :b => 2.0],
                            insym=[:esum => 0.0], name=:relax)
        vs = [mkv(), mkv()]
        foreach(v -> set_guess!(v, :x, 0.0), vs)
        e = EdgeModel(; g=AntiSymmetric(couple!), outdim=1, psym=[:k => 0.0], name=:couple)
        Network(path_graph(2), vs, e; dealias=true)
    end

    # after a wipe NWState falls back to the defaults, the init accessors keep throwing
    nw = build()
    v1 = nw[VIndex(1)]
    initialize_component!(v1; writeback=:snapshot, verbose=false)
    @test NWState(nw)[VIndex(1, :x)] == 0.5
    set_default!(v1, :a, 3.0)
    @test_throws ArgumentError set_init!(v1, :x, 0.7)
    @test_throws ArgumentError set_init!(nw, VIndex(1, :x), 0.7)
    @test_throws ArgumentError get_init(nw, VIndex(1, :x))
    @test !has_init(nw, VIndex(1, :x))
    s = NWState(nw)
    @test s[VIndex(1, :a)] == 3.0
    @test s[VIndex(1, :b)] == 2.0
    @test isnan(s[VIndex(1, :x)])

    # a second call without keyword keeps the snapshot style and the defaults
    nw2 = build()
    v = nw2[VIndex(1)]
    initialize_component!(v; writeback=:snapshot, default_overrides=Dict(:a => 5.0), verbose=false)
    @test_logs initialize_component!(v; default_overrides=Dict(:a => 5.0), verbose=false)
    @test get_default(v, :a) == 1.0
    @test writeback_style(v) == :snapshot
    @test get_initial_state(v, :a) == 5.0
    @test NWState(nw2)[VIndex(1, :x)] == 2.5
    # a component without observables dumps without the observed part
    shown = sprint(io -> dump_initial_state(io, v))
    @test contains(shown, r"x\s+=\s+2.5")
    @test !contains(shown, "Observed")
    @test delete_init_snapshot!(nw2, VIndex(1))
    @test isnan(NWState(nw2)[VIndex(1, :x)])

    # alias names resolve into the snapshot; :a is an alias of the state :x, :d of the parameter :p
    f = (du, u, in, p, t) -> (du[1] = -u[1] + p[1] + in[1])
    g = (o, u, in, p, t) -> (o[1] = u[1])
    obsf = (o, u, in, p, t) -> (o[1] = u[1]; o[2] = 2u[1]; o[3] = 2u[1]; o[4] = p[1])
    am = NetworkDynamics.AliasMap(:a => :x, :c => :b, :d => :p)
    vm = VertexModel(; f, g, obsf, sym=[:x], psym=[:p => 1.0], insym=[:i => 0.0], outsym=[:y],
                     obssym=[:a, :b, :c, :d], aliasmap=am)
    set_guess!(vm, :a, 0.0)
    set_guess!(vm, :y, 0.0)
    initialize_component!(vm; writeback=:snapshot, default_overrides=Dict(:d => 3.0), verbose=false)
    @test init_snapshot(vm)[:x] ≈ 3.0
    @test NetworkDynamics.get_default_or_init(vm, :a) ≈ 3.0
    @test NetworkDynamics.get_default_or_init(vm, :d) == 3.0
    @test NetworkDynamics.has_default_or_init(vm, :a)
    @test get_initial_state(vm, :a) ≈ 3.0
    @test get_default(vm, :d) == 1.0
    set_default!(vm, :d, 3.0) # the snapshot's value, found through the alias
    @test !isnothing(init_snapshot(vm))
    set_default!(vm, :d, 2.0)
    @test isnothing(init_snapshot(vm))
end

@testset "Initialization constraint construction" begin
    using NetworkDynamics: @initconstraint, InitConstraint
    ic1 = @initconstraint :x + :y
    ic2 = InitConstraint([:x, :y], 1) do out, u
        out[1] = u[:x] + u[:y]
    end
    out1 = [0.0]
    out2 = [0.0]
    u = rand(2)
    ic1(out1, u)
    ic2(out2, u)
    @test out1 == out2

    ic1 = @initconstraint begin
        :x + :y
        :z^2
    end
    ic2 = InitConstraint([:x, :y, :z], 2) do out, u
        out[1] = u[:x] + u[:y]
        out[2] = u[:z]^2
    end
    out1 = [0.0, 0.0]
    out2 = [0.0, 0.0]
    u = rand(3)
    ic1(out1, u)
    ic2(out2, u)
    @test out1 == out2

    # test with capture of runtime variables
    _zval = 3.0
    ic3 = @initconstraint begin
        :x + :y
        :z^2 - _zval
    end
    @test ic3.sym == [:x, :y, :z]
    out3 = [0.0, 0.0]
    ic3(out3, [1.0, 2.0, 4.0])
    @test out3[1] ≈ 3.0
    @test out3[2] ≈ 4.0^2 - _zval
    @test !occursin("Expr(:escape", repr(ic3))
end

@testset "InitConstraint combining constructor" begin
    using NetworkDynamics: @initconstraint, InitConstraint, dim

    # Test basic combining of two constraints
    c1 = @initconstraint :x + :y
    c2 = @initconstraint :z^2 - 1
    combined = InitConstraint(c1, c2)

    @test dim(combined) == 2
    @test Set(combined.sym) == Set([:x, :y, :z])

    # Test that combined constraint works correctly
    u = [1.0, 2.0, 3.0]  # x=1, y=2, z=3
    res_combined = zeros(2)
    res_individual = zeros(2)

    combined(res_combined, u)
    c1(view(res_individual, 1:1), u[1:2])
    c2(view(res_individual, 2:2), u[3])

    @test res_combined == res_individual
    @test res_combined[1] ≈ 3.0  # x + y = 1 + 2
    @test res_combined[2] ≈ 8.0  # z^2 - 1 = 9 - 1

    # check perfomance
    u_sview = SymbolicView(u, combined.sym)
    b = @b $(combined.f)($res_combined, $u_sview)
    @test b.allocs == 0

    # Test combining constraints with overlapping symbols
    c3 = @initconstraint :x - :y
    c4 = @initconstraint :x^2 + :w
    combined2 = InitConstraint(c3, c4)

    @test dim(combined2) == 2
    @test Set(combined2.sym) == Set([:x, :y, :w])

    # Test combining constraints with different dimensions
    c5 = @initconstraint begin
        :a + :b
        :c - :d
    end
    c6 = @initconstraint :e^2
    combined3 = InitConstraint(c5, c6)

    @test dim(combined3) == 3
    @test Set(combined3.sym) == Set([:a, :b, :c, :d, :e])

    u2 = [1.0, 2.0, 3.0, 4.0, 5.0]  # a=1, b=2, c=3, d=4, e=5
    res = zeros(3)
    combined3(res, u2)
    @test res[1] ≈ 3.0   # a + b = 1 + 2
    @test res[2] ≈ -1.0  # c - d = 3 - 4
    @test res[3] ≈ 25.0  # e^2 = 25

    # Test error case: empty varargs
    @test_throws ArgumentError InitConstraint()

    # Test single constraint (should work)
    single = InitConstraint(c1)
    @test single === c1

    # Test combining multiple constraints
    c7 = @initconstraint :p
    c8 = @initconstraint :q
    c9 = @initconstraint :r
    multi_combined = InitConstraint(c7, c8, c9)

    @test dim(multi_combined) == 3
    @test Set(multi_combined.sym) == Set([:p, :q, :r])
    u = [-1, 2, 5]
    res = zeros(3)
    multi_combined(res, u)
    @test res == u

    # test error on int indices
    c10 = InitConstraint([:z, :x, :y], 1) do out, u
        out[1] = u[1] + 2*u[2] + 3*u[3]  # u[1]=z, u[2]=x, u[3]=y
    end
    c11 = @initconstraint :z
    @test_throws ArgumentError InitConstraint(c10, c11)
end

_recursive_replace(el::Symbol, dict) = haskey(dict, el) ? dict[el] : NaN
_recursive_replace(containter, dict) = map(el -> _recursive_replace(el, dict), containter)
@testset "test input mapping" begin
    using NetworkDynamics: insym_normalized, outsym_normalized
    vm = Lib.swing_mtk()
    c = @initconstraint begin
        :Pdamping # observable
        :P # input
        :θ # output
        :ω # state
        :Pmech # parameter
    end
    dict = Dict(:Pdamping => 1, :P=> 2, :θ => 3, :ω => 4, :Pmech => 5)

    outdata = _recursive_replace(outsym_normalized(vm), dict)
    udata   = _recursive_replace(sym(vm), dict)
    indata  = _recursive_replace(insym_normalized(vm), dict)
    pdata   = _recursive_replace(psym(vm), dict)
    obsdata = _recursive_replace(obssym(vm), dict)

    mapping! = NetworkDynamics.generate_init_input_mapping(vm, c)

    syms = zeros(5)
    mapping!(syms, outdata, udata, indata, pdata, obsdata)
    @test syms == 1:5

    em = Lib.line_mtk()
    c = @initconstraint begin
        :P # output
        :dstθ # input
        :active #param
        :Δθ # obs
    end
    dict = Dict(:P => 1, :dstθ => 2, :active => 3, :Δθ => 4)

    outdata = _recursive_replace(outsym_normalized(em), dict)
    udata   = _recursive_replace(sym(em), dict)
    indata  = _recursive_replace(insym_normalized(em), dict)
    pdata   = _recursive_replace(psym(em), dict)
    obsdata = _recursive_replace(obssym(em), dict)

    mapping! = NetworkDynamics.generate_init_input_mapping(em, c)
    syms = zeros(4)
    mapping!(syms, outdata, udata, indata, pdata, obsdata)
    @test syms == 1:4
end

@component function InitSwingUmag(; name, defaults...)
    vars = @variables begin
        u_r(t), [description="bus d-voltage", output=true, guess=1]
        u_i(t)=1, [description="bus q-voltage", output=true, guess=1]
        i_r(t)=1, [description="bus d-current (flowing into bus)", input=true]
        i_i(t)=0.1, [description="bus d-current (flowing into bus)", input=true]
        u_mag(t), [description="bus voltage magnitude"]
        ω(t), [guess=0.0, description="Rotor frequency"]
        θ(t), [guess=0.0, bounds=(-π, π), description="Rotor angle"]
        Pel(t), [guess=1, description="Electrical Power injected into the grid"]
    end
    params = @parameters begin
        M=0.005, [description="Inertia"]
        D=0.1, [description="Damping"]
        V, [description="Voltage magnitude", guess=1]
        ω_ref=0, [description="Reference frequency"]
        Pm, [guess=0.1,description="Mechanical Power"]
        aux, [description="Auxiliary, unused parameter"]
    end
    eqs = [
        Dt(θ) ~ ω - ω_ref
        Dt(ω) ~ 1/M * (Pm - D*ω - Pel)
        Pel ~ u_r*i_r + u_i*i_i
        u_r ~ V*cos(θ)
        u_i ~ V*sin(θ)
        u_mag ~ sqrt(u_r^2 + u_i^2)
    ]
    sys = System(eqs, t, vars, params; name)
    set_mtk_defaults(sys, defaults)
end

@testset "init with additonal contstraints" begin
    vm = VertexModel(InitSwingUmag(name=:swing), [:i_r, :i_i], [:u_r, :u_i])
    ic = @initconstraint begin
        :u_mag - 1
        :Pel - 0.1
    end
    res1 = initialize_component(vm, additional_initconstraint=ic, verbose=false)
    set_initconstraint!(vm, ic)
    res2 = initialize_component(vm, verbose=false)
    @test res1 == res2

    initialize_component!(vm)
    @test get_initial_state(vm, :u_mag) ≈ 1
    @test get_initial_state(vm, :Pel) ≈ 0.1

    # test if the whole observable stuff is allocation free
    prob, _ = NetworkDynamics.initialization_problem(
        vm, get_defaults_dict(vm), get_guesses_dict(vm), get_bounds_dict(vm),
        get_initconstraints(vm);
        apply_bound_transformation=true);
    du = zeros(length(prob.f.resid_prototype));
    b = @b $(prob.f.f)($du, $(prob.u0), nothing) evals=2
    @test b.allocs == 0

    @test_throws ArgumentError set_initconstraint!(vm, @initconstraint :wrong_symbol)

    em = Lib.line_mtk()
    delete_default!(em, :active)
    set_initconstraint!(em, @initconstraint begin
        :Δθ - 1 # observable
        :srcθ
        :P # force P to zero
    end)
    @time initialize_component!(em, guess_overrides=Dict(:P=>0,:₋P=>0,:srcθ=>π,:dstθ=>-π,:active=>1.0), verbose=false)
    @test get_initial_state(em, :Δθ) ≈ 1
    @test get_initial_state(em, :dstθ) ≈ -1
    @test get_initial_state(em, :P) ≈ 0 atol=1e-10
    @test get_initial_state(em, :active) ≈ 0 atol=1e-10
end

@testset "multistep init of powergrid like network" begin
    # Create a simple network with Kuramoto oscillators
    g = cycle_graph(5) # 5-node cycle graph
    v1s = Lib.dqbus_slack()
    v2s = Lib.dqbus_pv(Pset=1.5, Vset=1.0)
    v3s = Lib.dqbus_pq(Pset=-1.0, Qset=-0.1)
    v4s = Lib.dqbus_pq(Pset=-1.0, Qset=-0.1)
    v5s = Lib.dqbus_pq(Pset=-1.0, Qset=-0.1)
    e = Lib.dqline(X=0.1, R=0.01)

    nws = Network(g, [v1s, v2s, v3s, v4s, v5s], e)
    pf = find_fixpoint(nws)

    v1 = Lib.dqbus_swing_and_load()
    set_initconstraint!(v1, @initconstraint begin
        :load₊Pinj + 1.0
        - :u_r^2 - :u_i^2 + :swing₊V^2
    end)
    # nothing else fixes how the reactive power splits between swing and load
    set_default!(v1, :load₊Qset, 0.0)
    v2 = Lib.dqbus_swing()
    v3 = Lib.dqbus_pq()
    v4 = Lib.dqbus_pq()
    v5 = Lib.dqbus_pq()
    nw = Network(g, [v1, v2, v3, v4, v5], e; dealias=true)

    default_overrides = merge(
        interface_values(pf),
        Dict(eidxs(nw, 1:5, :active) .=> nothing))

    s_nmut = initialize_componentwise(nw; subverbose=true, verbose=true, default_overrides)
    s_mut = initialize_componentwise!(nw; subverbose=true, verbose=true, default_overrides)
    s_parallel = initialize_componentwise(nw; subverbose=true, verbose=true, default_overrides, parallel=true)
    s_meta = NWState(nw)

    for (k, v) in interface_values(pf)
        @test s_nmut[k] ≈ v atol=1e-10
        @test s_parallel[k] ≈ v atol=1e-10
    end
    @test s_meta[VIndex(1, :swing₊V)] ≈ s_meta[VIndex(1, :u_mag)]
    @test s_meta[VIndex(1, :load₊Pset)] ≈ -1.0

    @testset "snapshot writeback" begin
        v1t = Lib.dqbus_swing_and_load()
        set_initconstraint!(v1t, get_initconstraints(v1))
        set_default!(v1t, :load₊Qset, 0.0)
        vs = [v1t, Lib.dqbus_swing(), Lib.dqbus_pq(), Lib.dqbus_pq(), Lib.dqbus_pq()]
        nwt = Network(g, vs, e; dealias=true)
        comps = [nwt.im.vertexm; nwt.im.edgem]
        authored = [(get_defaults_dict(c), get_guesses_dict(c), get_bounds_dict(c)) for c in comps]

        s_snap = initialize_componentwise!(nwt; default_overrides, writeback=:snapshot)
        @test authored == [(get_defaults_dict(c), get_guesses_dict(c), get_bounds_dict(c)) for c in comps]
        @test all(c -> NetworkDynamics.writeback_style(c) == :snapshot, comps)
        @test all(c -> !isnothing(NetworkDynamics.init_snapshot(c)), comps)
        @test uflat(s_snap) ≈ uflat(s_mut) atol=1e-8
        @test pflat(s_snap) ≈ pflat(s_mut) atol=1e-8
        @test uflat(NWState(nwt)) == uflat(s_snap)
        @test pflat(NWState(nwt)) == pflat(s_snap)
        # the removed default is back for the next init
        @test all(has_default(nwt, i) for i in eidxs(nwt, 1:5, :active))
        @test_throws ArgumentError get_init(nwt, VIndex(2, :ω))
        @test_throws ArgumentError set_init!(nwt, EIndex(1, :active), 1.0)

        # without keyword every component keeps its snapshot style
        @test_nowarn initialize_componentwise!(nwt; default_overrides)
        @test uflat(NWState(nwt)) ≈ uflat(s_snap) atol=1e-12
        @test authored == [(get_defaults_dict(c), get_guesses_dict(c), get_bounds_dict(c)) for c in comps]

        # a changed default takes that component out of the snapshot
        set_default!(nwt, VIndex(2, :D), 0.5)
        s_stale = NWState(nwt)
        @test s_stale[VIndex(2, :D)] == 0.5
        @test isnan(s_stale[VIndex(2, :ω)])
        @test s_stale.v[1, :] == s_snap.v[1, :]
    end

    @testset "test passing of subalg and subsolve_kwargs" begin
        @test_throws SciMLBase.NonSolverError initialize_componentwise(nw; subalg=:foo)
        @test_throws SciMLBase.NonSolverError initialize_componentwise(nw; subalg=Dict(VIndex(:swing_and_load) => :foo))
        initialize_componentwise(nw; subsolve_kwargs=(;verbose=Detailed())) # prints solver faield ouput

        # inject high tolerances to make the tol test fail
        @test_throws ComponentInitError initialize_componentwise(nw; verbose=true, subsolve_kwargs=Dict(VIndex(2) => (;reltol=100, abstol=100)))
        @test_throws SubtaskError initialize_componentwise(nw; verbose=true, subsolve_kwargs=Dict(VIndex(2) => (;reltol=100, abstol=100)), parallel=true)
        # initialize_componentwise(nw; subsolve_kwargs=(;verbose=Detailed()))

        # test parallel versions
        @test_throws SciMLBase.NonSolverError initialize_componentwise(nw; subalg=:foo, parallel=false)
        @test_throws SubtaskError initialize_componentwise(nw; subalg=Dict(VIndex(:swing_and_load) => :foo), parallel=true)
    end
end

@testset "InitFormula tests" begin
    @testset "InitFormula construction and basic functionality" begin
        # Test basic macro functionality
        if1 = @initformula begin
            :Vset = sqrt(:u_r^2 + :u_i^2)
        end

        @test if1.outsym == [:Vset]
        @test if1.sym == [:u_r, :u_i]
        @test NetworkDynamics.dim(if1) == 1

        # Test multiple assignments
        if2 = @initformula begin
            :Vset = sqrt(:u_r^2 + :u_i^2)
            :Pset = :u_r * :i_r + :u_i * :i_i
        end

        @test if2.outsym == [:Vset, :Pset]
        @test if2.sym == [:u_r, :u_i, :i_r, :i_i]
        @test NetworkDynamics.dim(if2) == 2

        # Test function call
        out = Dict{Symbol,Float64}()
        u_vals = [1.0, 2.0, 3.0, 4.0]  # values for u_r, u_i, i_r, i_i
        u_view = NetworkDynamics.SymbolicView(u_vals, [:u_r, :u_i, :i_r, :i_i])
        if2(out, u_view)

        @test out[:Vset] ≈ sqrt(1.0^2 + 2.0^2)
        @test out[:Pset] ≈ 1.0 * 3.0 + 2.0 * 4.0

        # test with capture of runtim variables
        _vset = 1.0
        _pset = 2.0
        if3 = @initformula begin
            :Vset = _vset^2
            :Pset = sin(_pset)
        end

        out = Dict{Symbol,Float64}()
        u_view = NetworkDynamics.SymbolicView([], Symbol[])
        if3(out, u_view)
        @test out[:Vset] == _vset^2
        @test out[:Pset] == sin(_pset)
    end

    @testset "InitFormula with complex expressions" begin
        # Test with more complex mathematical expressions
        if_complex = @initformula begin
            :magnitude = sqrt(:x^2 + :y^2)
            :angle = atan(:y, :x)
            :power = :voltage * :current * cos(:phase_diff)
        end

        @test if_complex.outsym == [:magnitude, :angle, :power]
        @test Set(if_complex.sym) == Set([:x, :y, :voltage, :current, :phase_diff])
        @test NetworkDynamics.dim(if_complex) == 3

        # Test evaluation
        out = Dict{Symbol,Float64}()
        vals = [3.0, 4.0, 230.0, 10.0, π/6]  # x, y, voltage, current, phase_diff
        u_view = NetworkDynamics.SymbolicView(vals, [:x, :y, :voltage, :current, :phase_diff])
        if_complex(out, u_view)

        @test out[:magnitude] ≈ 5.0
        @test out[:angle] ≈ atan(4.0, 3.0)
        @test out[:power] ≈ 230.0 * 10.0 * cos(π/6)
    end

    @testset "InitFormula validation" begin
        # Use ComponentLibrary model for testing
        swing_model = Lib.swing_mtk()

        # Test valid formula - overriding existing state symbol
        valid_state_formula = @initformula :θ = :ω + 1
        @test NetworkDynamics.assert_initformula_compat(swing_model, valid_state_formula) == valid_state_formula

        # Test another valid formula - overriding existing parameter
        valid_param_formula = @initformula :Pmech = 2 * :M + :D
        @test NetworkDynamics.assert_initformula_compat(swing_model, valid_param_formula) == valid_param_formula

        # Test invalid input symbols (symbol doesn't exist in component)
        invalid_input = @initformula :θ = :nonexistent_symbol + 1
        @test_throws ArgumentError NetworkDynamics.assert_initformula_compat(swing_model, invalid_input)

        # Test invalid output symbols (symbol doesn't exist in component)
        invalid_output = @initformula :nonexistent_output = :ω + 1
        @test_throws ArgumentError NetworkDynamics.assert_initformula_compat(swing_model, invalid_output)

        # Setting an observable symbol is allowed for InitFormulas: it pins the observable
        # as an init-time dataflow node (GuessFormulas keep rejecting this, see below)
        observable_pin = @initformula :Pdamping = 1.0  # Pdamping is observable
        @test NetworkDynamics.assert_initformula_compat(swing_model, observable_pin) == observable_pin

        # Test multiple valid overrides
        multi_valid = @initformula begin
            :θ =  2     # θ override is valid
            :M = :D + 1     # M override is valid
            :ω =  0.1   # ω override is valid
        end
        @test NetworkDynamics.assert_initformula_compat(swing_model, multi_valid) == multi_valid
    end
end

@testset "GuessFormula tests" begin
    @testset "GuessFormula construction and basic functionality" begin
        # Test basic macro functionality
        gf1 = @guessformula begin
            :Vset = sqrt(:u_r^2 + :u_i^2)
        end

        @test gf1.outsym == [:Vset]
        @test gf1.sym == [:u_r, :u_i]
        @test NetworkDynamics.dim(gf1) == 1

        # Test multiple assignments
        gf2 = @guessformula begin
            :Vset = sqrt(:u_r^2 + :u_i^2)
            :Pset = :u_r * :i_r + :u_i * :i_i
        end

        @test gf2.outsym == [:Vset, :Pset]
        @test gf2.sym == [:u_r, :u_i, :i_r, :i_i]
        @test NetworkDynamics.dim(gf2) == 2

        # Test function call
        out = Dict{Symbol,Float64}()
        u_vals = [1.0, 2.0, 3.0, 4.0]  # values for u_r, u_i, i_r, i_i
        u_view = NetworkDynamics.SymbolicView(u_vals, [:u_r, :u_i, :i_r, :i_i])
        gf2(out, u_view)

        @test out[:Vset] ≈ sqrt(1.0^2 + 2.0^2)
        @test out[:Pset] ≈ 1.0 * 3.0 + 2.0 * 4.0

        # test with capture of runtime variables
        _vset = 1.0
        _pset = 2.0
        gf3 = @guessformula begin
            :Vset = _vset^2
            :Pset = sin(_pset)
        end
        @test gf3.outsym == [:Vset, :Pset]
        @test gf3.sym == Symbol[]
        out = Dict{Symbol,Float64}()
        u_view = NetworkDynamics.SymbolicView([], Symbol[])
        gf3(out, u_view)
        @test out[:Vset] == _vset^2
        @test out[:Pset] == sin(_pset)
        @test !occursin("Expr(:escape", repr(gf3))
    end

    @testset "GuessFormula validation - KEY DIFFERENCE from InitFormula" begin
        # Use ComponentLibrary model for testing
        swing_model = Lib.swing_mtk()

        # Test valid formula - overriding existing state symbol
        valid_state_formula = @guessformula :θ = :ω + 1
        @test NetworkDynamics.assert_guessformula_compat(swing_model, valid_state_formula) == valid_state_formula

        # Test another valid formula - overriding existing parameter
        valid_param_formula = @guessformula :Pmech = 2 * :M + :D
        @test NetworkDynamics.assert_guessformula_compat(swing_model, valid_param_formula) == valid_param_formula

        # Test invalid input symbols (symbol doesn't exist in component)
        invalid_input = @guessformula :θ = :nonexistent_symbol + 1
        @test_throws ArgumentError NetworkDynamics.assert_guessformula_compat(swing_model, invalid_input)

        # Test invalid output symbols (symbol doesn't exist in component)
        invalid_output = @guessformula :nonexistent_output = :ω + 1
        @test_throws ArgumentError NetworkDynamics.assert_guessformula_compat(swing_model, invalid_output)

        # GuessFormulas may read observables: those are expanded to their settable roots at
        # init time, see `canonicalize_valuedict` and test/alias_canonicalization_test.jl
        valid_observable_input = @guessformula :θ = :Pdamping / 10  # Pdamping is observable
        @test NetworkDynamics.assert_guessformula_compat(swing_model, valid_observable_input) == valid_observable_input

        # writing an observable pins it as a hint, valid for GuessFormulas just as for
        # InitFormulas (see test/alias_canonicalization_test.jl)
        observable_pin = @guessformula :Pdamping = 1.0  # Pdamping is observable
        @test NetworkDynamics.assert_guessformula_compat(swing_model, observable_pin) == observable_pin

        # Test multiple valid overrides
        multi_valid = @guessformula begin
            :θ = 2     # θ override is valid
            :M = :D + 1     # M override is valid
            :ω = 0.1   # ω override is valid
        end
        @test NetworkDynamics.assert_guessformula_compat(swing_model, multi_valid) == multi_valid
    end
end

@testset "GuessFormula metadata" begin
    @testset "has_guessformula, set_guessformula!, and get_guessformulas" begin
        swing_model = Lib.swing_mtk()

        # Initially no guess formula
        @test !has_guessformula(swing_model)

        # Set a guess formula
        gf1 = @guessformula :θ = :ω + 1
        set_guessformula!(swing_model, gf1)

        @test has_guessformula(swing_model)
        formulas = get_guessformulas(swing_model)
        @test length(formulas) == 1
        @test formulas[1] === gf1

        # Overwrite with multiple formulas
        gf2 = @guessformula :Pmech = 2 * :M
        gf_tuple = (gf1, gf2)
        set_guessformula!(swing_model, gf_tuple)

        formulas = get_guessformulas(swing_model)
        @test length(formulas) == 2
        @test formulas[1] === gf1
        @test formulas[2] === gf2
    end

    @testset "add_guessformula! - additive behavior and duplicate detection" begin
        swing_model = Lib.swing_mtk()

        gf1 = @guessformula :θ = :ω + 1
        gf2 = @guessformula :Pmech = 2 * :M

        # Add first formula
        @test add_guessformula!(swing_model, gf1) == true
        @test length(get_guessformulas(swing_model)) == 1

        # Add second formula
        @test add_guessformula!(swing_model, gf2) == true
        @test length(get_guessformulas(swing_model)) == 2

        # Try to add duplicate - should return false
        @test add_guessformula!(swing_model, gf1) == false
        @test length(get_guessformulas(swing_model)) == 2  # Still 2

        # Another duplicate
        @test add_guessformula!(swing_model, gf2) == false
        @test length(get_guessformulas(swing_model)) == 2
    end

    @testset "delete_guessformulas!" begin
        swing_model = Lib.swing_mtk()

        gf1 = @guessformula :θ = :ω + 1
        set_guessformula!(swing_model, gf1)
        @test has_guessformula(swing_model)

        delete_guessformulas!(swing_model)
        @test !has_guessformula(swing_model)
    end

    @testset "GuessFormula validation during set/add" begin
        swing_model = Lib.swing_mtk()

        # Valid formula - should work
        valid_gf = @guessformula :θ = :ω + 1
        set_guessformula!(swing_model, valid_gf; check=true)
        @test has_guessformula(swing_model)

        # Invalid formula - should error
        invalid_gf = @guessformula :θ = :nonexistent + 1
        @test_throws ArgumentError set_guessformula!(swing_model, invalid_gf; check=true)

        # With check=false, should work
        set_guessformula!(swing_model, invalid_gf; check=false)
        @test has_guessformula(swing_model)
    end

    @testset "GuessFormula combined with InitFormula" begin
        @named sal = Lib.SwingAndLoadDQ()
        vm = VertexModel(sal, [:i_r, :i_i], [:u_r, :u_i])
        add_initformula!(vm, @initformula begin
            :u_r = 1.0
            :u_i = 0.1
            :i_r = 0.5
            :i_i = 0.1
        end)
        add_guessformula!(vm, @guessformula(:swing₊V = sqrt(:u_r^2 + :u_i^2)))
        add_guessformula!(vm, @guessformula(:swing₊θ = atan(:u_i, :u_r)))
        add_initconstraint!(vm, @initconstraint begin
            :swing₊Pmech - :load₊Pset
            :load₊Qset
        end)

        initialize_component!(vm)

        @test get_guess(vm, :swing₊V) ≈ sqrt(1.0^2 + 0.1^2)
        @test get_guess(vm, :swing₊θ) ≈ atan(0.1, 1.0)
    end
end

# component model for testing both mutating and non-mutating versions
@component function TestMergeModel(; name, defaults...)
    vars = @variables begin
        u_r(t)=1, [description="d-voltage", output=true]
        u_i(t)=0, [description="q-voltage", output=true]
        i_r(t)=1, [description="d-current", input=true]
        i_i(t)=0.1, [description="q-current", input=true]
        θ(t), [guess=0.0, description="angle"]
        ω(t), [guess=0.0, description="frequency"]
        V_calc(t), [description="calculated voltage magnitude"]
        P_calc(t), [description="calculated power"]
    end
    params = @parameters begin
        M=0.005, [description="inertia"]
        D=0.1, [description="damping"]
        P_target=0.5, [guess=0.5, description="target power"]
        V_target=1.0, [description="target voltage"]
    end
    eqs = [
        Dt(θ) ~ ω
        Dt(ω) ~ 1/M * (P_target - D*ω)
        u_r ~ cos(θ)
        u_i ~ sin(θ)
        V_calc ~ sqrt(u_r^2 + u_i^2)
        P_calc ~ u_r*i_r + u_i*i_i
    ]
    sys = System(eqs, t, vars, params; name)
    set_mtk_defaults(sys, defaults)
end

@testset "test initialization with additional initformula and initconstraint" begin
    # Set up test data
    initial_formula = @initformula :V_target = 2.0
    initial_constraint = @initconstraint :u_i
    additional_formula = @initformula :P_target = 1
    additional_constraint = @initconstraint :θ - 0.1

    # Test 1: Non-mutating version - additional parameters work same as metadata
    vm_nonmut = VertexModel(TestMergeModel(name=:test_nonmut), [:i_r, :i_i], [:u_r, :u_i])
    set_initformula!(vm_nonmut, initial_formula)
    set_initconstraint!(vm_nonmut, initial_constraint)

    result1 = initialize_component(vm_nonmut;
        additional_initformula=additional_formula,
        additional_initconstraint=additional_constraint,
        verbose=false, tol=Inf)

    add_initformula!(vm_nonmut, additional_formula)
    add_initconstraint!(vm_nonmut, additional_constraint)
    result2 = initialize_component(vm_nonmut; verbose=false, tol=Inf)

    @test result1 == result2

    # Test 2: Both versions produce identical results with additional parameters
    vm_mut = VertexModel(TestMergeModel(name=:test_mut), [:i_r, :i_i], [:u_r, :u_i])
    vm_nonmut_compare = VertexModel(TestMergeModel(name=:test_nonmut_compare), [:i_r, :i_i], [:u_r, :u_i])

    for vm in [vm_mut, vm_nonmut_compare]
        set_initformula!(vm, initial_formula)
        set_initconstraint!(vm, initial_constraint)
    end

    result_nonmut = initialize_component(vm_nonmut_compare;
        additional_initformula=additional_formula,
        additional_initconstraint=additional_constraint,
        verbose=false, tol=Inf)

    initialize_component!(vm_mut;
        additional_initformula=additional_formula,
        additional_initconstraint=additional_constraint,
        verbose=false, tol=Inf)

    # Compare results - validates both functionality and bug fix
    @test result_nonmut[:V_target] ≈ get_initial_state(vm_mut, :V_target)
    @test result_nonmut[:P_target] ≈ get_initial_state(vm_mut, :P_target)
    @test result_nonmut[:θ] ≈ get_initial_state(vm_mut, :θ)
    @test result_nonmut[:u_i] ≈ get_initial_state(vm_mut, :u_i)
end

@testset "test duplicate detection for add_initconstraint! and add_initformula!" begin
    # Create a component model for testing
    swing_model = Lib.swing_mtk()

    @testset "add_initconstraint! duplicate detection" begin
        # Create test constraints
        c1 = @initconstraint :θ - 0.1
        c2 = @initconstraint :ω + 0.5

        # Test adding first constraint returns true
        @test add_initconstraint!(swing_model, c1)
        @test has_initconstraint(swing_model)

        # Test adding second constraint returns true
        @test add_initconstraint!(swing_model, c2)
        constraints = get_initconstraints(swing_model)
        @test length(constraints) == 2

        # Test adding duplicate constraint returns false
        @test !add_initconstraint!(swing_model, c1)
        @test !add_initconstraint!(swing_model, c2)
        constraints_after = get_initconstraints(swing_model)
        @test length(constraints_after) == 2  # Should still be 2
    end

    @testset "add_initformula! duplicate detection" begin
        # Create test formulas
        f1 = @initformula :θ = :ω + 1
        f2 = @initformula :Pmech = 2 * :M + :D

        # Test adding first formula returns true
        @test add_initformula!(swing_model, f1)
        @test has_initformula(swing_model)

        # Test adding second formula returns true
        @test add_initformula!(swing_model, f2)
        formulas = get_initformulas(swing_model)
        @test length(formulas) == 2

        # Test adding duplicate formula returns false
        @test !add_initformula!(swing_model, f1)
        @test !add_initformula!(swing_model, f2)
        formulas_after = get_initformulas(swing_model)
        @test length(formulas_after) == 2  # Should still be 2
    end
end

@testset "Test collecting of formulas and constraints" begin
    using NetworkDynamics: collect_as
    f1 = @initformula :foo = :bar
    f2 = @initformula :baz = :qux
    single_and_collections = [nothing => [], f1 => [f1], (f1, f2) => [f1, f2], [f1, f2] => [f1, f2]]

    for (a, la) in single_and_collections, (b, lb) in single_and_collections
        list = collect_as(InitFormula, a, b)
        @test list isa Vector{InitFormula}
        @test list == vcat(la, lb)
    end

    # the result is a new vector, also for a single input
    arr = InitFormula[f1]
    push!(collect_as(InitFormula, arr), f2)
    @test arr == [f1]

    # wrong type
    @test_throws MethodError collect_as(InitConstraint, f1)
    @test_throws MethodError collect_as(InitConstraint, [f1])
end

@testset "Test fusing of constraints" begin
    using NetworkDynamics: fuse_initconstraints, dim
    c1 = @initconstraint :x + :y
    c2 = @initconstraint :y - :z

    @test fuse_initconstraints(InitConstraint[c1]) === c1
    fused = fuse_initconstraints(InitConstraint[c1, c2])
    @test fused.sym == [:x, :y, :z]
    @test dim(fused) == 2

    # no constraints give one without rows
    empty_c = fuse_initconstraints(InitConstraint[])
    @test dim(empty_c) == 0
    vm = VertexModel(f=(dx, x, e, p, t) -> (dx[1] = -x[1] + e[1]; nothing), g=1,
                     sym=[:x => 1.0], insym=[:e => 1.0], outsym=[:o => 1.0])
    @test init_residual(vm) == 0
    @test init_residual(vm; initconstraint=empty_c) == 0

    # `nothing` falls back to the constraints in the metadata, an empty one does not
    set_initconstraint!(vm, @initconstraint :x - 3)
    @test init_residual(vm) ≈ 2
    @test init_residual(vm; initconstraint=empty_c) == 0
    @test init_residual(vm; initconstraint=InitConstraint[]) == 0
end

@testset "test error messages while initialization" begin
    # Create a simple network with Kuramoto oscillators
    g = cycle_graph(5) # 5-node cycle graph
    v1s = Lib.dqbus_slack()
    v2s = Lib.dqbus_pv(Pset=1.5, Vset=1.0)
    v3s = Lib.dqbus_pq(Pset=-1.0, Qset=-0.1)
    v4s = Lib.dqbus_pq(Pset=-1.0, Qset=-0.1)
    v5s = Lib.dqbus_timedeppq(Pfun=t->-1.0+0.1*sin(t), Qset=-0.1)
    e = Lib.dqline(X=0.1, R=0.01)
    nws = Network(g, [v1s, v2s, v3s, v4s, v5s], e)

    @test_throws NetworkInitError find_fixpoint(nws; alg=SSRootfind())

    s1 = find_fixpoint(nws; alg=SSRootfind(), t=0)
    s2 = find_fixpoint(nws; alg=OrdinaryDiffEqNonlinearSolve.NewtonRaphson(), t=0)
    @test s1 ≈ s2

    u0nan = uflat(NWState(nws))
    u0nan[1] = NaN
    @test_throws NetworkInitError find_fixpoint(nws, u0nan)
    @test_throws r"1 state is NaN in the start point of the steady-state search" find_fixpoint(nws, u0nan)
    s_allnan = NWState(nws, fill(NaN, dim(nws)), pflat(NWState(nws)))
    @test_throws r"8 states are NaN in the start point of the steady-state search: VIndex" find_fixpoint(nws, s_allnan)
    @test NetworkDynamics._capped_symlist(1:12) == "1, 2, 3, 4, 5 and 7 more"
    @test NetworkDynamics._capped_symlist(1:3) == "1, 2, 3"

    Pfun_error(t) = t==1.0 ? error("GOTCHA!") : 0.0
    @register_symbolic Pfun_error(t)
    v5s_error = Lib.dqbus_timedeppq(Pfun=Pfun_error, Qset=-0.1)
    nws_error = Network(g, [v1s, v2s, v3s, v4s, v5s_error], e)
    find_fixpoint(nws_error) # no error for t=NaN
    @test_throws r"GOTCHA!" find_fixpoint(nws_error; t=1.0)

    #### Dynamic errors
    v1 = Lib.dqbus_swing()
    v2 = Lib.dqbus_swing()
    nw = Network(g, [v1, v2, v3s, v4s, v5s], e; dealias=true)

    default_overrides = interface_values(s1)
    # if no free variables, errors in init_residual
    @test_throws ComponentInitError initialize_componentwise(nw; subverbose=false, verbose=false, default_overrides)
    # goes through
    initialize_componentwise(nw; subverbose=false, verbose=false, default_overrides, t=0)

    delete_default!(nw[VIndex(5)], :Qset)
    set_guess!(nw[VIndex(5)], :Qset, -0.2)
    @test_throws ComponentInitError initialize_componentwise(nw; subverbose=false, verbose=false, default_overrides)
    initialize_componentwise(nw; subverbose=false, verbose=false, default_overrides, t=0)

    # test parallel versions of error handling
    @test_throws SubtaskError initialize_componentwise(nw; subverbose=false, verbose=false, default_overrides, parallel=true)
    initialize_componentwise(nw; subverbose=false, verbose=false, default_overrides, t=0, parallel=true)

    delete_default!(nw[VIndex(5)], :Qset)
    set_guess!(nw[VIndex(5)], :Qset, -0.2)
    @test_throws SubtaskError initialize_componentwise(nw; subverbose=false, verbose=false, default_overrides, parallel=true)
    initialize_componentwise(nw; subverbose=false, verbose=false, default_overrides, t=0, parallel=true)
end

@testset "vjp_autodiff compatibility" begin
    using ForwardDiff, FiniteDiff, ReverseDiff, Enzyme

    # Use a realistic DQ-bus swing component from ComponentLibrary as the init problem.
    # Inputs fixed to representative powerflow values so the problem is well-posed.
    vf_base = Lib.dqbus_swing()
    set_default!(vf_base, :i_r, 1.0)
    set_default!(vf_base, :i_i, 0.1)

    # Force the GaussNewton sub-algorithm with BackTracking linesearch so that the
    # vjp_autodiff path is actually exercised (linesearch needs VJPs).
    function init_with_vjp(vjp_ad)
        cf = copy(vf_base)
        alg = GaussNewton(;
            linesearch   = BackTracking(),
            autodiff     = AutoForwardDiff(),
            vjp_autodiff = vjp_ad,
        )
        NetworkDynamics.initialize_component!(cf; verbose=false, alg)
        NetworkDynamics.init_residual(cf)
    end

    @test_throws Exception init_with_vjp(AutoEnzyme())
    @test init_with_vjp(AutoForwardDiff()) < 1e-8
    @test init_with_vjp(AutoFiniteDiff()) < 1e-8
    @test init_with_vjp(AutoReverseDiff()) < 1e-8
end

@testset "alg_kwargs reach the default algorithm" begin
    vf = Lib.dqbus_swing()
    set_default!(vf, :i_r, 1.0)
    set_default!(vf, :i_i, 0.1)

    s0 = initialize_component(vf; verbose=false)
    s1 = initialize_component(vf; verbose=false, alg_kwargs=(; linsolve=nothing))
    @test all(isapprox(s0[k], s1[k]; atol=1e-8) for k in keys(s0))
    @test_throws MethodError initialize_component(vf; verbose=false, alg_kwargs=(; not_a_kwarg=1))
end

@testset "jacobian-row-scaled residual fallback" begin
    using ForwardDiff
    using LinearAlgebra: norm

    # stiff component: `du = 1e8·(pref - x)` inflates a state-space mismatch of 1e-15
    # to a raw residual of ~1e-7, far above the default tol of 1e-10
    fstiff = (du, u, ins, p, t) -> (du[1] = 1e8 * (p[1] - u[1]); nothing)
    v = VertexModel(; f=fstiff, g=StateMask(1:1), sym=[:x], psym=[:pref], insym=[:agg], name=:stiff)

    defaults = Dict(:x => 1.0, :pref => 1.0 + 1e-15, :agg => 0.0)
    r = Ref(NaN)
    state = initialize_component(v; defaults, guesses=Dict(), verbose=false, residual=r)
    @test r[] > 1e-8       # raw residual misses the tolerance, `residual` Ref stays raw
    @test state[:x] == 1.0 # but the scaled fallback accepts the state

    # a genuine miss of 1e-3 in state-space units still throws
    defaults_bad = Dict(:x => 1.0, :pref => 1.0 + 1e-3, :agg => 0.0)
    @test_throws ComponentInitError initialize_component(v; defaults=defaults_bad, guesses=Dict(), verbose=false)

    # streaming network row scales must match a dense jacobian reference;
    # 30 states exercises the chunked pushforward loop incl. the zero-padded last block
    gedge = AntiSymmetric((out, src, dst, p, t) -> (out[1] = 10.0 * (src[1] - dst[1]); nothing))
    e = EdgeModel(; g=gedge, outsym=[:flow], name=:diffusion)
    fv = (du, u, ins, p, t) -> (du[1] = 1e6 * (p[1] - u[1]) + ins[1][1]; nothing)
    vv = VertexModel(; f=fv, g=StateMask(1:1), sym=[:x], psym=[:pref], insym=[:agg], name=:node)
    nw = Network(path_graph(30), vv, e)
    u = ones(30) # uniform state, so edge flows vanish and only the stiff rows are off
    s0 = NWState(nw, copy(u), u .+ 1e-13)
    du = zeros(30)
    nw(du, uflat(s0), pflat(s0), NaN)
    rhs = (dx, x) -> nw(dx, x, pflat(s0), NaN)
    J = ForwardDiff.jacobian(rhs, zeros(30), uflat(s0))
    scales = [max(norm(view(J, i, :)), 1.0) for i in axes(J, 1)]
    @test NetworkDynamics._streaming_row_scales(rhs, du, uflat(s0)) ≈ scales
    scaled = NetworkDynamics._scaled_network_residual(nw, du, s0, NaN)
    @test scaled ≈ norm(du ./ scales)
    @test norm(du) > 1e-8 # raw residual would fail the default nwtol
    @test scaled < 1e-10

    # end-to-end: componentwise init passes only through the fallback, on both the
    # per-component tol check and the network nwtol check (raw resid ~5e-7 ≫ 1e-10)
    estiff = EdgeModel(; g=gedge, outsym=[:flow => 0.0],
                       insym=(; src=[:src₊V => 1.0], dst=[:dst₊V => 1.0]), name=:diffusion)
    set_default!(estiff, :₋flow, 0.0)
    vstiff = VertexModel(; f=fv, g=StateMask(1:1), sym=[:x => 1.0],
                         psym=[:pref => 1.0 + 1e-13], insym=[:agg => 0.0], name=:node)
    nw2 = Network(path_graph(30), vstiff, estiff)
    s = initialize_componentwise(nw2; verbose=false, subverbose=false)
    @test all(==(1.0), uflat(s))
end

@testset "verbose init showcase (formula `(via …)` labels)" begin
    # A single-vertex, end-to-end tour of the verbose init log — meant to be *read* as much as
    # asserted. It deliberately exercises every formula path so the `(via <label>)` provenance
    # column (and its absence on multi-line formulas) can be eyeballed in one run:
    #   • strong single-line InitFormula   -> auto label `Pref = (Pset * Sn) / S_b`
    #   • strong multi-line  InitFormula   -> no label, rows fall back to bare `:Ta`/`:Tb`
    #   • weak InitFormula that fires       -> auto label `Kd = S_b`
    #   • weak InitFormula dropped (default)-> drop line names the label `Sn = S_b`
    #   • weak InitFormula dropped (strong) -> drop line names the label `Pref = S_b`
    #   • a hand-built `default_from` copy   -> explicit label `default_from(:src, :V_ref)`
    #   • GuessFormulas incl. one shadowed by a fixed default (`(no effect, fixed at …)`)
    #   • three genuinely free states + the output -> a real NonlinearLeastSquares solve
    # The dynamics are a trivial diagonal relaxation `xᵢ' = pᵢ - xᵢ`, so the fixpoint is known
    # (x→Pset, y→Qset, z→Pref, P_out→x+y) and the solve is guaranteed to converge to residual 0.
    function _showcase_dev()
        f! = function (du, u, in, p, t)
            Pset, Qset, S_b, Sn, Pref, Ta, Tb, Kd, V_base, aux = p
            du[1] = Pset - u[1]
            du[2] = Qset - u[2]
            du[3] = Pref - u[3]
            nothing
        end
        g! = function (out, u, in, p, t)   # distinct output symbol so it never aliases a state
            out[1] = u[1] + u[2]
            nothing
        end
        # every no-default param (Pref/Ta/Tb/Kd/V_base) is supplied by a formula below, so the
        # only free unknowns are the states + output. The unused Ta/Tb/Kd/V_base/aux would trip
        # the component checker, hence the toggle (idiomatic for base-parameter-carrying models).
        old = NetworkDynamics.CHECK_COMPONENT[]; NetworkDynamics.CHECK_COMPONENT[] = false
        vm = VertexModel(; f=f!, g=g!, outsym=[:P_out], sym=[:x, :y, :z],
            psym=[:Pset=>1.0, :Qset=>0.5, :S_b=>100.0, :Sn=>200.0,
                  :Pref, :Ta, :Tb, :Kd, :V_base, :aux=>0.0],
            insym=[:i=>0.0], name=:showcase)
        NetworkDynamics.CHECK_COMPONENT[] = old
        for s in (:x, :y, :z, :P_out)
            set_guess!(vm, s, 0.0)
        end
        vm
    end
    vm = _showcase_dev()

    # A hand-built stand-in for what `resolve_default_from` bakes at the network level: a weak,
    # single-output InitFormula carrying an explicit `default_from(...)` label. Building it here
    # (rather than via a full Network) keeps the showcase to a single component.
    V_ref_value = 1.05
    fake_default_from = InitFormula(
        (out, u) -> (out[:V_base] = V_ref_value; nothing),
        [:V_base], Symbol[],
        "default_from: :V_base = $(V_ref_value)  (weak copy from src V_ref)";
        weak=true, label="default_from(:src, :V_ref)")

    init_formulas = [
        @initformula(:Pref = :Pset * :Sn / :S_b),        # strong, single-line -> auto label
        @initformula(begin :Ta = :S_b; :Tb = :Sn end),   # strong, multi-line  -> no label
        @initformula(weak=true, :Kd = :S_b),             # weak, fires (Kd has no default)
        @initformula(weak=true, :Sn = :S_b),             # weak, drops (Sn already defaulted)
        @initformula(weak=true, :Pref = :S_b),           # weak, drops (strong co-writer wins)
        fake_default_from,                               # weak, fires -> default_from label
    ]
    guess_formulas = [
        @guessformula(:x = :Pset),   # improves the guess for free state x
        @guessformula(:y = :Qset),   # improves the guess for free state y
        @guessformula(:Sn = :S_b),   # target is a fixed default -> "(no effect, fixed at …)"
    ]

    println("\n" * repeat("=", 78))
    println("verbose init showcase — read the `(via …)` column:")
    println(repeat("=", 78))
    state = initialize_component(vm;
        additional_initformula = init_formulas,
        additional_guessformula = guess_formulas,
        verbose = true)
    println(repeat("=", 78) * "\n")

    # light sanity checks — the fixpoint is analytically known
    @test state[:Pref]   ≈ 2.0      # strong: Pset*Sn/S_b = 1*200/100
    @test state[:Ta]     ≈ 100.0    # multi-line strong
    @test state[:Kd]     ≈ 100.0    # weak fired (= S_b)
    @test state[:V_base] ≈ V_ref_value  # default_from copy fired
    @test state[:Sn]     ≈ 200.0    # weak yielded to the existing default
    @test state[:x]      ≈ 1.0      # solved free state
    @test state[:y]      ≈ 0.5
    @test state[:z]      ≈ 2.0
    @test state[:P_out]  ≈ 1.5      # solved output = x + y
end

@component function TwoInjObs(; name, defaults...)
    vars = @variables begin
        u(t), [description="node voltage", output=true]
        i(t), [description="network current", input=true]
        i1(t)
        i2(t)
    end
    params = @parameters begin
        P1, [guess=1]
        P2, [guess=1]
    end
    eqs = [
        i1 ~ P1 * u
        i2 ~ P2 * u
        Dt(u) ~ i - i1 - i2
    ]
    sys = System(eqs, t, vars, params; name)
    set_mtk_defaults(sys, defaults)
end

@component function SplitInjObs(; name)
    vars = @variables begin
        u(t), [output=true]
        i(t), [input=true]
        i1(t)
        i2(t)
    end
    params = @parameters begin
        P1, [guess=1]
        P2, [guess=1]
        P3, [guess=1]
    end
    eqs = [
        i1 ~ P1 * u
        i2 ~ (P2 + P3) * u
        Dt(u) ~ i - i1 - i2
    ]
    System(eqs, t, vars, params; name)
end

@component function MaskedObs(; name)
    vars = @variables begin
        u(t), [output=true, guess=1.5]
        i(t), [input=true]
        s(t)
    end
    params = @parameters begin
        P1, [guess=1]
        P2, [guess=1]
    end
    eqs = [
        s ~ ifelse(u > 1, P2, 0.0)
        Dt(u) ~ i - P1 * u
    ]
    System(eqs, t, vars, params; name)
end

@component function OutputObs(; name)
    vars = @variables begin
        x(t), [guess=1]
        y(t), [output=true]
        i(t), [input=true]
        o(t)
    end
    params = @parameters begin
        P, [guess=1]
    end
    eqs = [
        Dt(x) ~ i - P * x
        y ~ x^2
        o ~ 2 * y
    ]
    System(eqs, t, vars, params; name)
end

@component function TimedObs(; name)
    vars = @variables begin
        x(t), [output=true, guess=1]
        i(t), [input=true]
        o(t)
    end
    params = @parameters begin
        P, [guess=1]
    end
    eqs = [
        Dt(x) ~ i - P * x
        o ~ x * t
    ]
    System(eqs, t, vars, params; name)
end

@component function BottleneckObs(; name)
    vars = @variables begin
        x(t), [output=true, guess=1]
        y(t), [guess=1]
        i(t), [input=true]
        o(t)
    end
    params = @parameters begin
        P, [guess=1]
        Q, [guess=1]
    end
    eqs = [
        o ~ P + Q
        Dt(x) ~ i - o * x
        Dt(y) ~ o - y
    ]
    System(eqs, t, vars, params; name)
end

@component function OutputInEq(; name)
    vars = @variables begin
        x(t), [guess=1]
        y(t), [output=true, guess=1]
        v(t), [input=true]
    end
    params = @parameters begin
        P, [guess=1]
        Q, [guess=1]
        K, [guess=1]
    end
    eqs = [
        y ~ (P + Q) * v
        Dt(x) ~ y - K * x
    ]
    System(eqs, t, vars, params; name)
end

@component function TwoOutputEdge(; name)
    vars = @variables begin
        srcu(t), [input=true]
        dstu(t), [input=true]
        isrc(t), [output=true]
        idst(t), [output=true]
        flow(t)
    end
    params = @parameters begin
        K, [guess=1]
        L, [guess=1]
    end
    eqs = [
        flow ~ (K + L) * (srcu - dstu)
        idst ~ 2 * flow
        isrc ~ -3 * flow
    ]
    System(eqs, t, vars, params; name)
end

# the observables which get pinned, read from a verbose init log
function pinned_obs(out)
    m = match(r"additional constraints? for pinned observables (.*)\n", out)
    isnothing(m) ? Symbol[] : [Symbol(r[1]) for r in eachmatch(r":(\S+?)(,|$)", m[1])]
end
# the observable defaults dropped by the pre-check, read from a verbose init log
function dropped_obs(out)
    m = match(r"Drop observable defaults the other defaults determine already: (.*)\n", out)
    isnothing(m) ? Symbol[] : [Symbol(r[1]) for r in eachmatch(r":(\S+?)(,|$)", m[1])]
end

@testset "constrain_obs_defaults a) observable defaults the other defaults determine" begin
    buf = IOBuffer()
    # two injections into one node, i1 and i2 cannot be inverted by the obs rules
    vm = VertexModel(TwoInjObs(name=:twoinj), [:i], [:u])
    fixed = Dict(:u => 2.0, :i => 3.0, :P1 => 0.5)

    # P1 and u determine i1: a matching default is dropped
    s = initialize_component(vm; default_overrides=Dict(fixed..., :i1 => 1.0),
                             constrain_obs_defaults=true, verbose=true, io=buf)
    out = String(take!(buf))
    @test dropped_obs(out) == [:i1]
    @test isempty(pinned_obs(out))
    @test s[:P2] ≈ 1.0
    # silent without verbose
    initialize_component(vm; default_overrides=Dict(fixed..., :i1 => 1.0),
                         constrain_obs_defaults=true, verbose=false, io=buf)
    @test isempty(String(take!(buf)))

    # a contradicting one fails before the solve, without the keyword it only warns afterwards
    bad = Dict(fixed..., :i1 => 1.001)
    err = try
        initialize_component(vm; default_overrides=bad, constrain_obs_defaults=true,
                             verbose=true, io=buf)
    catch e
        e
    end
    @test err isa NetworkDynamics.ComponentInitError
    @test contains(err.msg, ":i1 = 1.001, but the other defaults give 1.0")
    @test !contains(String(take!(buf)), "Created NonlinearLeastSquaresProblem")
    s = initialize_component(vm; default_overrides=bad, verbose=false, io=buf)
    @test s[:P2] ≈ 1.0
    @test contains(String(take!(buf)), "differ from their specified values")
    # within tol it is consistent
    initialize_component(vm; default_overrides=bad, constrain_obs_defaults=true, tol=1e-2,
                         verbose=false, io=buf)
    @test !contains(String(take!(buf)), "differ from their specified values")

    # without free variables the default is checked all the same
    full = Dict(fixed..., :P2 => 1.0, :i1 => 1.0)
    initialize_component(vm; default_overrides=full, constrain_obs_defaults=true,
                         verbose=true, io=buf)
    out = String(take!(buf))
    @test contains(out, "No free variables")
    @test dropped_obs(out) == [:i1]
    full[:i1] = 1.001
    @test_throws NetworkDynamics.ComponentInitError initialize_component(
        vm; default_overrides=full, constrain_obs_defaults=true, verbose=false, io=buf)

    # formula outputs on observables are judged the same way: a strong formula contradicting
    # the derived value fails, a weak one yields to it and leaves nothing to judge
    f = @initformula :i1 = 0.4 * :u
    @test_throws NetworkDynamics.ComponentInitError initialize_component(
        vm; default_overrides=fixed, additional_initformula=f, constrain_obs_defaults=true,
        verbose=false, io=buf)
    f = @initformula weak=true :i1 = 0.4 * :u
    s = initialize_component(vm; default_overrides=fixed, additional_initformula=f,
                             constrain_obs_defaults=true, verbose=true, io=buf)
    out = String(take!(buf))
    @test isempty(dropped_obs(out))
    @test isempty(pinned_obs(out))
    @test s[:P2] ≈ 1.0

    # a default on an output which is not a state determines the observable behind it
    vm_out = VertexModel(OutputObs(name=:outobs), [:i], [:y])
    s = initialize_component(vm_out; default_overrides=Dict(:i => 4.0, :y => 4.0, :o => 8.0),
                             constrain_obs_defaults=true, verbose=true, io=buf)
    @test dropped_obs(String(take!(buf))) == [:o]
    @test s[:x] ≈ 2.0
    @test s[:P] ≈ 2.0
    err = try
        initialize_component(vm_out; default_overrides=Dict(:i => 4.0, :y => 4.0, :o => 9.0),
                             constrain_obs_defaults=true, verbose=false, io=buf)
    catch e
        e
    end
    @test contains(err.msg, ":o = 9.0, but the other defaults give 8.0")

    # what the walk computes depends on the defaults, not on a NaN probe: with u unknown the
    # masked observable cannot be computed and stays, with u given it is dropped
    vm_masked = VertexModel(MaskedObs(name=:masked), [:i], [:u])
    initialize_component(vm_masked; default_overrides=Dict(:i => 4.0, :P1 => 2.0, :s => 3.0),
                         constrain_obs_defaults=true, verbose=true, io=buf)
    @test pinned_obs(String(take!(buf))) == [:s]
    initialize_component(vm_masked; constrain_obs_defaults=true, verbose=true, io=buf,
                         default_overrides=Dict(:u => 2.0, :i => 4.0, :P1 => 2.0, :P2 => 3.0, :s => 3.0))
    @test dropped_obs(String(take!(buf))) == [:s]

    # a time dependent observable is only computed for a given t
    vm_timed = VertexModel(TimedObs(name=:timed), [:i], [:x])
    timed = Dict(:x => 2.0, :i => 4.0, :o => 2.0)
    initialize_component(vm_timed; default_overrides=timed, constrain_obs_defaults=true,
                         t=1.0, verbose=true, io=buf)
    @test dropped_obs(String(take!(buf))) == [:o]
    @test_throws NetworkDynamics.ComponentInitError initialize_component(
        vm_timed; default_overrides=Dict(timed..., :o => 3.0), constrain_obs_defaults=true,
        t=1.0, verbose=false, io=buf)
    # at t=NaN it is pinned, and the pin cannot be evaluated either
    err = try
        initialize_component(vm_timed; default_overrides=timed, constrain_obs_defaults=true,
                             verbose=true, io=buf)
    catch e
        e
    end
    @test pinned_obs(String(take!(buf))) == [:o]
    @test err isa NetworkDynamics.ComponentInitError
    @test contains(err.msg, "t=NaN")

    # the defaults dropped here stay in the metadata of the mutating version
    for writeback in (:traditional, :snapshot)
        vm_meta = copy(vm)
        set_default!(vm_meta, :i1, 1.0)
        initialize_component!(vm_meta; default_overrides=fixed, constrain_obs_defaults=true,
                              writeback, verbose=false, io=buf)
        @test get_default(vm_meta, :i1) == 1.0
        @test get_initial_state(vm_meta, :P2) ≈ 1.0
    end
end

@testset "constrain_obs_defaults b) pinned observables" begin
    buf = IOBuffer()
    vm = VertexModel(TwoInjObs(name=:twoinj), [:i], [:u])
    base = Dict(:u => 2.0, :i => 3.0)
    overrides = Dict(base..., :i1 => 1.0)

    # the pin on i1 fixes the split
    s = initialize_component(vm; default_overrides=overrides, constrain_obs_defaults=true,
                             verbose=true, io=buf)
    out = String(take!(buf))
    @test contains(out, "Inject 1 additional constraint for pinned observables :i1\n")
    @test contains(out, "overconstrained (2 vars for 3 equations, structural rank 2)")
    @test s[:P1] ≈ 0.5
    @test s[:P2] ≈ 1.0
    @test !contains(out, "differ from their specified values")

    # without the keyword the split is open and the default only checked afterwards
    s_off = initialize_component(vm; default_overrides=overrides, underconstrained=:warn,
                                 verbose=false, io=buf)
    @test !(s_off[:P1] ≈ 0.5)
    @test contains(String(take!(buf)), "differ from their specified values")

    # the mutating version keeps the observable default in the metadata
    vm_mut = copy(vm)
    initialize_component!(vm_mut; default_overrides=overrides, constrain_obs_defaults=true,
                          verbose=false, io=buf)
    @test get_init(vm_mut, :P1) ≈ 0.5
    @test get_default(vm_mut, :i1) == 1.0

    # a metadata default is pinned the same way, an override with nothing removes it
    vm_meta = copy(vm)
    set_default!(vm_meta, :i1, 1.0)
    s = initialize_component(vm_meta; default_overrides=base, constrain_obs_defaults=true,
                             verbose=true, io=buf)
    @test pinned_obs(String(take!(buf))) == [:i1]
    @test s[:P1] ≈ 0.5
    @test_throws NetworkDynamics.ComponentInitError initialize_component(
        vm_meta; default_overrides=Dict(base..., :i1 => nothing), constrain_obs_defaults=true,
        verbose=false, io=buf)

    # values written by formulas are pinned as well, a weak formula included
    for f in (@initformula(:i1 = :i / 3), @initformula(weak=true, :i1 = :i / 3))
        s = initialize_component(vm; default_overrides=base, additional_initformula=f,
                                 constrain_obs_defaults=true, verbose=true, io=buf)
        out = String(take!(buf))
        @test pinned_obs(out) == [:i1]
        @test s[:P1] ≈ 0.5
        @test s[:P2] ≈ 1.0
    end
    # a formula writing i2 from the default on i1 gives two pins, sorted by name
    f = @initformula :i2 = :i - :i1
    s = initialize_component(vm; default_overrides=overrides, additional_initformula=f,
                             constrain_obs_defaults=true, verbose=true, io=buf)
    @test pinned_obs(String(take!(buf))) == [:i1, :i2]
    @test s[:P1] ≈ 0.5
    # a formula overwriting the default sets the target of the pin
    f = @initformula :i1 = 0.4 * :u
    s = initialize_component(vm; default_overrides=overrides, additional_initformula=f,
                             constrain_obs_defaults=true, verbose=false, io=buf)
    @test s[:P1] ≈ 0.4
    @test s[:P2] ≈ 1.1
    @test isempty(String(take!(buf)))
    # without the keyword it is checked afterwards and named as a formula output
    initialize_component(vm; default_overrides=Dict(base..., :P1 => 0.5), verbose=false, io=buf,
                         additional_initformula=f)
    @test contains(String(take!(buf)), "pinned by InitFormula: 0.8")

    # pins join the metadata and additional constraints
    vm_c = copy(vm)
    set_initconstraint!(vm_c, @initconstraint :P2 - 1.0)
    s = initialize_component(vm_c; default_overrides=overrides,
                             additional_initconstraint=@initconstraint(:P1 + :P2 - 1.5),
                             constrain_obs_defaults=true, verbose=false, io=buf)
    @test s[:P1] ≈ 0.5
    @test s[:P2] ≈ 1.0

    # pins which contradict the equations are found by the solve
    @test_throws NetworkDynamics.ComponentInitError initialize_component(
        vm; default_overrides=Dict(overrides..., :i2 => 2.5), constrain_obs_defaults=true,
        verbose=false, io=buf)

    # a pin is a row of the residual, also without free variables
    full = Dict(base..., :P1 => 0.5, :P2 => 1.0)
    vm_full = copy(vm)
    NetworkDynamics.set_obsrules!(vm_full, NetworkDynamics.ResolutionRule[]) # nothing is computed
    @test_throws NetworkDynamics.ComponentInitError initialize_component(
        vm_full; default_overrides=Dict(full..., :i1 => 1.001), constrain_obs_defaults=true,
        verbose=false, io=buf)
    initialize_component(vm_full; default_overrides=Dict(full..., :i1 => 1.0),
                         constrain_obs_defaults=true, verbose=true, io=buf)
    out = String(take!(buf))
    @test pinned_obs(out) == [:i1]
    @test contains(out, "No free variables")

    # without obsrules nothing is computed, so every observable default is pinned
    vm_plain = VertexModel(; f=(du, u, in, p, t) -> (du[1] = in[1] - p[1] * u[1]),
                           g=1, sym=[:u], psym=[:P1], insym=[:i], obssym=[:s],
                           obsf=(obs, u, in, p, t) -> (obs[1] = p[1] * u[1]))
    s = initialize_component(vm_plain; default_overrides=Dict(:u => 2.0, :i => 4.0, :s => 4.0),
                             guess_overrides=Dict(:P1 => 1.0), constrain_obs_defaults=true,
                             verbose=true, io=buf)
    @test pinned_obs(String(take!(buf))) == [:s]
    @test s[:P1] ≈ 2.0

    # the network init passes the keyword down
    nw = Network([VertexModel(TwoInjObs(name=:twoinj), [:i], [:u]; vidx=1)], EdgeModel[])
    nw_overrides = Dict(VIndex(1, :u) => 2.0, VIndex(1, :i) => 0.0, VIndex(1, :i1) => 1.0)
    s = initialize_componentwise(nw; default_overrides=nw_overrides,
                                 constrain_obs_defaults=true)
    @test s[VIndex(1, :P1)] ≈ 0.5
    @test s[VIndex(1, :P2)] ≈ -0.5
    s_off = initialize_componentwise(nw; default_overrides=nw_overrides, underconstrained=:warn)
    @test !(s_off[VIndex(1, :P1)] ≈ 0.5)
end

@testset "maximum matching" begin
    using NetworkDynamics: maximum_matching
    # the matching is consistent and uses only edges of the graph
    function check(rows, ncols)
        rowmatch, colmatch = maximum_matching(rows, ncols)
        for (r, c) in enumerate(rowmatch)
            iszero(c) && continue
            @test c ∈ rows[r]
            @test colmatch[c] == r
        end
        @test count(!iszero, colmatch) == count(!iszero, rowmatch)
        count(!iszero, rowmatch)
    end

    @test check(Vector{Int}[], 0) == 0
    @test check([Int[], Int[]], 2) == 0
    @test check([[1], [2]], 2) == 2
    @test maximum_matching([[1, 2], [1]], 2)[1] == [2, 1]
    # the third row needs an augmenting path through both others
    @test maximum_matching([[1, 2, 3], [1, 2], [1]], 3)[1] == [3, 2, 1]
    @test check([[1], [1]], 2) == 1
    @test check([[1], [1, 2], [2, 3], [3]], 3) == 3
    # more rows than columns and the other way around
    @test check([[1, 2], [1, 2], [1, 2]], 2) == 2
    @test check([[1, 2, 3, 4]], 4) == 1
    # a larger bipartite graph with a perfect matching hidden behind a bad greedy start
    n = 50
    rows = [i == n ? [n] : [i + 1, i] for i in 1:n]
    @test check(rows, n) == n
end

@testset "c) structural rank" begin
    using NetworkDynamics: structural_rank, initialization_problem
    buf = IOBuffer()
    # verdict and counts of a verbose init problem, and the variables named as undetermined
    function verdict(vm, defaults; constraints=InitConstraint[], guesses=Dict{Symbol,Float64}())
        initialization_problem(vm, merge(get_defaults_dict(vm), defaults),
                               merge(get_guesses_dict(vm), guesses), get_bounds_dict(vm),
                               constraints; underconstrained=:warn, verbose=true, io=buf)
        out = String(take!(buf))
        m = match(r"Initialization problem is (fully constrained|\w+constrained)( \((.*?)\))?\.", out)
        among = match(r"They are among (.*), a list which", out)
        (m[1], something(m[3], ""), isnothing(among) ? "" : among[1])
    end
    pins(defs...) = InitConstraint[InitConstraint(NetworkDynamics.ObservePin(s, v)) for (s, v) in defs]

    # Two injections, only their sum is fixed. The output u is also a state, which makes it one
    # column and its output equation no row.
    vm = VertexModel(TwoInjObs(name=:twoinj), [:i], [:u])
    base = Dict(:u => 2.0, :i => 3.0)
    @test verdict(vm, base) ==
        ("underconstrained", "2 vars for 2 equations, structural rank 1", ":P1, :P2")
    @test verdict(vm, base; constraints=pins(:i1 => 1.0)) ==
        ("overconstrained", "2 vars for 3 equations, structural rank 2", "")
    @test verdict(vm, Dict(base..., :P1 => 0.5)) == ("overconstrained", "1 vars for 2 equations, structural rank 1", "")
    # with u free it is two unknowns tied by the output equation
    @test verdict(vm, Dict(:i => 3.0, :P1 => 0.5, :P2 => 1.0); guesses=Dict(:u => 1.0)) ==
        ("fully constrained", "2 vars for 2 equations, structural rank 2", "")

    # Pins on both injections give three equations for P1, P2 and P3, but only the sum of P2
    # and P3 is fixed.
    vm_split = VertexModel(SplitInjObs(name=:splitinj), [:i], [:u])
    @test verdict(vm_split, base; constraints=pins(:i1 => 1.0, :i2 => 2.0)) ==
        ("underconstrained", "3 vars for 4 equations, structural rank 2", ":P2, :P3")
    # every row of a constraint is a row of its own
    c = @initconstraint begin
        :P2 - 1.0
        :P3 - 0.5
    end
    @test verdict(vm_split, base; constraints=InitConstraint[c]) == ("overconstrained", "3 vars for 4 equations, structural rank 3", "")
    c = @initconstraint begin
        :i2 - 3.0
        2 * :i2 - 6.0
    end
    @test verdict(vm_split, base; constraints=InitConstraint[c]) ==
        ("underconstrained", "3 vars for 4 equations, structural rank 2", ":P2, :P3")

    # two equations read only o, which leaves P and Q open, pinned or not
    vm_neck = VertexModel(BottleneckObs(name=:neck), [:i], [:x])
    neck = Dict(:x => 2.0, :y => 1.5, :i => 3.0)
    @test verdict(vm_neck, neck) ==
        ("underconstrained", "2 vars for 3 equations, structural rank 1", ":P, :Q")
    @test verdict(vm_neck, neck; constraints=pins(:o => 1.5)) ==
        ("underconstrained", "2 vars for 4 equations, structural rank 1", ":P, :Q")
    s = initialize_component(vm_neck; default_overrides=Dict(neck..., :Q => 0.5), verbose=false, io=buf)
    @test isempty(String(take!(buf)))
    @test s[:P] ≈ 1.0

    # A default on an output which is not a state: its equation is a condition on P and Q, and
    # the state equation reads only fixed symbols.
    vm_out = VertexModel(OutputInEq(name=:outineq), [:v], [:y]; ff_to_constraint=false)
    fixed = Dict(:v => 2.0, :y => 4.0, :x => 1.0, :K => 4.0)
    @test verdict(vm_out, fixed) ==
        ("underconstrained", "2 vars for 2 equations, structural rank 1", ":P, :Q")
    # with y free the state equation fixes it
    @test verdict(vm_out, Dict(:v => 2.0, :x => 1.0, :K => 4.0, :Q => 1.0)) ==
        ("fully constrained", "2 vars for 2 equations, structural rank 2", "")
    s = initialize_component(vm_out; default_overrides=Dict(fixed..., :Q => 1.0), verbose=false, io=buf)
    @test s[:P] ≈ 1.0
    # `ff_to_constraint` drops the MTK metadata, only the equations are counted
    @test isnothing(structural_rank(ff_to_constraint(vm_out), [:P, :Q], InitConstraint[]))

    # two outputs of an edge behind the same observable are one condition
    em = EdgeModel(TwoOutputEdge(name=:twooutedge), [:srcu], [:dstu], [:isrc], [:idst])
    @test verdict(em, Dict(:srcu => 2.0, :dstu => 1.0, :isrc => -6.0, :idst => 4.0)) ==
        ("underconstrained", "2 vars for 2 equations, structural rank 1", ":K, :L")

    # the bus of `powergridlike_network` without the default on load₊Qset
    vm_bus = Lib.dqbus_swing_and_load()
    busconstraint = @initconstraint begin
        :load₊Pinj + 1.0
        - :u_r^2 - :u_i^2 + :swing₊V^2
    end
    bus = Dict(:u_r => 1.0, :u_i => 0.0, :i_r => -1.552, :i_i => 0.10892)
    v, counts, among = verdict(vm_bus, bus; constraints=InitConstraint[busconstraint])
    @test (v, counts) == ("underconstrained", "6 vars for 6 equations, structural rank 5")
    @test contains(among, ":load₊Qset")
    @test verdict(vm_bus, Dict(bus..., :load₊Qset => 0.0); constraints=InitConstraint[busconstraint]) ==
        ("overconstrained", "5 vars for 6 equations, structural rank 5", "")

    # a component without the structural dependencies is only counted
    vm_plain = VertexModel(; f=(du, u, in, p, t) -> (du[1] = in[1] - (p[1] + p[2]) * u[1]),
                           g=1, sym=[:u], psym=[:P1, :P2], insym=[:i])
    @test isnothing(structural_rank(vm_plain, [:P1, :P2], InitConstraint[]))
    plain_guesses = Dict(:u => 1.0, :P1 => 1.0, :P2 => 1.0)
    @test verdict(vm_plain, base; guesses=plain_guesses) ==
        ("fully constrained", "2 vars for 2 equations", "")
    @test verdict(vm_plain, Dict(:i => 3.0); guesses=plain_guesses) ==
        ("underconstrained", "4 vars for 2 equations", "")

    # an unknown symbol in a row, here an external input, switches the analysis off as well
    vm_ext = copy(vm)
    deps = NetworkDynamics.get_metadata(vm_ext, :structural_dependencies)
    NetworkDynamics.set_metadata!(vm_ext, :structural_dependencies, (; deps..., f=[[:i, :i1, :i2, :extern]]))
    @test isnothing(structural_rank(vm_ext, [:P1, :P2], InitConstraint[]))

    # metadata which does not fit the component is a bug
    vm_broken = copy(vm)
    NetworkDynamics.set_metadata!(vm_broken, :structural_dependencies, (; deps..., f=Vector{Symbol}[]))
    @test_throws "please open an issue" structural_rank(vm_broken, [:P1, :P2], InitConstraint[])
end

@testset "c) underconstrained keyword" begin
    buf = IOBuffer()
    vm = VertexModel(TwoInjObs(name=:twoinj), [:i], [:u])
    vm_plain = VertexModel(; f=(du, u, in, p, t) -> (du[1] = in[1] - (p[1] + p[2]) * u[1]),
                           g=1, sym=[:u], psym=[:P1 => 1.0, :P2], insym=[:i])
    set_guess!(vm_plain, :P2, 1.0)
    set_guess!(vm_plain, :u, 1.0)
    for (cf, defaults, counts) in ((vm, Dict(:u => 2.0, :i => 3.0), "2 vars for 2 equations, structural rank 1"),
                                   (vm_plain, Dict(:i => 3.0), "3 vars for 2 equations"))
        prob(underconstrained; verbose=false) = NetworkDynamics.initialization_problem(
            cf, merge(get_defaults_dict(cf), defaults), get_guesses_dict(cf), get_bounds_dict(cf);
            underconstrained, verbose, io=buf)

        # by default it is an error which names the way out
        err = try prob(:error) catch e; e end
        @test err isa NetworkDynamics.ComponentInitError
        @test contains(err.msg, "underconstrained ($counts)")
        @test contains(err.msg, "underconstrained=:warn")
        @test contains(err.msg, "among") == (cf === vm)
        err = try initialize_component(cf; default_overrides=defaults, verbose=false, io=buf) catch e; e end
        @test err isa NetworkDynamics.ComponentInitError

        # a warning, also without verbose
        prob(:warn)
        out = String(take!(buf))
        @test contains(out, "WARNING: Initialization problem is underconstrained ($counts)")
        @test !contains(out, "among")
        prob(:warn; verbose=true)
        @test contains(String(take!(buf)), "among") == (cf === vm)

        # silent, verbose still shows the numbers
        prob(:ignore)
        @test isempty(String(take!(buf)))
        prob(:ignore; verbose=true)
        out = String(take!(buf))
        @test contains(out, "underconstrained ($counts)")
        @test !contains(out, "WARNING")

        @test_throws ArgumentError prob(:nope)
    end

    # the network init passes it down
    nw = Network([VertexModel(TwoInjObs(name=:twoinj), [:i], [:u]; vidx=1)], EdgeModel[])
    overrides = Dict(VIndex(1, :u) => 2.0, VIndex(1, :i) => 0.0)
    @test_throws Exception initialize_componentwise(nw; default_overrides=overrides)
    s = initialize_componentwise(nw; default_overrides=overrides, underconstrained=:ignore)
    @test isapprox(s[VIndex(1, :P1)], -s[VIndex(1, :P2)]; atol=1e-10)
end
