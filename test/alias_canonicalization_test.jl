using NetworkDynamics
using NetworkDynamics: AliasMap, canonicalize, canonicalize_valuedict, canonicalize_bounds
using ForwardDiff
using Test

# This file has two halves. Up to the "formula canonicalization" section the primitives under
# test are pure functions of an AliasMap and a Dict: no component, no Symbolics and
# (deliberately, cf. I10) no ModelingToolkit is involved. Everything from there on needs a
# compiled component and hence MTK.

@testset "canonicalize" begin
    am = AliasMap(:θ => :u_r, :s => :x)

    @test canonicalize(am, :θ) == :u_r
    @test canonicalize(am, :s) == :x

    # everything which is not an alias key passes through untouched (I4): canonical
    # symbols, non-alias observables and symbols unknown to any component alike
    @test canonicalize(am, :u_r) == :u_r
    @test canonicalize(am, :nonalias_obs) == :nonalias_obs
    @test canonicalize(am, :totally_unknown) == :totally_unknown
    @test canonicalize(AliasMap(), :θ) == :θ
end

@testset "canonicalize_valuedict" begin
    @testset "moves values onto the canonical symbol" begin
        # members of a class are one variable, so the value travels untouched
        am = AliasMap(:θ => :u_r, :s => :x)
        d = Dict(:θ => 0.3, :s => 5.0, :u_i => 1.0)
        @test canonicalize_valuedict(am, d) == Dict(:u_r => 0.3, :x => 5.0, :u_i => 1.0)
        @test d == Dict(:θ => 0.3, :s => 5.0, :u_i => 1.0) # I3: input untouched
    end

    @testset "pass-through" begin
        d = Dict(:θ => 0.3, :nonalias_obs => 1.0)
        # empty map is the zero-work path (I1) and hands back the very same dict
        @test canonicalize_valuedict(AliasMap(), d) === d
        # non-alias keys survive a non-empty map, so `broken_observable_defaults` keeps
        # seeing defaults placed on genuinely algebraic observables
        @test canonicalize_valuedict(AliasMap(:other => :x), d) == d
    end

    @testset "collisions (I5)" begin
        am = AliasMap(:a => :b)

        # one variable, so its members must simply carry the same value
        @test canonicalize_valuedict(am, Dict(:a => 1.0, :b => 1.0)) == Dict(:b => 1.0)
        @test_throws ArgumentError canonicalize_valuedict(am, Dict(:a => 1.0, :b => -1.0))

        # tolerances: agreement is approximate, roundoff between the two must not throw
        @test canonicalize_valuedict(am, Dict(:a => 1.0, :b => 1.0 + 1e-14))[:b] ≈ 1.0

        err = try
            canonicalize_valuedict(am, Dict(:a => 1.0, :b => 5.0); what=:default)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        msg = sprint(showerror, err)
        @test occursin("default", msg)
        for s in [":a", ":b", "1", "5"] # both symbols and both values
            @test occursin(s, msg)
        end
    end

    @testset "collision resolution is deterministic" begin
        # values agree only approximately, so which one survives must not depend on hash
        # order: the canonical symbol wins over any alias ...
        am = AliasMap(:a => :b)
        for _ in 1:20
            @test canonicalize_valuedict(am, Dict(:a => 1.0, :b => 1.0 + 1e-14))[:b] == 1.0 + 1e-14
        end
        # ... and between two aliases the sorted-first one does
        am2 = AliasMap(:a => :x, :z => :x)
        for _ in 1:20
            @test canonicalize_valuedict(am2, Dict(:a => 1.0, :z => 1.0 + 1e-14))[:x] == 1.0
        end
    end

    @testset "on_conflict=:keepfirst drops instead of erroring (guesses)" begin
        am = AliasMap(:a => :b)
        # inconsistent members would throw under :error, but a soft seed just keeps one
        @test canonicalize_valuedict(am, Dict(:a => 1.0, :b => 5.0); on_conflict=:keepfirst) ==
              Dict(:b => 5.0)  # value on the canonical symbol wins
        # deterministic winner between two aliases: sorted-first
        am2 = AliasMap(:a => :x, :z => :x)
        for _ in 1:20
            @test canonicalize_valuedict(am2, Dict(:a => 1.0, :z => 7.0); on_conflict=:keepfirst) ==
                  Dict(:x => 1.0)
        end
        # the drop is noted under verbose, silent otherwise
        d = Dict(:a => 1.0, :b => 5.0)
        out = sprint(io -> canonicalize_valuedict(am, d; what=:guess, on_conflict=:keepfirst, verbose=true, io))
        @test occursin("conflicting dropped", out) && occursin("a", out) && occursin("b", out)
        @test sprint(io -> canonicalize_valuedict(am, d; on_conflict=:keepfirst, io)) == ""
        # agreeing members still merge silently (no spurious drop line)
        out2 = sprint(io -> canonicalize_valuedict(am, Dict(:a => 1.0, :b => 1.0); on_conflict=:keepfirst, verbose=true, io))
        @test !occursin("dropped", out2)
    end

    @testset "nothing markers follow their key" begin
        am = AliasMap(:a => :b)
        d = Dict{Symbol,Union{Float64,Nothing}}(:a => nothing, :c => 1.0)
        @test canonicalize_valuedict(am, d) == Dict(:b => nothing, :c => 1.0)
        # two removal markers in one class agree, remove-vs-set does not
        @test_throws ArgumentError canonicalize_valuedict(am, Dict{Symbol,Any}(:a => nothing, :b => 1.0))
    end

    @testset "verbose reports the moves" begin
        am = AliasMap(:θ => :u_r)
        out = sprint() do io
            canonicalize_valuedict(am, Dict(:θ => 0.3); what=:default, verbose=true, io)
        end
        @test occursin("θ", out) && occursin("u_r", out) && occursin("0.3", out)
        # silent by default
        @test sprint(io -> canonicalize_valuedict(am, Dict(:θ => 0.3); io)) == ""
    end
end

@testset "canonicalize_bounds" begin
    @testset "moves intervals onto the canonical symbol" begin
        # both endpoints travel untouched: an alias is the same variable
        am = AliasMap(:θ => :u_r, :s => :x)
        d = Dict(:θ => (-1.0, 2.0), :s => (5.0, 10.0), :u_i => (0.0, 1.0))
        @test canonicalize_bounds(am, d) == Dict(:u_r => (-1.0, 2.0), :x => (5.0, 10.0), :u_i => (0.0, 1.0))
        @test d[:θ] == (-1.0, 2.0) # I3
    end

    @testset "collisions" begin
        am = AliasMap(:a => :b)
        @test canonicalize_bounds(am, Dict(:a => (-1.0, 2.0), :b => (-1.0, 2.0))) == Dict(:b => (-1.0, 2.0))
        # one endpoint off is enough to conflict
        @test_throws ArgumentError canonicalize_bounds(am, Dict(:a => (-1.0, 2.0), :b => (-1.0, 9.0)))
    end

    @testset "pass-through" begin
        d = Dict(:θ => (0.0, 1.0))
        @test canonicalize_bounds(AliasMap(), d) === d
    end
end

####
#### Formula canonicalization — needs a compiled component, hence MTK.
####
using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as Dt
using NetworkDynamics: settable_symbols, obssym, get_aliasmap,
                       dim, delete_metadata!, ResolutionRule
using Graphs: path_graph
import SymbolicIndexingInterface as SII

# One bus carrying every shape the resolution graph has to tell apart: a sign-flipped relation,
# a chain of them, an observable defined by a parameter, a genuinely algebraic observable, a
# multi-root one, and one that depends explicitly on time.
@component function AliasNormBus(; name, defaults...)
    vars = @variables begin
        u_r(t) = 1.0
        u_i(t) = 0.0
        θ(t); scaled(t); nl(t); Vmeas(t); summed(t); timed(t)
        i_r(t), [input=true]
        P(t), [output=true]
    end
    params = @parameters begin
        Vset = 1.0
    end
    eqs = [
        Dt(u_r) ~ -u_r + i_r
        Dt(u_i) ~ -u_i
        θ ~ -u_r                    # sign flipped relation to a state
        scaled ~ 2*θ                # chain: scaled = 2θ = -2*u_r
        nl ~ u_r^2                  # not invertible
        Vmeas ~ Vset                # defined by a parameter
        summed ~ u_r + u_i + Vset   # multi-root
        timed ~ u_r * t             # explicitly time dependent
        P ~ u_r + nl
    ]
    sys = System(eqs, t, vars, params; name)
    set_mtk_defaults(sys, defaults)
end
@named _anb = AliasNormBus()
const VM = VertexModel(_anb, [:i_r], [:P])
const AM = get_aliasmap(VM)

@testset "InitConstraint needs no canonicalization" begin
    c = @initconstraint :θ + :u_i     # θ = -u_r
    @test :θ ∈ obssym(VM)             # ... reached through the observable mapping
    res = zeros(1)
    c(res, [-3.0, 10.0])              # the mapping hands it θ, not u_r
    @test res ≈ [7.0]

    # and it stays AD-transparent, which is what the nonlinear solve needs
    duals = [ForwardDiff.Dual(-3.0, 1.0), ForwardDiff.Dual(10.0, 0.0)]
    dres = zeros(eltype(duals), 1)
    c(dres, duals)
    @test ForwardDiff.value(only(dres)) ≈ 7.0
    @test ForwardDiff.partials(only(dres), 1) ≈ 1.0
end

@testset "attach-time validation (D2)" begin
    @test add_initformula!(copy(VM), @initformula :θ = :u_i) !== nothing      # alias target
    @test add_initformula!(copy(VM), @initformula :u_i = :summed) !== nothing # obs input
    # a non-alias obs output is a *pin* — attachable for InitFormulas, effective once the
    # init pipeline computes the pin-set (see the "pinned observables" testset)
    @test add_initformula!(copy(VM), @initformula :nl = :u_i) !== nothing
    @test_throws ArgumentError add_initformula!(copy(VM), @initformula :nonexistent = :u_i)

    # observable inputs are expanded to roots, for GuessFormulas just as for InitFormulas,
    # and obs outputs (pins) are attachable for both kinds
    @test add_guessformula!(copy(VM), @guessformula :P = :summed) !== nothing
    @test add_guessformula!(copy(VM), @guessformula :nl = :u_i) !== nothing

    # with no aliasmap, an obs-targeting formula is still attachable — it degrades from
    # "transported to the canonical symbol" to "pin on the obs"
    bare = VertexModel(VM; aliasmap=AliasMap())
    @test add_initformula!(bare, @initformula :θ = :u_i) !== nothing
    @test add_guessformula!(bare, @guessformula :θ = :u_i) !== nothing
end


# `NWState` fills states/parameters from defaults and formulas, so it canonicalizes for the
# same reasons `initialize_component` does — see `_get_appropriate_dict`.
@testset "NWState" begin
    line = EdgeModel(g=AntiSymmetric((y, u_s, u_d, p, t) -> y .= 0.0), outsym=[:P], insym=[:P])
    twonode(v) = Network(path_graph(2), [v, copy(VM)], line)
    # strip the MTK-declared defaults so each testset controls its own values
    freshvm() = (v = copy(VM); foreach(s -> delete_metadata!(v, s, :default), [:u_r, :u_i, :Vset]); v)

    @testset "default on an alias reaches the canonical state" begin
        v = freshvm()
        set_default!(v, :θ, 0.3)   # θ = -u_r, and :θ is an observable
        # the dict is filtered down to sym ∪ psym, which :θ is not a member of, so this
        # only survives by landing on :u_r first
        @test NWState(twonode(v))[VIndex(1, :u_r)] ≈ -0.3
    end

    @testset "contradicting members of a scaled pair: the settable one wins" begin
        # `θ ~ -u_r` is not an alias, it is an invertible *rule*. Two values on the two ends are
        # therefore two independent roots, and the inverse rule's attempt to write the second
        # one yields to it silently — see "Precedence" in the design. It used to be one alias
        # class and an error.
        v = freshvm()
        set_default!(v, :θ, 0.3)
        set_default!(v, :u_r, 1.0)  # -0.3 vs 1.0
        @test NWState(twonode(v))[VIndex(1, :u_r)] ≈ 1.0

        v2 = freshvm()              # ... agreeing ones are indistinguishable from that
        set_default!(v2, :θ, 0.3)
        set_default!(v2, :u_r, -0.3)
        @test NWState(twonode(v2))[VIndex(1, :u_r)] ≈ -0.3
    end

    @testset "formula targeting an alias" begin
        v = freshvm()
        set_default!(v, :u_i, 2.0)
        add_initformula!(v, @initformula :θ = :u_i * 3)
        @test NWState(twonode(v))[VIndex(1, :u_r)] ≈ -6.0
    end

    @testset "formula reading an observable" begin
        v = freshvm()
        set_default!(v, :u_r, 3.0)
        add_initformula!(v, @initformula :u_i = :nl)   # nl = u_r^2
        @test NWState(twonode(v))[VIndex(1, :u_i)] ≈ 9.0
    end

    # NWState has no time to offer, so this is unresolvable like a missing default — and
    # NWState skips those rather than throwing
    @testset "unresolvable expansion is skipped, not thrown" begin
        v = freshvm()
        set_default!(v, :u_r, 3.0)
        add_initformula!(v, @initformula :u_i = :timed)  # timed = u_r * t
        @test isnan(NWState(twonode(v))[VIndex(1, :u_i)])
    end
end

# `initialize_component` canonicalizes values and formulas onto canonical settable symbols, so
# the init result does not depend on which member of an alias class a default/guess/formula
# was written against. This is the component-init counterpart of the `NWState` testset above.
@testset "initialize_component canonicalization" begin
    # strip the MTK-declared defaults so each case controls its own values
    freshvm() = (v = copy(VM); foreach(s -> delete_metadata!(v, s, :default), [:u_r, :u_i, :Vset]); v)
    # a steady, fully-pinned surrounding: i_r = u_r keeps Dt(u_r)=0, u_i=0 keeps Dt(u_i)=0,
    # :P is the free output solved from P ~ u_r + u_r^2
    base!(v) = (set_default!(v, :i_r, 0.5); set_default!(v, :u_i, 0.0);
                set_default!(v, :Vset, 1.0); set_guess!(v, :P, 0.0); v)
    eq(a, b) = keys(a) == keys(b) && all(isapprox(a[k], b[k]; atol=1e-7) for k in keys(a))

    # For the sign-flipped alias pair θ = -u_r, the same scenario carried once on the
    # canonical :u_r and once on the alias :θ must init identically — one case per carrier.
    @testset "placement invariance: a default" begin
        canon = let v = base!(freshvm()); set_default!(v, :u_r, 0.5); initialize_component(v; verbose=false) end
        alias = let v = base!(freshvm()); set_default!(v, :θ, -0.5); initialize_component(v; verbose=false) end
        @test eq(canon, alias)
        @test canon[:u_r] ≈ 0.5              # landed on the canonical symbol, not :θ
        @test !haskey(alias, :θ)
    end

    @testset "placement invariance: a guess" begin  # u_r free, solved to i_r=0.5
        canon = let v = base!(freshvm()); set_guess!(v, :u_r, 0.1);  initialize_component(v; verbose=false) end
        alias = let v = base!(freshvm()); set_guess!(v, :θ, -0.1);   initialize_component(v; verbose=false) end
        @test eq(canon, alias)
    end

    @testset "placement invariance: a formula output" begin
        canon = let v = base!(freshvm()); add_initformula!(v, @initformula :u_r = 0.5);  initialize_component(v; verbose=false) end
        alias = let v = base!(freshvm()); add_initformula!(v, @initformula :θ = -0.5);   initialize_component(v; verbose=false) end
        @test eq(canon, alias)
    end

    @testset "placement invariance: a formula input" begin
        # the formula reads the voltage through either member (adjusting for the factor) and
        # computes the same u_i; the read must resolve to the one canonical value
        mk(read) = let v = base!(freshvm())
            set_default!(v, :u_r, 0.5); delete_metadata!(v, :u_i, :default)
            add_initformula!(v, read); initialize_component(v; verbose=false)
        end
        @test eq(mk(@initformula :u_i = :u_r - 0.5), mk(@initformula :u_i = -:θ - 0.5))
    end

    @testset "placement invariance: a constraint input" begin
        # InitConstraints are not canonicalized, but reach an alias through the observable
        # mapping, so placement invariance holds there too (u_r free + guess, constraint pins)
        mk(con) = let v = base!(freshvm())
            set_guess!(v, :u_r, 0.1); add_initconstraint!(v, con); initialize_component(v; verbose=false)
        end
        @test eq(mk(@initconstraint :u_r - 0.5), mk(@initconstraint :θ + 0.5))
    end

    # An override names a *slot*, so it beats the metadata value on the symbol it names.
    # `θ ~ -u_r` is a scaled relation and not an alias, so :θ and :u_r are different slots:
    # an override on :θ is an ordinary value on an observable and travels to :u_r through
    # the inverse rule, where it fills an empty symbol but yields to one that already
    # carries a value. That is the accepted cost of "alias means alias".
    @testset "default override on a scaled alias fills, but does not displace" begin
        free = let v = base!(freshvm())    # u_r carries no default
            initialize_component(v; default_overrides=Dict(:θ => -0.5), verbose=false)
        end
        @test free[:u_r] ≈ 0.5
        @test !haskey(free, :θ)

        # ... and the same override against a default on :u_r loses to it. The disagreement
        # stays visible: :θ is a value on an observable, so the final state is checked against it.
        io = IOBuffer()
        taken = let v = base!(freshvm()); set_default!(v, :u_r, 0.5)
            initialize_component(v; default_overrides=Dict(:θ => -0.1), verbose=false, io)
        end
        @test taken[:u_r] ≈ 0.5
        @test occursin("θ", String(take!(io)))

        # an override on the canonical symbol itself does displace, as always
        canon = let v = base!(freshvm()); set_default!(v, :u_r, 0.1)
            initialize_component(v; default_overrides=Dict(:u_r => 0.5), verbose=false)
        end
        @test canon[:u_r] ≈ 0.5
    end

    @testset "guess override on a scaled alias fills, but does not displace" begin
        # guesses only seed the solve, so the working dict is the only place this is observable
        function mk(v)
            g = Ref{Any}()
            initialize_component(v; guess_overrides=Dict(:θ => -0.7), verbose=false, _final_guesses=g)
            g[]
        end
        free = mk(base!(freshvm()))
        @test free[:u_r] ≈ 0.7
        @test free[:θ] ≈ -0.7   # the seed stays in the dict; a guess on an observable is inert

        taken = mk(let v = base!(freshvm()); set_guess!(v, :u_r, 0.1); v end)
        @test taken[:u_r] ≈ 0.1   # the metadata guess
    end

    @testset "a removal marker names one slot" begin
        function mk(ov)
            d = Ref{Any}()
            v = base!(freshvm())
            set_default!(v, :u_r, 0.5); set_guess!(v, :u_r, 0.1)
            initialize_component(v; default_overrides=ov, verbose=false, _final_defaults=d)
            d[]
        end
        # naming the scaled member removes nothing — :θ has no default of its own
        @test mk(Dict(:θ => nothing))[:u_r] ≈ 0.5
        # naming the symbol that carries the default does remove it: u_r goes free and is
        # solved back to i_r = 0.5 from its guess
        @test !haskey(mk(Dict(:u_r => nothing)), :u_r)
    end

    @testset "write-back: alias readable as factor * canonical" begin
        v = base!(freshvm()); set_default!(v, :u_r, 0.5)
        initialize_component!(v; verbose=false)
        @test get_initial_state(v, :u_r) ≈ 0.5
        @test get_initial_state(v, :θ) ≈ -1 * get_initial_state(v, :u_r)      # θ = -u_r
        @test get_initial_state(v, :scaled) ≈ -2 * get_initial_state(v, :u_r) # scaled = -2u_r
    end

    @testset "t is threaded into the expansion" begin
        # the formula targets the parameter :Vset (absent from the dynamics) so it cannot
        # disturb the residual; :timed = u_r * t
        tbase!(v) = (set_default!(v, :i_r, 3.0); set_default!(v, :u_i, 0.0);
                     set_default!(v, :u_r, 3.0); set_guess!(v, :P, 0.0);
                     delete_metadata!(v, :Vset, :default); v)

        v = tbase!(freshvm()); add_initformula!(v, @initformula :Vset = :timed)
        @test initialize_component(v; verbose=false, t=2.0)[:Vset] ≈ 6.0   # 3 * 2

        # no time given (t=NaN): the expanded input is unresolvable, so it errors here (unlike
        # the NWState path which skips)
        v2 = tbase!(freshvm()); add_initformula!(v2, @initformula :Vset = :timed)
        err = try; initialize_component(v2; verbose=false); catch e; e end
        @test err isa Exception
        @test occursin("depend explicitly on time", sprint(showerror, err))
    end

    @testset "default on a non-alias observable is not consumed" begin
        # :nl = u_r^2 is a genuine observable, not an alias; a default pinned on it is not a
        # formula input, and with the root :u_r missing the formula errors with the migration
        # instruction naming the roots
        v = freshvm()
        set_default!(v, :i_r, 0.5); set_default!(v, :u_i, 0.0)
        set_default!(v, :Vset, 1.0); set_guess!(v, :P, 0.0)
        set_default!(v, :nl, 4.0)   # pinned on the observable itself
        add_initformula!(v, @initformula :Vset = :nl)
        err = try; initialize_component(v; verbose=false); catch e; e end
        # `nl ~ u_r^2` is not invertible, so the value on :nl reaches nothing: the formula reads
        # :nl as the graph computes it, and with :u_r unknown the rule simply never fires
        @test err isa NetworkDynamics.ComponentInitError
        @test occursin("u_r", sprint(showerror, err))
    end

    # I1: a hand-built, non-MTK component has no aliasmap and no observable-input formulas, so
    # canonicalization is a no-op and init is unaffected.
    @testset "empty-map component is unaffected (I1)" begin
        v = VertexModel(f=(du, u, in, p, t) -> du .= .-u .+ in, g=1:1,
                        sym=[:x], insym=[:i], outsym=[:o], name=:bare)
        @test isempty(get_aliasmap(v))
        set_default!(v, :i, 0.7); set_guess!(v, :x, 0.0); set_guess!(v, :o, 0.0)
        res = initialize_component(v; verbose=false)
        @test res[:x] ≈ 0.7 && res[:o] ≈ 0.7
    end
end

####
#### Pinned observables in the full init pipeline: a PI-flavored vertex where the
#### backward-init chain runs *through* an observable. The parent-side knowledge "in steady
#### state the PI output must hold the plant" pins `y`; the child-side knowledge "my
#### integrator state follows from my output" inverts the PI equation. Neither formula
#### works without the other, and together they determine everything — no nonlinear solve.
####
@component function PinPipelineBus(; name, defaults...)
    vars = @variables begin
        x(t), [guess=0]      # integrator state
        v(t) = 1.0           # plant state
        err(t); y(t)
        i(t), [input=true]
        o(t), [output=true]
    end
    params = @parameters begin
        Kp = 20.0
        Ki = 5.0
        K = 2.0
        vref = 1.0
    end
    eqs = [
        Dt(x) ~ err
        err ~ vref - v
        y ~ Kp*err + Ki*x
        Dt(v) ~ y - K*v + i
        o ~ v
    ]
    sys = System(eqs, t, vars, params; name)
    set_mtk_defaults(sys, defaults)
end
@testset "pinned observables: init pipeline" begin
    @named _ppb = PinPipelineBus()
    PVM = VertexModel(_ppb, [:i], [:o])
    seeds = Dict(:i => 0.5, :o => 1.0)

    pin_y  = @initformula :y = :K * :v - :i          # steady state of the plant equation
    calc_x = @initformula :x = (:y - :Kp * :err) / :Ki   # PI equation solved for x

    @testset "backward flow through the pin, zero free variables" begin
        io = IOBuffer()
        state = initialize_component(PVM;
            default_overrides=seeds,
            additional_initformula=[pin_y, calc_x],
            verbose=true, io)
        out = String(take!(io))
        @test state[:x] ≈ 0.3     # (1.5 - 20*0) / 5
        @test state[:v] ≈ 1.0
        @test !haskey(state, :y)  # the pin is init-time scratch, never part of the state
        @test occursin("(obs)", out)
        @test occursin("No free variables!", out)
    end

    @testset "a wrong pin with a reader fails the residual check" begin
        bad_pin = @initformula :y = :K * :v - :i + 0.1
        @test_throws NetworkDynamics.ComponentInitError initialize_component(PVM;
            default_overrides=seeds,
            additional_initformula=[bad_pin, calc_x], verbose=false)
    end

    # Half of the chain is not half an initialization: without the writer, `:y` is not a pin,
    # so the reader's `:y` expands back through the PI equation onto its own output `:x`. This
    # is the "governor formula without the machine formula" failure, end to end.
    @testset "dropping the pin writer turns the reader into a cycle" begin
        err = try
            initialize_component(PVM; default_overrides=seeds,
                                 additional_initformula=[calc_x], verbose=false)
        catch e; e; end
        @test err isa ArgumentError
        msg = sprint(showerror, err)
        # nothing is expanded any more, so this is no longer a self-dependency: the reader's
        # input :y is computed from the very symbol it writes, so neither rule ever becomes
        # ready and the message names the cycle by naming what :y needs
        @test occursin("could not be resolved", msg)
        @test occursin(":y (computable from [:x])", msg)
    end

    @testset "a wrong unread pin trips the consistency warning" begin
        # x is seeded manually, so nothing consumes the pin; the recomputed observable
        # disagrees with the asserted value and the post-solve check names the origin
        bad_pin = @initformula :y = :K * :v - :i + 0.1
        io = IOBuffer()
        initialize_component(PVM;
            default_overrides=merge(seeds, Dict(:x => 0.3)),
            additional_initformula=[bad_pin],
            verbose=false, tol=1.0, io)   # high tol: the warning must fire on its own
        out = String(take!(io))
        @test occursin("pinned by InitFormula", out)
        @test occursin("differ from their specified values", out)
    end

    @testset "NWState path applies the chain and drops the scratch value" begin
        cfm = copy(PVM)
        add_initformula!(cfm, pin_y); add_initformula!(cfm, calc_x)
        set_default!(cfm, :i, 0.5); set_default!(cfm, :o, 1.0)
        d = NetworkDynamics._get_appropriate_dict(nothing, cfm; guess=true,
                                                  apply_formulas=true, verbose=false)
        @test d[:x] ≈ 0.3
        @test !haskey(d, :y)
    end

    @testset "the same chain as guess formulas seeds the solve without committing" begin
        # spelled as guesses, the backward chain does not eliminate the free variables —
        # it starts the nonlinear solve at (what happens to be) the exact solution. The
        # library-author pattern: back-computing guess formulas are a safe default even
        # when they might be only approximately right.
        pin_y_g  = @guessformula :y = :K * :v - :i
        calc_x_g = @guessformula :x = (:y - :Kp * :err) / :Ki
        io = IOBuffer()
        state = initialize_component(PVM;
            default_overrides=seeds,
            additional_guessformula=[pin_y_g, calc_x_g],
            verbose=true, io)
        out = String(take!(io))
        @test occursin("(obs)", out)   # marked in the guess rows
        @test occursin("NonlinearLeastSquaresProblem", out)  # x stays free, unlike initformula
        @test state[:x] ≈ 0.3 atol=1e-8
        @test !haskey(state, :y)
    end

    # :timed = u_r * t on the AliasNormBus fixture. The post-solve consistency check
    # recomputes the observable at the init-time `t`, so a time-dependent pin is verifiable
    # exactly when init ran at a concrete `t`.
    freshtimed() = begin
        v = copy(VM)
        set_default!(v, :i_r, 1.0); set_default!(v, :u_r, 1.0); set_default!(v, :u_i, 0.0)
        set_default!(v, :Vset, 1.0); set_default!(v, :P, 2.0)
        v
    end

    @testset "at t=NaN a time-dependent pin cannot be checked (no warning)" begin
        # recompute is u_r * NaN = NaN, which must read as "unverifiable", not a contradiction
        io = IOBuffer()
        initialize_component(freshtimed();
            additional_initformula=[@initformula :timed = 99.0],  # wrong, but unverifiable at t=NaN
            verbose=false, t=NaN, io)
        @test !occursin("WARNING", String(take!(io)))
    end

    @testset "at a concrete t a consistent time-dependent pin does not warn" begin
        # u_r*t at u_r=1, t=2 is 2.0, which matches the pinned 2*u_r
        io = IOBuffer()
        initialize_component(freshtimed();
            additional_initformula=[@initformula :timed = 2 * :u_r],
            verbose=false, t=2.0, io)
        @test !occursin("WARNING", String(take!(io)))
    end

    @testset "at a concrete t an inconsistent time-dependent pin warns" begin
        # pinned 2*u_r+0.5 = 2.5 disagrees with the recomputed u_r*t = 2.0 at t=2
        io = IOBuffer()
        initialize_component(freshtimed();
            additional_initformula=[@initformula :timed = 2 * :u_r + 0.5],
            verbose=false, t=2.0, io)
        out = String(take!(io))
        @test occursin("pinned by InitFormula", out)
        @test occursin("differ from their specified values", out)
    end
end

####
#### Integration test on a realistic composite: a synchronous machine with an AVR and a
#### governor, wired through a busbar. The field voltage `Efd` and mechanical power `Pm`
#### cross the machine↔AVR and machine↔governor boundaries, so each becomes an alias class
#### whose settable survivor is the control state (`avr₊Efd`, `gov₊Pm`). A machine back-init
#### formula produces them from the terminal condition; the AVR/governor back-init formulas
#### consume them. The whole point: those formulas share no *raw* symbol with the machine
#### one, yet must sort after it once canonicalization collapses the alias classes.
####
@component function GenBusBase(; name, defaults...)
    vars = @variables begin
        u_r(t)=1.0, [output=true]
        u_i(t)=0.0, [output=true]
        i_r(t), [input=true, guess=1.0]
        i_i(t), [input=true, guess=0.0]
        u_mag(t)
    end
    eqs = [
        u_mag ~ sqrt(u_r^2 + u_i^2)
    ]
    sys = System(eqs, t, vars, []; name)
    set_mtk_defaults(sys, defaults)
end
@component function GenMachine(; name, defaults...)
    vars = @variables begin
        u_r(t)=1.0, [output=true]
        u_i(t)=0.0, [output=true]
        i_r(t), [input=true, guess=1.0]
        i_i(t), [input=true, guess=0.0]
        θ(t), [guess=0.0]
        ω(t), [guess=0.0]
        Pel(t)
        Efd(t), [input=true, guess=1.0]   # field voltage, from the AVR
        Pm(t), [input=true, guess=1.0]    # mechanical power, from the governor
    end
    params = @parameters begin
        M = 1.0
        D = 0.1
    end
    eqs = [
        Pel ~ u_r*i_r + u_i*i_i
        Dt(θ) ~ ω
        Dt(ω) ~ 1/M*(Pm - D*ω + Pel)
        u_r ~ Efd*cos(θ)                  # stylized Park relation (algebraic, not an alias)
        u_i ~ Efd*sin(θ)
    ]
    sys = System(eqs, t, vars, params; name)
    set_mtk_defaults(sys, defaults)
end
@component function GenAVR(; name, defaults...)
    vars = @variables begin
        Efd(t), [output=true, guess=1.0]
        Vmeas(t), [input=true]
    end
    params = @parameters begin
        Ka = 10.0
        Vref, [guess=1.0]
    end
    eqs = [
        Dt(Efd) ~ Ka*(Vref - Vmeas) - Efd
    ]
    sys = System(eqs, t, vars, params; name)
    set_mtk_defaults(sys, defaults)
end
# With `clamped`, the output is a clamp of the state, which keeps the alias elimination from
# joining Pm to the state: the machine side then only knows an observable.
@component function GenGov(; name, clamped=false, defaults...)
    vars = @variables begin
        Pm(t), [output=true, guess=1.0]
        ω_meas(t), [input=true]
    end
    params = @parameters begin
        Kg = 5.0
        Pref, [guess=1.0]
    end
    if clamped
        clampvars = @variables begin
            x(t), [guess=1.0]
        end
        limits = @parameters begin
            Pmin = -10.0
            Pmax = 10.0
        end
        vars = [vars; clampvars]
        params = [params; limits]
        eqs = [
            Dt(x) ~ Pref - Kg*ω_meas - x
            Pm ~ max(Pmin, min(x, Pmax))
        ]
    else
        eqs = [
            Dt(Pm) ~ Pref - Kg*ω_meas - Pm
        ]
    end
    sys = System(eqs, t, vars, params; name)
    set_mtk_defaults(sys, defaults)
end
@component function GenBusModel(; name, clamped=false, defaults...)
    base = GenBusBase(; name)
    @unpack u_r, u_i, i_r, i_i, u_mag = base
    @named machine = GenMachine()
    @named avr = GenAVR()
    @named gov = GenGov(; clamped)
    eqs = [
        machine.u_r ~ u_r
        machine.u_i ~ u_i
        0 ~ i_r - machine.i_r
        0 ~ i_i - machine.i_i
        machine.Efd ~ avr.Efd     # alias class {machine₊Efd, avr₊Efd}, survivor avr₊Efd
        machine.Pm ~ gov.Pm       # alias class {machine₊Pm, gov₊Pm}, survivor gov₊Pm
        avr.Vmeas ~ u_mag
        gov.ω_meas ~ machine.ω
    ]
    sys = extend(System(eqs, t, [], []; name, systems=[machine, avr, gov]), base)
    set_mtk_defaults(sys, defaults)
end

@testset "Step 5a: machine + AVR + governor stacking" begin
    @named genbus = GenBusModel()
    GB = VertexModel(genbus, [:i_r, :i_i], [:u_r, :u_i]; verbose=false)
    am = get_aliasmap(GB)

    # Efd and Pm survive as the control states, the machine-side names are their aliases
    @test am[:machine₊Efd] == :avr₊Efd
    @test am[:machine₊Pm]  == :gov₊Pm

    # the machine back-init produces Efd/Pm/θ from the terminal condition; the controls
    # back-compute their setpoints from Efd/Pm
    fM = @initformula begin
        :machine₊Efd = sqrt(:u_r^2 + :u_i^2)
        :machine₊θ   = atan(:u_i, :u_r)
        :machine₊Pm  = -(:u_r*:i_r + :u_i*:i_i)
    end
    fA = @initformula :avr₊Vref = :avr₊Efd/:avr₊Ka + :u_mag
    fG = @initformula :gov₊Pref = :gov₊Pm + :gov₊Kg*:machine₊ω

    # clear the machine-side voltage aliases so a terminal seed is unambiguous
    seed!(v; ur=1.0, ui=0.2, ir=0.5, ii=-0.1) = begin
        foreach(s -> delete_metadata!(v, s, :default), [:u_r, :machine₊u_r, :u_i, :machine₊u_i])
        set_default!(v, :u_r, ur); set_default!(v, :u_i, ui)
        set_default!(v, :i_r, ir); set_default!(v, :i_i, ii)
        set_default!(v, :machine₊ω, 0.0)
        v
    end

    @testset "end-to-end init reproduces the hand-computed reference" begin
        v = seed!(copy(GB))
        add_initformula!(v, fM); add_initformula!(v, fA); add_initformula!(v, fG)
        s = initialize_component(v; verbose=false)
        ur, ui, ir, ii = 1.0, 0.2, 0.5, -0.1
        Efd = sqrt(ur^2 + ui^2); θ = atan(ui, ur); Pm = -(ur*ir + ui*ii)
        @test s[:avr₊Efd]  ≈ Efd
        @test s[:machine₊θ] ≈ θ
        @test s[:gov₊Pm]   ≈ Pm
        @test s[:avr₊Vref] ≈ Efd/10.0 + Efd        # Ka=10, Vmeas=u_mag=Efd
        @test s[:gov₊Pref] ≈ Pm                     # Kg=5, ω=0
        @test isapprox(s[:machine₊ω], 0.0; atol=1e-8)
    end

    # The Park relation u_r ~ Efd·cos(θ) is genuinely algebraic, not an alias — aliasing
    # handles the renamings, but this relation is enforced as a residual, which then acts as a
    # consistency check on the back-init: an inconsistent angle is caught rather than silently
    # accepted.
    @testset "wrong back-init is caught by the algebraic Park residual" begin
        fMbad = @initformula begin
            :machine₊Efd = sqrt(:u_r^2 + :u_i^2)
            :machine₊θ   = atan(:u_i, :u_r) + 0.5   # inconsistent with the seeded voltage
            :machine₊Pm  = -(:u_r*:i_r + :u_i*:i_i)
        end
        v = seed!(copy(GB))
        add_initformula!(v, fMbad); add_initformula!(v, fA); add_initformula!(v, fG)
        @test_throws NetworkDynamics.ComponentInitError initialize_component(v; verbose=false, warn=false)
    end

    # Dropping the machine formula here is *not* the cyclic-dependency case: `Efd`/`Pm` are
    # settable alias classes (the control states are their survivors), so the controls read
    # storage slots, not observables — nothing expands, and the failure is the plain
    # unresolvable input. Contrast "dropping the pin writer turns the reader into a cycle",
    # where the shared symbol is an observable and the reader's input expands onto its output.
    @testset "controls without the machine formula: unresolvable, not cyclic" begin
        v = seed!(copy(GB))
        add_initformula!(v, fA); add_initformula!(v, fG)
        err = try; initialize_component(v; verbose=false, warn=false); catch e; e; end
        @test err isa ArgumentError
        msg = sprint(showerror, err)
        @test occursin("could not be resolved: its inputs are unknown", msg)
        @test occursin("nothing computes it, provide it directly", msg)
        @test !occursin("depends on its own output", msg)
    end

    @testset "duplicate writer into one alias class via different members" begin
        v = seed!(copy(GB))
        add_initformula!(v, fM)                              # writes :machine₊Efd
        add_initformula!(v, @initformula :avr₊Efd = 1.0)     # writes the survivor directly
        add_initformula!(v, fA); add_initformula!(v, fG)
        err = try; initialize_component(v; verbose=false); catch e; e end
        @test err isa ArgumentError
        @test occursin("avr₊Efd", sprint(showerror, err))
    end

    # With the clamped governor, machine₊Pm is an observable, so the machine formula pins it.
    # A governor formula hopping on to its state consumes the pin; without one, the pin stays
    # and is the row that fixes the governor.
    @testset "constrain_obs_defaults: the pin is a row only if nothing consumes it" begin
        @named genbus_c = GenBusModel(clamped=true)
        GBc = VertexModel(genbus_c, [:i_r, :i_i], [:u_r, :u_i]; verbose=false)
        pin = canonicalize(get_aliasmap(GBc), :machine₊Pm)
        @test pin ∈ obssym(GBc)

        fGx = @initformula begin
            :gov₊x = :gov₊Pm
            :gov₊Pref = :gov₊Pm + :gov₊Kg*:machine₊ω
        end
        # the pinned observables whose constraint reaches the solve
        function obsrows(out)
            injected = match(r"additional constraints? for pinned observables? (.*)\n", out)
            dropped = match(r"drop trivial constraint on (.*)\n", out)
            syms(m) = isnothing(m) ? Symbol[] : [Symbol(r[1]) for r in eachmatch(r":([^\s,]+)", m[1])]
            setdiff(syms(injected), syms(dropped))
        end
        Pm = -(1.0*0.5 + 0.2*(-0.1))

        fMweak = @initformula weak=true begin
            :machine₊Efd = sqrt(:u_r^2 + :u_i^2)
            :machine₊θ   = atan(:u_i, :u_r)
            :machine₊Pm  = -(:u_r*:i_r + :u_i*:i_i)
        end
        # a weak pin turns into a derived value, a strong one is recovered by the obs rules
        for f in (fM, fMweak)
            io = IOBuffer()
            v = seed!(copy(GBc))
            s = initialize_component(v; additional_initformula=[f, fA, fGx],
                                     constrain_obs_defaults=true, verbose=true, io)
            out = String(take!(io))
            @test isempty(obsrows(out))
            @test occursin("No free variables!", out)
            @test s[:gov₊x] ≈ Pm

            s = initialize_component(v; additional_initformula=[f, fA],
                                     constrain_obs_defaults=true, verbose=true, io)
            @test obsrows(String(take!(io))) == [pin]
            @test s[:gov₊x] ≈ Pm
            @test s[:gov₊Pref] ≈ Pm
        end
    end

    @testset "placement invariance across subcomponent levels" begin
        # the voltage seed carried on the bus symbol vs. the machine-level alias member
        initwith(seedsym) = begin
            v = copy(GB)
            foreach(s -> delete_metadata!(v, s, :default),
                    [:u_r, :machine₊u_r, :u_i, :machine₊u_i])
            set_default!(v, seedsym, 0.9)
            set_default!(v, :u_i, 0.2); set_default!(v, :i_r, 0.5); set_default!(v, :i_i, -0.1)
            set_default!(v, :machine₊ω, 0.0)
            add_initformula!(v, fM); add_initformula!(v, fA); add_initformula!(v, fG)
            initialize_component(v; verbose=false)
        end
        a = initwith(:u_r); b = initwith(:machine₊u_r)
        @test keys(a) == keys(b)
        @test all(isapprox(a[k], b[k]; atol=1e-9) for k in keys(a))
    end
end

####
#### Alias classes *without* a settable member: two names for one observable, created by a
#### connection between two subcomponents. `producer₊out_u` is defined by a many-to-one sum,
#### so neither it nor `consumer₊inp_u` has a storage slot — the class has no settable
#### survivor and is invisible to the AliasMap today. Yet the two names are provably one
#### value (the simplifier emits an identity between them), so a pin on either of them must
#### be visible to a reader of the other: which of two interchangeable names a formula
#### happens to be written against must not decide whether the model initializes.
####
#### The class is structurally symmetric under renaming `out_u ↔ inp_u` (rename the two and
#### the equation system is isomorphic), so *neither* name is privileged — which one the
#### simplifier keeps as canonical is settled by the name tiebreak in `pick_best_alias_names`
#### / `reduce_equations`, which prefers the alphabetically (lexicographically) first name.
####
@component function ObsAliasProducer(; name, defaults...)
    vars = @variables begin
        x1(t), [guess=1]
        x2(t), [guess=1]
        out_u(t)
    end
    params = @parameters begin
        K1 = 0.5
        K2 = 0.5
        r1, [guess=1]
        r2, [guess=1]
    end
    eqs = [
        Dt(x1) ~ r1 - x1
        Dt(x2) ~ r2 - x2
        out_u ~ K1*x1 + K2*x2   # many-to-one: a pure alias of no single state
    ]
    sys = System(eqs, t, vars, params; name)
    set_mtk_defaults(sys, defaults)
end
@component function ObsAliasConsumer(; name, defaults...)
    vars = @variables begin
        y(t) = 1.0
        inp_u(t)
    end
    eqs = [
        Dt(y) ~ inp_u - 2*y     # steady state ⇔ the demand `inp_u = 2y`
    ]
    sys = System(eqs, t, vars, []; name)
    set_mtk_defaults(sys, defaults)
end
@component function ObsAliasBus(; name, defaults...)
    @named producer = ObsAliasProducer()
    @named consumer = ObsAliasConsumer()
    vars = @variables begin
        o(t), [output=true, guess=1]
    end
    eqs = [
        producer.out_u ~ consumer.inp_u   # the connection: an observable-only alias class
        o ~ consumer.y
    ]
    sys = System(eqs, t, vars, []; name, systems=[producer, consumer])
    set_mtk_defaults(sys, defaults)
end

@testset "observable-only alias class" begin
    @named _oab = ObsAliasBus()
    OAB = VertexModel(_oab, [], [:o]; verbose=false)

    # the producer's own backward knowledge: "at rest my states follow from my output"
    invert = @initformula begin
        :producer₊x1 = :producer₊out_u / (:producer₊K1 + :producer₊K2)
        :producer₊x2 = :producer₊out_u / (:producer₊K1 + :producer₊K2)
    end
    # the same demand, once per member of the class
    demand_producer_name = @initformula :producer₊out_u = 2.0 * :consumer₊y
    demand_consumer_name = @initformula :consumer₊inp_u = 2.0 * :consumer₊y

    @testset "the class is detected, with a deterministic canonical" begin
        @test obssym(OAB) == [:consumer₊inp_u, :producer₊out_u]
        @test get_aliasmap(OAB)[:producer₊out_u] == :consumer₊inp_u
    end

    @testset "the pin is one node under both names" begin
        # the rules canonicalize their own symbol lists, so which member the user wrote against
        # no longer decides whether writer and reader meet
        am = get_aliasmap(OAB)
        @test only(ResolutionRule(demand_producer_name, am).outsym) == :consumer₊inp_u
        @test only(ResolutionRule(demand_consumer_name, am).outsym) == :consumer₊inp_u
    end

    # y = 1 ⇒ demanded out_u = 2 ⇒ x1 = x2 = 2/(K1+K2) = 2 ⇒ r1 = r2 = 2, residual 0.
    reference = Dict(:producer₊x1 => 2.0, :producer₊x2 => 2.0,
                     :producer₊r1 => 2.0, :producer₊r2 => 2.0,
                     :consumer₊y  => 1.0, :o => 1.0)

    @testset "both spellings of the demand initialize identically" begin
        for demand in (demand_producer_name, demand_consumer_name)
            state = initialize_component(OAB;
                additional_initformula=[demand, invert], verbose=false)
            for (s, v) in reference
                @test state[s] ≈ v
            end
            @test !haskey(state, :producer₊out_u)   # the pin is init-time scratch
            @test !haskey(state, :consumer₊inp_u)
        end
    end

    @testset "the boundary case still works (producer output settable)" begin
        # compiled standalone, `out_u` is a real output: settable, hence a root, which is
        # why the identical formula has always resolved here
        @named _oap = ObsAliasProducer()
        P = VertexModel(_oap, [], [:out_u]; verbose=false)
        @test :out_u ∉ obssym(P)   # it is a real output here, not an observable
        state = initialize_component(P;
            default_overrides=Dict(:out_u => 2.0),
            additional_initformula=[@initformula begin
                :x1 = :out_u / (:K1 + :K2)
                :x2 = :out_u / (:K1 + :K2)
            end], verbose=false)
        @test state[:x1] ≈ 2.0 && state[:x2] ≈ 2.0
    end

    @testset "two members of the class are two writers of one node" begin
        # Both spellings write the same node, which used to be rejected structurally. It is now
        # an ordinary equal-rank collision: these two agree, so the redundancy is accepted and
        # the init is the same as with either one alone.
        state = initialize_component(OAB;
            additional_initformula=[demand_producer_name, demand_consumer_name, invert],
            verbose=false)
        @test all(state[k] ≈ v for (k, v) in reference)

        # ... and a *disagreeing* pair is caught, by value rather than by structure
        contradiction = @initformula :consumer₊inp_u = 3.0 * :consumer₊y
        err = try
            initialize_component(OAB;
                additional_initformula=[demand_producer_name, contradiction, invert],
                verbose=false)
        catch e; e end
        @test err isa ArgumentError
        @test occursin("consumer₊inp_u", sprint(showerror, err))
    end
end

@testset "formula folded onto itself by an alias" begin
    # `y ~ x` makes y an alias of the state, so `x = f(y)` reads its own output
    function selfref(rhs; name, kw...)
        @variables x(t) y(t) out(t) [output=true] u(t) [input=true]
        sys = System([Dt(x) ~ u - x, y ~ x, out ~ 2x], t; name)
        set_initf(sys, x => rhs(y); kw...)
    end
    function init(rhs; x=nothing, kw...)
        v = VertexModel(selfref(rhs; name=:s, kw...), [:u], [:out])
        set_default!(v, :u, 2.0)
        isnothing(x) || set_default!(v, :x, x)
        initialize_component(v; verbose=false)
    end

    @test get_aliasmap(VertexModel(selfref(identity; name=:s), [:u], [:out])) == Dict(:y => :x)
    @test init(identity; x=2.0)[:x] == 2.0
    @test_throws r"Inconsistent" init(y -> 2y; x=2.0)
    @test init(y -> 2y; x=2.0, weak=true)[:x] == 2.0
    @test_throws r"could not be resolved" init(identity; x=nothing)
end

@testset "MTK metadata on an eliminated alias lands on the canonical symbol" begin
    function aliased(; name)
        @variables x(t) y(t)=3.0 [guess=1.5, description="alias"] out(t) [output=true] u(t) [input=true]
        System([Dt(x) ~ u - x, y ~ x, out ~ 2x], t; name)
    end
    v = VertexModel(aliased(name=:s), [:u], [:out])
    @test get_aliasmap(v) == Dict(:y => :x)
    @test get_default(v, :x) == 3.0
    @test get_guess(v, :x) == 1.5
    @test get_default(v, :y) == 3.0
    @test !has_default(v, :out)
    @test get_metadata(v, :y, :description) == "alias"
end

@testset "symbolic indexing through aliases" begin
    @component function AliasVertex(; name)
        @variables begin
            x(t)=1
            i(t), [input=true]
            o(t), [output=true]
            xa(t)
            pa(t)
            oa(t)
        end
        @parameters K=2
        System([Dt(x) ~ -K*x + i, o ~ x^2, xa ~ x, pa ~ K, oa ~ o], t; name)
    end
    v = VertexModel(AliasVertex(; name=:av), [:i], [:o])
    @test get_aliasmap(v) == AliasMap(:xa => :x, :oa => :o)
    # MTK does not record parameter aliases, pass one by hand to cover that path as well
    v = VertexModel(v; aliasmap=AliasMap(:xa => :x, :oa => :o, :pa => :K))

    edge = EdgeModel(g=AntiSymmetric((y, u_s, u_d, p, t) -> y .= u_d .- u_s), outsym=[:y], insym=[:o])
    nw = Network(path_graph(2), v, edge)
    xa, pa, oa = VIndex(1, :xa), VIndex(1, :pa), VIndex(1, :oa)

    # aliases of states and parameters classify as their slot, but stay observables as well
    @test SII.is_variable(nw, xa)
    @test SII.variable_index(nw, xa) == SII.variable_index(nw, VIndex(1, :x))
    @test SII.is_parameter(nw, pa)
    @test SII.parameter_index(nw, pa) == SII.parameter_index(nw, VIndex(1, :K))
    @test SII.is_observed(nw, xa) && SII.is_observed(nw, pa)
    @test xa ∉ SII.variable_symbols(nw)
    @test pa ∉ SII.parameter_symbols(nw)
    # an output alias is only an observable
    @test !SII.is_variable(nw, oa) && SII.is_observed(nw, oa)

    s = NWState(nw)
    s[xa] = 3.0
    @test s[VIndex(1, :x)] == 3.0
    s[pa] = 5.0
    @test s.p[VIndex(1, :K)] == 5.0
    @test s[oa] == 9.0

    # reading state and parameter aliases skips the buffer fill
    outbuf() = NetworkDynamics.PreallocationTools.get_tmp(nw.caches.output, Float64)
    @test SII.observed(nw, [xa, pa])(uflat(s), pflat(s), 0.0) == [3.0, 5.0]
    @test all(isnan, outbuf())
end
