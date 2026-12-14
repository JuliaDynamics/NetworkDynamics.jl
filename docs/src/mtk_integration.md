# ModelingToolkit Integration

NetworkDynamics.jl is compatible with [`ModelingToolkit.jl`](https://github.com/SciML/ModelingToolkit.jl) (MTK).
The general idea is to use MTK to define *component models* (i.e. edge and vertex dynamics)
which are then connected on network scale using NetworkDynamics.

!!! note "On ModelingToolkit and ModelingToolkitBase"
    End of 2024 the [SciML Steering Council announced](https://discourse.julialang.org/t/modelingtoolkit-v11-library-split-and-licensing-community-feedback-requested/134396) that going forward MTK will be AGPL licensed while MTKBase remains MIT licensed.
    To avoid a dependency on MTK, ND.jl implements its own simplification pipeline which only depends on MTKBase. The `mtkcompile` keyword on `VertexModel`/`EdgeModel` lets you switch and compare the simplification backend. `mtkcompile=true` requires `using ModelingToolkit`, otherwise the constructor throws an error.

The main entry point for this interop are the constructors
```julia
VertexModel(::System, inputs, outputs)
EdgeModel(::System, srcin, dstin, [srcout], dstout)
```
whose docstrings can be found in the [Component Models with MTK](@ref) section in the API.

These constructors will:
- transform the states marked as input to parameters and simplify the system,
- generate the `f` and `g` functions,
- generate code for observables,
- port all supported [Metadata](@ref) from MTK symbols to component symbols and
- output a `Vertex-`/`EdgeModel` function compatible with NetworkDynamics.jl.

The main usecase for this feature is when you want to build relatively complex
component models but interconnect them in a very homogeneous way (i.e. having the
same output/input pairings in the whole system).

In theory, you can achieve everything you want to do with plain MTK. The idea of
combining the two is, that NetworkDynamics offers *far less flexibility* when it
comes to interconnection of subsystems on the network level. This might allow ND
to exploit more knowledge of the structure without very expensive operations such
as tearing of thousands of equations.

!!! warning
    ModelingToolkit is a fast paced library with lots of functionality and ever
    growing complexity. As such the provided interface is somewhat experimental.
    Some features of MTK are straight up unsupported, for example events within
    models or delay differential equations.

## RC-Circuit Example
In good [MTK tradition](https://docs.sciml.ai/ModelingToolkit/stable/tutorials/acausal_components/), this feature will be explained along a simple RC circuit example.
The [Gas Network Example](@ref gas-example) or [Initialization Tutorial](@ref init-tutorial) also showcase the MTK constructors.

The system to model is 2 node, 1 edge network. The node output states are the voltage (to ground), the edge output states are the currents at both ends.
```

ideal v source      Resistor     Capacitor
            v1 o─←────MMM────→─o v2
               │               ┴
              (↗)              ┬
               │               │
               ⏚               ⏚
```
Obviously there is no need in modeling such a small system using NetworkDynamics, however
the method extends quite easily to construct large electrical networks reusing the same
fundamental building blocks.

```@example mtk
using NetworkDynamics
using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D
using OrdinaryDiffEqTsit5
using CairoMakie
```

All our components have "terminals", which have a voltage and current. We don't use the `@connector` from MTK here because our pins mark the interface towards the network and do not follow the MTK connector semantics.

```@example mtk
@component function NWTerminal(; name, defaults...)
    vars = @variables begin
        v(t), [description="Voltage at node"]
        i(t), [description="Current flowing into node"]
    end
    sys = System(Equation[], t, vars, []; name)
    set_mtk_defaults(sys, defaults)
end
nothing #hide
```

An ideal voltage source is just a model which pins its output voltage to a fixed parameter.
The source ejects whatever current is necessary. We introduce another variable `i(t)`
to "capture" this current. This variable will be removed during structural simplify, but will
be available for plotting through the [Observables](@ref) mechanism.
The `VertexModel` can be generated from a `System` by providing names of the input and output states:

```@example mtk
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
vs_vertex = VertexModel(vs, [:p₊i], [:p₊v]; vidx=1)
```

A capacitor is a slightly more complicated model. Its voltage is defined as a differential
equation based on the inflowing current.

```@example mtk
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
cap_vertex = VertexModel(cap, [:p₊i], [:p₊v], vidx=2)
```

For the resistor we need two pins, one for the `src` and one for the `dst` side.
The equations are straightforward.

```@example mtk
@component function Resistor(; name, defaults...)
    @named src = NWTerminal()
    @named dst = NWTerminal()
    params = @parameters begin
        R = 1.0
    end
    eqs = [
        dst.i ~ (src.v - dst.v)/R
        src.i ~ -dst.i
    ]
    sys = System(eqs, t, [], params; name, systems=[src, dst])
    set_mtk_defaults(sys, defaults)
end
@named resistor = Resistor()
resistor_edge = EdgeModel(resistor, [:src₊v], [:dst₊v], [:src₊i], [:dst₊i]; src=:vs, dst=:cap)
```

Having all those components defined, we can build the network. We don't need to provide a graph
object here because we specified the placement in the graph on a per component basis.

```@example mtk
nw = Network([vs_vertex, cap_vertex], [resistor_edge])
```

We can see, that NetworkDynamics internally is able to reduce all of the "output" states. We end up with a plain ODE of a single state.

Now we can simulate the system. For that we generate the `u0` object. Since the metadata (such as default values) was automatically transferred, we can straight away construct the `ODEProblem`
and solve the system.

```@example mtk
u0 = NWState(nw) # generate state based on default values
prob = ODEProblem(nw, u0, (0, 10.0))
sol = solve(prob, Tsit5())

# plot the solution
fig, ax1, p = plot(sol; idxs=VIndex(:cap, :p₊v), label="Capacitor Voltage");
axislegend(ax1)
ax2 = Axis(fig[2,1])
plot!(ax2, sol; idxs=VIndex(:vs, :i), label="Current produced by ideal v source")
axislegend(ax2)
fig # hide
```

## Fully Implicit Outputs
When working with MTK systems in NetworkDynamics, you may encounter situations where
your desired output variables don't explicitly appear in the equations. This creates **fully
implicit outputs** - variables that are determined by the system's constraints but aren't
directly computed.

!!! tip "tl;dr"
    Introduce "fake" dependencies to your input-forcing equations `0 ~ in + implicit_output(y)`.
    Which is mathematically equivalent to `0 ~ in` but helps MTK to reason about dependencies.

Consider a system with a fully implicit output:
```
   u┌───────┐y
  ─→┤ 0 ~ u ├→─
    └───────┘
```
Here, $y$ does not appear in the equations at all. In general, that doesn't make too much sense.
During simplification, MTK will potentially get rid of the equation as it does not contribute to the system's state.

However, in NetworkDynamics, we're always dealing with **open loop models** on the equation level, which is not exactly what MTK was made for.
If you build a closed loop between a subsystem A which **has input forcing** (input appears in constraint) and a subsystem
B which has **input feed forward**, the resulting system can be solved:
```
    (system with input forcing)
          ua┌─────────┐ya
        ┌──→┤  0 ~ ua ├→──┐
        │   └─────────┘   │
        │ yb┌─────────┐ub │
        └──←┤ yb ~ ub ├←──┘
            └─────────┘
(system with input feed forward)
```

Since MTK does not know about the closed loop (which is only introduced on the NetworkDynamics level once we leave the equation based domain) we need to help MTK to figure out those dependencies.
We can do so by introducing "fake" dependencies using [`implicit_output`](@ref).
This function is defined as
```julia
implicit_output(x) = 0
Symbolics.@register_symbolic implicit_output(x)
```
which makes it numerically equivalent to zero (no effect on the simulation) but is
opaque to the Symbolic Simplification.

Alternatively, instead of manually adding `implicit_output` to equations, you can use the
`assume_io_coupling=true` flag in the `VertexModel` and `EdgeModel` constructors to automatically
insert these dependencies for all inputs.

### Example

Consider a "Kirchhoff Node" between multiple resistors:
- the currents through the resistors directly depend on the voltage output of the node (input feed forward) and
- the Kirchhoff node requires the sum of all inflowing currents to be zero (input forcing).

We can model this type of node like this:
```@example mtk
@component function KirchhoffNode(; name, defaults...)
    vars = @variables begin
        v(t), [description="Node voltage", output=true]
        i_sum(t), [description="Sum of incoming currents", input=true]
    end
    eqs = [
        0 ~ i_sum + implicit_output(v)  # Kirchhoff's current law
    ]
    sys = System(eqs, t, vars, []; name)
    set_mtk_defaults(sys, defaults)
end
@named kirchhoff = KirchhoffNode()
VertexModel(kirchhoff, [:i_sum], [:v])
```
where we "trick" MTK into believing that the input forcing equation depends on the output too.

Alternatively, you could achieve the same result without manually adding `implicit_output` by using:
```@example mtk
VertexModel(kirchhoff, [:i_sum], [:v], assume_io_coupling=true)
nothing # hide
```

!!! note "Be careful with non-feed-forward edges"
    Using `implicit_output` and `assume_io_coupling` **assumes** that there is some direct feedback mechanism $input = f(output)$.
    That is not always the case!
    For example, consider a node model with a current balance $0 = i_{edge} + i_{node}$ in a small electrical network where the edge itself is modeled as an inductance.
    In that case, both currents are defined by differential equations and thus smooth.
    You *cannot* fulfill this constraint by changing the voltage.
    In those scenarios, you'd need to introduce a capacitor to ground at the node model, relaxing the constraint to something like $C\,\frac{d}{dt}v_{node} = i_{edge} + i_{node}$.

## Register Postprocessing Functions
MTK models are "composite" by design, i.e. your toplevel model might consist of multiple internal components.
Sometimes, you want to specify behavior of the **encapsulating model** on a subcomponent level.
For that, NetworkDynamics provides the [`ComponentPostprocessing`](@ref) metadata mechanism.

Let's say you want to implement an integrator with anti windup
```asciiart
              __ outMax
             /
        ╭─────╮
     in │  K  │ out
    ╶───┤╶───╴├────╴
        │ s T │
        ╰─────╯
outMin __/
```

We could try to implement this using `ifelse`  functions, but the proper way is to do it with callbacks.
Since NetworkDynamics cannot understand events defined within MTK models, we need to attach the callbacks on the component level.
That's annoying, because the building block might appear in lots of different models.
To work around this shortcoming, ND.jl allows you to define postprocessing functions, which will be called on every model which makes use of the subsystem.

In our model, we add two "internal" parameters, to indicate if the system is in lower or upper saturation.
Depending on the saturation state, the integrator is "disabled".
The model definition looks like this. The important part is the `setmetadata` call at the end.

```@example mtk
# K: gain, T: time constant, outMin/outMax: lower and upper limit
@component function LimitedIntegrator(; name, K, T, outMin, outMax, guess=0, defaults...)
    params = @parameters begin
        _callback_sat_max = 0
        _callback_sat_min = 0
    end
    vars = @variables begin
        in(t), [description="Input signal", input=true]
        out(t), [guess=guess, description="limited integrator output state", output=true]
        min(t), [description="Lower limit"]
        max(t), [description="Upper limit"]
        forcing(t)
    end
    eqs = [
        min ~ outMin
        max ~ outMax
        forcing ~ K*in
        T*D(out) ~ (1 - _callback_sat_max - _callback_sat_min) * forcing
    ]
    sys = System(eqs, t, vars, params; name)
    sys = setmetadata(sys, ComponentPostprocessing, attach_limint_callback!)
    set_mtk_defaults(sys, defaults)
end
nothing #hide
```

The callback to generate is split in three separate conditions:
- if `out - max` registers an upcrossing, enter upper saturation
- if `-out + min` registers an upcrossing, enter lower saturation
- if currently in saturation, check for zero crossings in `forcing`, if in upper saturation and
forcing turns negative, unsaturate. If in lower saturation and forcing turns positive unsaturate.

The function below generates such a callback for the component at a given namespace:

```@example mtk
function attach_limint_callback!(cf, namespace)
    # generate the required symbols based on the namespace
    min = Symbol(namespace, "₊min")
    max = Symbol(namespace, "₊max")
    out = Symbol(namespace, "₊out")
    forcing = Symbol(namespace, "₊forcing")
    satmax = Symbol(namespace, "₊_callback_sat_max")
    satmin = Symbol(namespace, "₊_callback_sat_min")

    condition = ComponentCondition([min, max, out, forcing, satmax, satmin]) do _out, u, _
        insatmax = !iszero(u[satmax])
        insatmin = !iszero(u[satmin])

        upcrossing_max =  u[out] - u[max]
        upcrossing_min = -u[out] + u[min]

        # enable upper saturation
        _out[1] = insatmax ? Inf : upcrossing_max
        # enable lower saturation
        _out[2] = insatmin ? Inf : upcrossing_min
        if insatmax || insatmin
            # when in saturation, check for zero crossing of forcing
            _out[3] = u[forcing]
        else
            _out[3] = Inf
        end
    end

    # A single affect handles all three conditions. `event_signs[i]` tells us for each
    # condition output `i` whether it crossed and in which direction: `0` no crossing,
    # `+1` upcrossing, `-1` downcrossing.
    affect = ComponentAffect([satmax, satmin]) do u, event_signs, ctx
        if event_signs[1] > 0 # upper saturation upcrossing
            println("$namespace: /⎺ reached upper saturation at $(round(ctx.t, digits=4))s")
            u[satmax] = 1.0
            u[satmin] = 0.0
        end
        if event_signs[2] > 0 # lower saturation upcrossing
            println("$namespace: \\_ reached lower saturation at $(round(ctx.t, digits=4))s")
            u[satmax] = 0.0
            u[satmin] = 1.0
        end
        if event_signs[3] > 0
            # forcing went from negative to positive, i.e. we leave lower saturation
            insatmin = !iszero(u[satmin])
            if insatmin
                println("$namespace: _/ left lower saturation at $(round(ctx.t, digits=4))s")
                u[satmin] = 0.0
            end
        elseif event_signs[3] < 0
            # forcing went from positive to negative, i.e. we leave upper saturation
            insatmax = !iszero(u[satmax])
            if insatmax
                println("$namespace: ⎺\\ left upper saturation at $(round(ctx.t, digits=4))s")
                u[satmax] = 0.0
            end
        end
    end

    cb = VectorContinuousComponentCallback(condition, affect, 3)

    # finally add callback to component
    NetworkDynamics.add_callback!(cf, cb)
end
nothing #hide
```
!!! warning
    Even though fairly complex, the above function is a simplified example which may have performance problems
    and does not add "safety" discrete callbacks. Under discrete jumps, the zero crossing might be skipped so
    it is good practice to add additional discrete callbacks to detect those cases (i.e. check if `out >= max + 1e-10`).
    You'll find a "proper" version of the saturated integrator in the PowerDynamics.jl Library, feel free
    to copy the code from there.

With the definition above, we can create a model which uses the limited integrator:
```@example mtk
@component function ComponentWithLimInt(; name, defaults...)
    @named int = LimitedIntegrator(K=1, T=1, outMin=-1, outMax=1)
    vars = @variables begin
        out(t)
        in(t)
    end
    eqs = [
        int.in ~ in
        out ~ int.out
    ]
    sys = System(eqs, t, vars, []; name, systems=[int])
    set_mtk_defaults(sys, defaults)
end

@named testcomp = ComponentWithLimInt()
nothing #hide
```
When we build this (useless) vertex model
```@example mtk
vm = VertexModel(testcomp, [:in], [:out])
```
we see the callback was generated and attached automatically.

## Model Caching

Building a network from MTK models takes time in two places. Constructing the `System` of a
component can already be slow for large hierarchical models. Turning that system into a
`VertexModel` or `EdgeModel` then simplifies it and generates code. In a network with many
similar components most of this work repeats, so NetworkDynamics can cache both steps. The cache
is off by default:

```@example mtk
NetworkDynamics.set_mtk_cache!(:on)
nothing #hide
```

The **compile cache** works for every MTK model. A `VertexModel` or `EdgeModel` built from a
`System` with the same structure as an earlier one reuses the generated functions and
equations. Defaults, guesses and other metadata are still read from the new system, so systems
which only differ in their parameter values share one compilation.

The **component cache** works for constructors defined with
[`@cached_component`](@ref NetworkDynamics.@cached_component) instead of `@component`. Such a
constructor builds its `System` only once for each value of the keyword arguments in its
signature, and later calls reuse it with their own name and defaults. Here, only whether `T` is
zero changes the structure of the model, which the `@structural` line tells the cache:

```@example mtk
@cached_component function LagNode(; name, T=1.0)
    @structural iszero(T)
    @variables u(t) [input=true] y(t) [output=true]
    if iszero(T)
        System([y ~ u], t; name)
    else
        @parameters T = T
        System([D(y) ~ (u - y) / T], t; name)
    end
end
nothing #hide
```

Ten nodes with different time constants then share one system and one compiled model:

```@example mtk
vms = [VertexModel(LagNode(; name=Symbol(:lag, i), T=0.1i), [:u], [:y]) for i in 1:10]
NetworkDynamics.mtk_cache_stats()
```

A cached system is shared by every call which hits it, so the body of a cached component has to
follow a few rules. It must not depend on anything but its keyword arguments, and arguments
projected by `@structural` must not be used in any other way, except as the default of a symbol
with the same name (like `T` above). Global settings a body reads can be
made part of the cache key with [`NetworkDynamics.register_cache_context!`](@ref). The
docstring of [`@cached_component`](@ref NetworkDynamics.@cached_component) lists all rules.

Breaking one of them makes a hit return a wrong model without any error. The `:check` mode
catches that: it rebuilds every hit from scratch and errors if the result differs from the
cached one. It is slow, but a good setting for a test suite. A single call can also choose its
mode with the `cache` keyword, e.g. `LagNode(; name=:lag, T=0.5, cache=:check)`.

```@example mtk
NetworkDynamics.set_mtk_cache!(:off) #hide
nothing #hide
```

```@docs; canonical=false
NetworkDynamics.with_mtk_cache
```
