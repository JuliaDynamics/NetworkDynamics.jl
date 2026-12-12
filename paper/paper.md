---
title: 'NetworkDynamics.jl: A Toolbox for Modeling Differential-Algebraic Systems on Graphs'
tags:
  - Julia
  - dynamical systems
  - complex networks
  - differential-algebraic equations
  - equation-based modeling
authors:
  - name: Hans Würfel
    orcid: 0000-0003-2431-5480
    affiliation: 1
  - name: Frank Hellmann
    orcid: 0000-0001-5635-4949
    affiliation: 1
affiliations:
  - name: Potsdam Institute for Climate Impact Research, Germany
    index: 1
    ror: 03e8s1d88
date: 12 December 2026
bibliography: paper.bib
---

# Summary

Many systems in science and engineering are networks of interacting units: generators and loads connected by power lines, pipes meeting at junctions, neurons coupled through synapses.
NetworkDynamics.jl is a Julia [@bezanson2017julia] package which lets users model this kind of system by explicitly disentangling component dynamics from topology.
Each vertex and each edge of a graph gets its own local dynamics, either as a plain Julia function or symbolically through ModelingToolkit [@ma2021modelingtoolkit], as long as it respects a fixed interface towards its neighbors.
From such a description the package builds the right-hand side of the whole network in a form that is fast to evaluate.
Components of the same kind are grouped and evaluated together, on a single core, several threads or on a GPU.
The result plugs into the solvers and analysis tools of the SciML ecosystem [@rackauckas2017differentialequations].
Despite this internal reorganization, states, parameters, events and initial conditions are still addressed the way the model was written, by component and by name, before, during and after a simulation.

An earlier version was described in @lindner2021networkdynamics; this paper covers the ground-up rewrite, first released in 2024, that reached version 1.0 in 2026.

# Statement of Need

Realistic network models are heterogeneous in both the kind and the complexity of their components.
A power grid, for example, contains machines, inverters, loads and controllers of many kinds, ranging from simple algebraic relations to complicated differential-algebraic equation (DAE) systems with events.

There are two common ways of building such a model.
A hand-written right-hand side can be made fast, but the model disappears into index arithmetic and the equations are tied to one particular network.
Every change to the set of components or the topology is error-prone.
Composing the whole network in an equation-based modeling tool keeps the model readable, but the cost of processing and compiling it grows with the size of the network, even if it consists of only a few distinct component types.

The right-hand side is only half of the problem.
A simulation also has to start from a consistent state of the DAE, usually a steady state.
In practice, the desired steady state is specified only at the network level, as voltages or pressures at the nodes and the flows between them, while the internal states and setpoints of the devices that produce it are unknown.

NetworkDynamics.jl is built to address these concerns: the model is written component by component, the computation is organized by component type, and initialization is split along the interface into one independent problem per component.

The target audience are researchers in complex systems and energy systems who need to simulate and analyze heterogeneous dynamical networks, and developers of domain-specific tools who want a general network backend.

# State of the Field

Equation-based modeling systems such as ModelingToolkit [@ma2021modelingtoolkit] and Modelica [@fritzson2020openmodelica] allow arbitrary component equations, DAEs and global initialization, but they handle the structurally homogeneous network connections the same way they treat arbitrary dependencies between equations.
Domain-specific simulators do exploit the network structure, for example The Virtual Brain [@sanzleon2013tvb] in neuroscience or PowerSimulationsDynamics.jl [@lara2023powersimulationsdynamics] and ANDES [@cui2021andes] in power systems.
Their models, including user-defined ones, have to fit the formalism of that one domain, such as a neural mass model or a power system device.

The closest relative in Julia is GraphDynamics.jl [@graphdynamics], developed as the numerical backend of Neuroblox.
It also partitions a graph of subsystems by type for type-stable loops and implements symbolic indexing, but it does not support mass-matrix DAEs, GPU execution, initialization from an operating point or symbolic model definitions.

NetworkDynamics.jl builds on ModelingToolkit and SymbolicIndexingInterface [@symbolicindexinginterface] rather than contributing to them because its compilation strategy differs from theirs.
Symbolic modeling is used on the component level, where ModelingToolkit is strong, while the interconnection on the graph is assembled numerically.

# Software Design

Every component has to fit a fixed interface towards the network.
In exchange, the inside of a component is up to the user, the package is free to reorganize the computation, and the user never has to leave the terms in which the model was written.

## The Interface

A vertex or edge model is a DAE with inputs $i$ and outputs $y$,
$$M
\dot{x} = f(x, i, p, t), \qquad y = g(x, [i,]\, p, t),
$$
with states $x$, parameters $p$ and a possibly singular mass matrix $M$.
While edges allow direct feed-forward of inputs in their output equation, vertices do not.
The graph defines what the inputs are (\autoref{fig:coupling}).
An edge receives the outputs of the two vertices it connects and returns one output for each end.
A vertex receives the sum, or another aggregate, of the outputs that its incident edges direct at it.
Vertex outputs play the role of potentials and edge outputs the role of flows, for example voltages and currents or pressures and mass flows.

![The coupling model.
Vertex outputs (blue) are the inputs of the incident edges; edge outputs (orange) are aggregated at each vertex and form its input.\label{fig:coupling}](figures/coupling.pdf)

Beyond that, a component carries local metadata such as names, initial values, initialization rules and events, which change states and parameters of the component at discrete instants.
Every vertex and edge may use a different model, and because the interface is the same everywhere, a component model can be reused on any graph and combined with any other.
As a small extension, a component may declare external inputs, named states of arbitrary other components, which covers controllers that measure at a remote location.

The interface is also the limit of the approach, since a vertex only sees the aggregate of its incident edges and cannot tell them apart.

## Batched Evaluation and Access by Name

`Network(graph, vertexmodels, edgemodels)` turns the description into one function `nw(du, u, p, t)`.
Components with identical functions and dimensions are grouped into batches, and all states and parameters are laid out in flat vectors.
The right-hand side is a loop over batches, so a network with thousands of components of a handful of kinds is evaluated type-stable and without allocations, sequentially, multithreaded or as a KernelAbstractions kernel on GPUs.

A symbolic component is defined acausally as a ModelingToolkit system together with the names of its inputs and outputs.
NetworkDynamics.jl reduces it with its own simplification pipeline, which uses the input–output structure to decide which variables to eliminate, and generates $f$ and $g$.
Simplification and code generation run for every component and dominate the time it takes to build a large network.
An optional cache reuses the result for models with the same structure, which makes every further component of a kind cheap, though not free.
The price of confining the symbolic pipeline within the components is that simplification stops at the component boundary.
A constraint that can only be satisfied through the network is not detected at build time but fails at initialization.

Through SymbolicIndexingInterface every state, parameter, input, output and observable is addressed by component and name, on networks, integrators and solutions alike: `VIndex(4, :ω)` is the state `ω` of vertex 4.
Variables that symbolic simplification eliminated are reconstructed on demand as observables and can be read and plotted like states.
Callbacks are written against the symbols of one component, and those of the same kind are combined into a single solver callback for the whole network.

## Initialization

Given an operating point of the network, the inputs and outputs of a component are held fixed, and a small nonlinear problem determines the internal states and those parameters without a given default.
In addition, the sub-models of a symbolic component, say a machine, an exciter and a governor, can each carry their own explicit initialization formulas.
When they are combined, the formulas chain across the sub-models, and often determine all unknown states and parameters without a nonlinear solve.

# Research Impact Statement

NetworkDynamics.jl has been developed in public since 2019 and has had over 60 tagged releases.
It is used by groups independent of its developers.
Rodgers, Tiňo and Johnson simulated Kuramoto dynamics on the *C.
elegans* connectome and other directed networks with it [@rodgers2023influence; @rodgers2023strong], @diazguilera2024kuramoto mapped the attractors of Kuramoto rings with excitatory and inhibitory couplings, @gupta2022modular at Microsoft generated training data for learned simulators, and @ishii2026degree simulated noise-induced escape in networks of bistable elements.
Trusscillator [@kovacs2021trusscillator], a fabrication tool from the Hasso Plattner Institute, ran its truss simulation on NetworkDynamics.jl, and The Virtual Brain Ontology [@martin2025tvbo] generates NetworkDynamics.jl code as one of its simulation targets.
Through PowerDynamics.jl [@plietzsch2022powerdynamics; @powerdynamics], the current version is used at the University of Manchester to study equilibria of current-limited grid-forming inverters [@lin2026equilibrium] and at Fraunhofer IEE, who presented small-signal analysis based on automatic differentiation at IEEE PES ISGT Europe 2026.
Around fifty public repositories on GitHub import the package, about twenty of them from outside the developer groups.

Within the authors' groups and collaborations the package is used in two ways.
First, it is the backend of PowerDynamics.jl, which the authors develop alongside it; power grid dynamics is the main focus of the project that funds both packages.
Power grid research on this stack includes synthetic grid models [@buttner2023synthetic], solitary states [@niehues2024resonant], fault-ride-through prediction with machine learning [@nauck2026frt] and experimentally validated reduced-order inverter models [@wurfel2023reducedorder].
Second, it is used directly: in a collaboration with Fraunhofer IEG Cottbus it served to quantify the linepack storage potential of hydrogen networks [@herrmann2026linepack] and is being used to optimize controls of district heating grids.

# AI Usage Disclosure

Before mid-2026, generative AI played a minor role: GitHub Copilot for code completion and ChatGPT for occasional questions.
Since then, development has made increasing use of Claude Code with Anthropic's Claude Opus (4.x and 5.x) and Claude Fable (5.x) models, to discuss designs and to write and refactor code, tests and documentation.
The authors reviewed, edited and tested all AI-assisted changes before merging them.
The structure, arguments and content of this paper were set by the authors; Claude Code was used to draft and revise the text under their direction.

# Acknowledgements

The rewrite of NetworkDynamics.jl was funded by the German Federal Ministry for Economic Affairs and Energy (BMWE, formerly BMWK) within the OpPoDyn project (FKZ 03EI1071A).
We thank Michael Lindner, who led the development of the earlier versions, and the other authors of @lindner2021networkdynamics, as well as everyone who contributed code, issues and feedback.

# References
