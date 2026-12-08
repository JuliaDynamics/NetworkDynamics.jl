# API

The following functions are designed for public use.

## Network Construction API
```@docs
Network
get_graph
dim(::Network)
pdim(::Network)
```

## Component Models
```@docs
VertexModel()
EdgeModel()
LoopbackConnection
```

## Component Models with MTK
```@docs
VertexModel(::ModelingToolkitBase.System, ::Any, ::Any)
EdgeModel(::ModelingToolkitBase.System, ::Any, ::Any, ::Any, ::Any)
EdgeModel(::ModelingToolkitBase.System, ::Any, ::Any, ::Any)
ComponentPostprocessing
NetworkDynamics.with_mtk_cache
NetworkDynamics.set_mtk_cache!
NetworkDynamics.wipe_mtk_cache!
NetworkDynamics.register_cache_context!
NetworkDynamics.mtk_cache_stats
NetworkDynamics.mtk_cache_mode
@cached_component
```

### Output Function Helpers/Wrappers
```@docs
StateMask
Symmetric
AntiSymmetric
Directed
Fiducial
```

### Accessors for Component Properties
```@docs
fftype
dim(::NetworkDynamics.ComponentModel)
sym
outdim
outsym
pdim(::NetworkDynamics.ComponentModel)
psym
obssym
hasinsym
insym
hasindim
indim
```

### `FeedForwardType`-Traits
```@docs
FeedForwardType
PureFeedForward
FeedForward
NoFeedForward
PureStateMap
```

## Symbolic Indexing API
### Network Parameter Object
```@docs
NWParameter
NWParameter(::Network)
NWParameter(::NWParameter)
NWParameter(::NWState)
NWParameter(::SciMLBase.DEIntegrator)
NWParameter(::SciMLBase.ODEProblem)
pflat
parameter_symbols
```

### Network State Object
```@docs
NWState
NWState(::Network)
NWState(::NWState)
NWState(::NWParameter, ::AbstractVector)
NWState(::SciMLBase.DEIntegrator)
NWState(::SciMLBase.ODEProblem)
uflat
variable_symbols
```

### Symbolic Indices
```@docs
VIndex
EIndex
ParamIdx
StateIdx
@obsex
```
Retained for backward compatibility:
```@docs
VPIndex
EPIndex
```

### Index generators
```@docs
generate_indices
vidxs
eidxs
vpidxs
epidxs
FilteringProxy
```

## Metadata API
### Component Metadata API
```@docs
metadata
has_metadata(::NetworkDynamics.ComponentModel, ::Symbol)
get_metadata(::NetworkDynamics.ComponentModel, ::Symbol)
set_metadata!(::NetworkDynamics.ComponentModel, ::Symbol, ::Any)
delete_metadata!(::NetworkDynamics.ComponentModel, ::Symbol)
has_graphelement
get_graphelement
set_graphelement!
has_position
get_position
set_position!
has_marker
get_marker
set_marker!
```
### Per-Symbol Metadata API
```@docs
symmetadata
get_metadata(::NetworkDynamics.ComponentModel, ::Symbol, ::Symbol)
has_metadata(::NetworkDynamics.ComponentModel, ::Symbol, ::Symbol)
set_metadata!(::NetworkDynamics.ComponentModel, ::Symbol, ::Symbol, ::Any)
delete_metadata!(::NetworkDynamics.ComponentModel, ::Symbol, ::Symbol)
strip_metadata!
has_default
get_default
set_default!
delete_default!
strip_defaults!
has_guess
get_guess
set_guess!
delete_guess!
strip_guesses!
has_init
get_init
set_init!
delete_init!
strip_inits!
NetworkDynamics.delete_init_snapshot!
NetworkDynamics.writeback_style
NetworkDynamics.set_writeback_style!
NetworkDynamics.delete_writeback_style!
has_bounds
get_bounds
set_bounds!
delete_bounds!
strip_bounds!
has_default_from
get_default_from
set_default_from!
delete_default_from!
strip_default_from!
set_defaults!
set_interface_defaults!
get_defaults_dict
get_guesses_dict
get_bounds_dict
get_inits_dict
free_u
free_p
```

### Metadata and Inspection Utils
```@docs
dump_state
dump_initial_state
get_initial_state
describe_vertices
describe_edges
```

## Initialization
```@docs
find_fixpoint
initialize_componentwise
initialize_componentwise!
initialize_component
initialize_component!
init_residual
interface_values
```

### Init-Constraints
```@docs
InitConstraint
@initconstraint
set_initconstraint!
delete_initconstraints!
has_initconstraint
get_initconstraints
add_initconstraint!
```

### Init-Formulas
```@docs
InitFormula
@initformula
has_initformula
get_initformulas
set_initformula!
add_initformula!
delete_initformulas!
```

### Guess-Formulas
```@docs
GuessFormula
@guessformula
has_guessformula
get_guessformulas
set_guessformula!
add_guessformula!
delete_guessformulas!
```

## Linear Stability Analysis
```@docs
isfixpoint
jacobian_eigenvals
is_linear_stable
linearize_network
NetworkDescriptorSystem
reduce_dae
participation_factors
show_participation_factors
eigenvalue_sensitivity
show_eigenvalue_sensitivity
open_loop_linearization
linearize_component
append
feedback
Base.:*(::NetworkDescriptorSystem, ::NetworkDescriptorSystem)
Base.:+(::NetworkDescriptorSystem, ::NetworkDescriptorSystem)
Base.:-(::NetworkDescriptorSystem, ::NetworkDescriptorSystem)
Base.:*(::Number, ::NetworkDescriptorSystem)
Base.:*(::AbstractMatrix, ::NetworkDescriptorSystem)
Base.:*(::NetworkDescriptorSystem, ::AbstractMatrix)
```

## Callbacks API
### Define Callbacks
```@docs
NetworkDynamics.ComponentCallback
ContinuousComponentCallback
VectorContinuousComponentCallback
DiscreteComponentCallback
PresetTimeComponentCallback
ComponentCondition
ComponentAffect
SymbolicView
get_callbacks(::NetworkDynamics.Network)
```
### Attach Callbacks to Edge/VertexModels
```@docs
has_callback
get_callbacks(::NetworkDynamics.ComponentModel)
set_callback!
add_callback!
delete_callbacks!
```

## Sparsity Detection
```@docs
get_jac_prototype
set_jac_prototype!
```

## Execution Types
```@docs
ExecutionStyle
SequentialExecution
PolyesterExecution
ThreadedExecution
KAExecution
```

## Aggregators
```@docs
Aggregator
SequentialAggregator
SparseAggregator
ThreadedAggregator
PolyesterAggregator
KAAggregator
```

## Component and Network Checks
```@docs
chk_component
chk_network
```

## Utils
```@docs
SciMLBase.ODEProblem(::NetworkDynamics.Network, ::NetworkDynamics.NWState, ::Any)
save_parameters!
ff_to_constraint
Base.copy(::NetworkDynamics.ComponentModel)
extract_nw
implicit_output
NetworkDynamics.pretty_f
set_mtk_defaults
set_initf
SystemInitFormulas
set_guessf
SystemGuessFormulas
```

## NetworkDynamicsInspector API
```@docs
inspect
dump_app_state
set_sol!
set_state!
set_graphplot!
set_timeseries!
define_timeseries!
```
