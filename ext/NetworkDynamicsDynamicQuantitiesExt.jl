module NetworkDynamicsDynamicQuantitiesExt

using NetworkDynamics: NetworkDynamics
using DynamicQuantities: AbstractQuantity, DimensionError, SymbolicUnits, uconvert, ustrip
using ModelingToolkitBase: ModelingToolkitBase

# Same conversion `@mtkmodel` applies to its keyword arguments: express the value in the
# declared unit of the symbol, then drop the unit.
function NetworkDynamics.strip_default_unit(sym, value::AbstractQuantity)
    unit = ModelingToolkitBase.getunit(sym)
    if isnothing(unit)
        throw(ArgumentError("The value $value for $sym has units, but $sym declares no unit."))
    end
    target = SymbolicUnits.as_quantity(unit)
    converted = try
        uconvert(target, value)
    catch e
        e isa DimensionError || rethrow()
        throw(ArgumentError("The value $value for $sym cannot be converted to its unit $unit."))
    end
    ustrip(converted)
end

end
