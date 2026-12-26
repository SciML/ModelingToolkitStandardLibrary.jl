module ModelingToolkitStandardLibrary
import SymbolicUtils: unwrap
using ModelingToolkitBase: System, ODEProblem, connect, mtkcompile, @named, t_nounits as t
using PrecompileTools: @compile_workload

"""
  @symcheck J > 0 || throw(ArgumentError("Expected `J` to be positive"))
  
Omits the check expression if the argument `J` is symbolic.
"""
macro symcheck(ex)
    ex.args[1].head === :call ||
        error("Expected an expression on the form sym > val || error()")
    sym = ex.args[1].args[2]
    return quote
        _issymbolic(x) = !(unwrap(x) isa Real)
        _issymbolic($(esc(sym))) || ($(esc(ex)))
    end
end

include("Blocks/Blocks.jl")
include("Mechanical/Mechanical.jl")
include("Thermal/Thermal.jl")
include("Electrical/Electrical.jl")
include("Magnetic/Magnetic.jl")
include("Hydraulic/Hydraulic.jl")

# The RC circuit is the canonical workflow of the documentation: connect
# components, `mtkcompile` and build an `ODEProblem`.
@compile_workload begin
    @named resistor = Electrical.Resistor(R = 1.0)
    @named capacitor = Electrical.Capacitor(C = 1.0, v = 0.0)
    @named source = Electrical.Voltage()
    @named constant = Blocks.Constant(k = 1.0)
    @named ground = Electrical.Ground()
    connections = [
        connect(constant.output, source.V),
        connect(source.p, resistor.p),
        connect(resistor.n, capacitor.p),
        connect(capacitor.n, source.n, ground.g),
    ]
    @named model = System(
        connections, t; systems = [resistor, capacitor, source, constant, ground]
    )
    ODEProblem(mtkcompile(model), [], (0.0, 1.0))
end

end
