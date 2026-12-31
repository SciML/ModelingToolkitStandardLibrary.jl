module Machines

using ModelingToolkitBase: @component, @named, @parameters, System,
    t_nounits as t, D_nounits as D
using Symbolics: @variables
using ...Electrical: Pin
using ...Mechanical.Rotational: Flange, Support

export PMSM
include("pmsm.jl")

end #module
