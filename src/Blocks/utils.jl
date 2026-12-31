"""
    RealInput(; name, guess)

Connector with one input signal of type Real.

# Parameters:
- `guess=0`: Guess value for `u`.

# States:
- `u`: Value of the connector which is a scalar.
"""
@connector function RealInput(;
        name, nin = 1, u_start = nothing, guess = nin > 1 ? zeros(nin) : 0.0
    )
    if u_start !== nothing
        Base.depwarn(
            "The keyword argument `u_start` is deprecated. Use `guess` instead.", :u_start
        )
        guess = u_start
    end
    if nin == 1
        @variables u(t) [
            input = true,
            description = "Inner variable in RealInput $name",
        ]
    else
        @variables u(t)[1:nin] [
            input = true,
            description = "Inner variable in RealInput $name",
        ]
    end
    System(Equation[], t, [u;], []; name = name, guesses = [u => guess])
end

"""
    RealInputArray(; name, nin, guess)

Connector with an array of input signals of type Real.

# Parameters:
- `nin`: Number of inputs.
- `guess=zeros(nin)`: Guess value for `u`.

# States:
- `u`: Value of the connector which is an array.
"""
@connector function RealInputArray(; name, nin, u_start = nothing, guess = zeros(nin))
    if u_start !== nothing
        Base.depwarn(
            "The keyword argument `u_start` is deprecated. Use `guess` instead.", :u_start
        )
        guess = u_start
    end
    @variables u(t)[1:nin] [
        input = true,
        description = "Inner variable in RealInputArray $name",
    ]
    System(Equation[], t, [u], []; name = name, guesses = [u => guess])
end

"""
    RealOutput(; name, guess)

Connector with one output signal of type Real.

# Parameters:
- `guess=0`: Guess value for `u`.

# States:
- `u`: Value of the connector which is a scalar.
"""
@connector function RealOutput(;
        name, nout = 1, u_start = nothing, guess = nout > 1 ? zeros(nout) : 0.0
    )
    if u_start !== nothing
        Base.depwarn(
            "The keyword argument `u_start` is deprecated. Use `guess` instead.", :u_start
        )
        guess = u_start
    end
    if nout == 1
        @variables u(t) [
            output = true,
            description = "Inner variable in RealOutput $name",
        ]
    else
        @variables u(t)[1:nout] [
            output = true,
            description = "Inner variable in RealOutput $name",
        ]
    end
    System(Equation[], t, [u;], []; name = name, guesses = [u => guess])
end

"""
    RealOutputArray(; name, nout, guess)

Connector with an array of output signals of type Real.

# Parameters:
- `nout`: Number of outputs.
- `guess=zeros(nout)`: Guess value for `u`.

# States:
- `u`: Value of the connector which is an array.
"""
@connector function RealOutputArray(; name, nout, u_start = nothing, guess = zeros(nout))
    if u_start !== nothing
        Base.depwarn(
            "The keyword argument `u_start` is deprecated. Use `guess` instead.", :u_start
        )
        guess = u_start
    end
    @variables u(t)[1:nout] [
        output = true,
        description = "Inner variable in RealOutputArray $name",
    ]
    System(Equation[], t, [u], []; name = name, guesses = [u => guess])
end

"""
    SISO(;name, u_start = 0.0, y_start = 0.0)

Single input single output (SISO) continuous system block.

# Parameters:

  - `u_start`: Initial value for the input
  - `y_start`: Initial value for the output
"""
@component function SISO(; name, u_start = 0.0, y_start = 0.0, u = nothing, y = nothing)
    pars = @parameters begin
        u_start = u_start
        y_start = y_start
    end

    systems = @named begin
        input = RealInput(guess = u_start)
        output = RealOutput(guess = y_start)
    end

    vars = @variables begin
        u(t) = u, [guess = u_start, description = "Input of SISO system"]
        y(t) = y, [guess = y_start, description = "Output of SISO system"]
    end

    equations = Equation[
        u ~ input.u,
        y ~ output.u,
    ]

    return System(equations, t, vars, pars; name, systems)
end

"""
    MIMO(; name, nin = 1, nout = 1, u_start = zeros(nin), y_start = zeros(nout))

Base class for a multiple input multiple output (MIMO) continuous system block.

# Parameters:

  - `nin`: Input dimension
  - `nout`: Output dimension
  - `u_start`: Initial value for the input
  - `y_start`: Initial value for the output
"""
@component function MIMO(;
        name, nin = 1, nout = 1, u_start = zeros(nin),
        y_start = zeros(nout)
    )
    @named input = RealInput(nin = nin, guess = u_start)
    @named output = RealOutput(nout = nout, guess = y_start)
    @variables(
        u(t)[1:nin] = u_start, [description = "Input of MIMO system $name"],
        y(t)[1:nout] = y_start, [description = "Output of MIMO system $name"],
    )
    eqs = [
        [u[i] ~ input.u[i] for i in 1:nin]...,
        [y[i] ~ output.u[i] for i in 1:nout]...,
    ]
    return System(eqs, t, vcat(u..., y...), []; name = name, systems = [input, output])
end

function _struct_field_signal_type(structdef, field)
    T = fieldtype(structdef, field)
    T <: Real || throw(ArgumentError("StructIO field `$field` has unsupported type $T"))
    return T === Bool ? Bool : Real
end

"""
    StructInput(; name, structdef)

Input bus with one scalar variable per field of the concrete Julia struct type
`structdef`. Boolean fields remain Boolean and other real fields use real signals.
"""
@connector function StructInput(; name, structdef)
    fields = map(fieldnames(structdef)) do field
        T = _struct_field_signal_type(structdef, field)
        return only(@variables $field(t)::T [input = true])
    end
    return System(Equation[], t, collect(fields), []; name)
end

"""
    StructOutput(; name, structdef)

Output bus with one scalar variable per field of the same schema used by
`StructInput`.
"""
@connector function StructOutput(; name, structdef)
    fields = map(fieldnames(structdef)) do field
        T = _struct_field_signal_type(structdef, field)
        return only(@variables $field(t)::T [output = true])
    end
    return System(Equation[], t, collect(fields), []; name)
end

@connector function _bool_output(; name)
    @variables u(t)::Bool [output = true]
    return System(Equation[], t, [u], []; name)
end

"""
    BusSelect(; name, structdef, selected_fields)

Select fields of the input bus `inputbus` in the requested order. Each field
has an output connector of the same name with a scalar signal `u`. Field names
must be distinct, and `:inputbus` is reserved for the input connector.
"""
@component function BusSelect(; name, structdef, selected_fields)
    fields = collect(selected_fields)
    allunique(fields) || throw(ArgumentError("BusSelect fields must be distinct"))
    schema = fieldnames(structdef)
    for field in fields
        field isa Symbol && field in schema || throw(ArgumentError("Unknown BusSelect field `$field`"))
        field === :inputbus && throw(ArgumentError("`:inputbus` is reserved by BusSelect"))
    end
    @named inputbus = StructInput(; structdef)
    outputs = System[
        fieldtype(structdef, field) === Bool ? _bool_output(name = field) : RealOutput(name = field)
            for field in fields
    ]
    eqs = [getproperty(inputbus, nameof(output)) ~ output.u for output in outputs]
    return System(eqs, t; name, systems = [inputbus; outputs])
end
