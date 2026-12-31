"""
    CurrentSensor(; name)

Creates a circuit component that measures the current flowing through it. Analogous to
an ideal ammeter.

# States:

  - `i(t)`: [`A`] Current through the sensor

# Connectors:

  - `p` Positive pin
  - `n` Negative pin
"""
@component function CurrentSensor(; name)
    pars = @parameters begin
    end

    systems = @named begin
        p = Pin()
        n = Pin()
    end

    vars = @variables begin
        i(t)
    end

    equations = Equation[
        p.v ~ n.v,
        i ~ p.i,
        i ~ -n.i,
    ]

    return System(equations, t, vars, pars; name, systems)
end

"""
PotentialSensor(; name)

Creates a circuit component which measures the potential at a pin.

# States:

  - `phi(t)`: [`V`] The measured potential at this point

# Connectors:

  - `p` Pin at which potential is to be measured
"""
@component function PotentialSensor(; name)
    pars = @parameters begin
    end

    systems = @named begin
        p = Pin()
    end

    vars = @variables begin
        phi(t)
    end

    equations = Equation[
        p.i ~ 0,
        phi ~ p.v,
    ]

    return System(equations, t, vars, pars; name, systems)
end

"""
VoltageSensor(; name)

Creates a circuit component that measures the voltage across it. Analogous to an ideal voltmeter.

# States:

  - `v(t)`: [`V`] The voltage difference from positive to negative pin `p.v - n.v`

# Connectors:

  - `p` Positive pin
  - `n` Negative pin
"""
@component function VoltageSensor(; name)
    pars = @parameters begin
    end

    systems = @named begin
        p = Pin()
        n = Pin()
    end

    vars = @variables begin
        v(t)
    end

    equations = Equation[
        p.i ~ 0,
        n.i ~ 0,
        v ~ p.v - n.v,
    ]

    return System(equations, t, vars, pars; name, systems)
end

"""
PowerSensor(; name)

Combines a [`VoltageSensor`](@ref) and a [`CurrentSensor`](@ref) to measure the power being
consumed by a circuit.

# States:

  - `power(t)`: [`W`] The power being consumed, given by the product of voltage and current
  - See [`VoltageSensor`](@ref)
  - See [`CurrentSensor`](@ref)

# Connectors:

  - `pc` Corresponds to the `p` pin of the [`CurrentSensor`](@ref)
  - `nc` Corresponds to the `n` pin of the [`CurrentSensor`](@ref)
  - `pv` Corresponds to the `p` pin of the [`VoltageSensor`](@ref)
  - `nv` Corresponds to the `n` pin of the [`VoltageSensor`](@ref)
"""
@component function PowerSensor(; name)
    pars = @parameters begin
    end

    systems = @named begin
        pc = Pin()
        nc = Pin()
        pv = Pin()
        nv = Pin()
        voltage_sensor = VoltageSensor()
        current_sensor = CurrentSensor()
    end

    vars = @variables begin
        power(t)
    end

    equations = Equation[
        connect(voltage_sensor.p, pv),
        connect(voltage_sensor.n, nv),
        connect(current_sensor.p, pc),
        connect(current_sensor.n, nc),
        power ~ current_sensor.i * voltage_sensor.v,
    ]

    return System(equations, t, vars, pars; name, systems)
end

"""
MultiSensor(; name)

Combines a [`VoltageSensor`](@ref) and a [`CurrentSensor`](@ref).

# States:

  - `v(t)`: [`V`] The voltage across the [`VoltageSensor`](@ref), with an initial guess of 1.0.
  - `i(t)`: [`A`] The current through the [`CurrentSensor`](@ref), with an initial guess of 1.0.

# Connectors:

  - `pc` Corresponds to the `p` pin of the [`CurrentSensor`](@ref)
  - `nc` Corresponds to the `n` pin of the [`CurrentSensor`](@ref)
  - `pv` Corresponds to the `p` pin of the [`VoltageSensor`](@ref)
  - `nv` Corresponds to the `n` pin of the [`VoltageSensor`](@ref)
"""
@component function MultiSensor(; name)
    pars = @parameters begin
    end

    systems = @named begin
        pc = Pin()
        nc = Pin()
        pv = Pin()
        nv = Pin()
        voltage_sensor = VoltageSensor()
        current_sensor = CurrentSensor()
    end

    vars = @variables begin
        i(t), [guess = 1.0]
        v(t), [guess = 1.0]
    end

    equations = Equation[
        connect(voltage_sensor.p, pv),
        connect(voltage_sensor.n, nv),
        connect(current_sensor.p, pc),
        connect(current_sensor.n, nc),
        i ~ current_sensor.i,
        v ~ voltage_sensor.v,
    ]

    return System(equations, t, vars, pars; name, systems)
end
