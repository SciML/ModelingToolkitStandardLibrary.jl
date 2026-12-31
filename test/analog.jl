using ModelingToolkitStandardLibrary.Electrical, ModelingToolkit, OrdinaryDiffEq, Test
using Symbolics
using SciMLBase
using ModelingToolkit: t_nounits as t, D_nounits as D
using ModelingToolkitStandardLibrary.Blocks: Step,
    Constant, Sine, Cosine, ExpSine, Ramp,
    Square, Triangular
using ModelingToolkitStandardLibrary.Blocks: square, triangular
using ModelingToolkitStandardLibrary.Thermal: FixedTemperature
using OrdinaryDiffEq: ReturnCode.Success
using OrdinaryDiffEqRosenbrock: Rodas4

# using Plots

@testset "sensors" begin
    @named source = Sine(offset = 1, amplitude = 10, frequency = 5)
    @named voltage = Voltage()
    @named resistor = Resistor(R = 1)
    @named capacitor = Capacitor(C = 1, v = 0.0)
    @named ground = Ground()

    @named voltage_sensor = VoltageSensor()
    @named current_sensor = CurrentSensor()
    @named power_sensor = PowerSensor()

    connections = [
        connect(source.output, voltage.V)
        connect(voltage.p, resistor.p)
        connect(resistor.n, current_sensor.p)
        connect(current_sensor.n, power_sensor.pc)
        connect(power_sensor.nc, capacitor.p)
        connect(capacitor.n, voltage.n, ground.g)
        connect(capacitor.p, voltage_sensor.p)
        connect(capacitor.n, voltage_sensor.n)
        connect(capacitor.p, power_sensor.pv)
        connect(capacitor.n, power_sensor.nv)
    ]

    @named model = System(
        connections, t;
        systems = [
            resistor,
            capacitor,
            source,
            voltage,
            ground,
            voltage_sensor,
            current_sensor,
            power_sensor,
        ]
    )
    sys = mtkcompile(model)
    prob = ODEProblem(sys, [], (0.0, 10.0))
    sol = solve(prob, Tsit5())

    # Plots.plot(sol; vars=[capacitor.v, voltage_sensor.v])
    # Plots.plot(sol; vars=[power_sensor.power, capacitor.i * capacitor.v])
    # Plots.plot(sol; vars=[resistor.i, current_sensor.i])
    @test SciMLBase.successful_retcode(sol)
    @test sol[capacitor.v] ≈ sol[voltage_sensor.v] atol = 1.0e-3
    @test sol[power_sensor.power] ≈ sol[capacitor.i * capacitor.v] atol = 1.0e-3
    @test sol[resistor.i] ≈ sol[current_sensor.i] atol = 1.0e-3
end

# simple voltage divider
@testset "voltage divider with a short branch" begin
    @named source = Constant(k = 10)
    @named voltage = Voltage()
    @named R0 = Resistor(R = 1.0e3)
    @named R1 = Resistor(R = 1.0e3)
    @named R2 = Resistor(R = 1.0e3)
    @named ground = Ground()
    @named short = Short()

    connections = [
        connect(source.output, voltage.V)
        connect(voltage.p, R1.p)
        connect(R1.n, short.p, R0.p)
        connect(short.n, R0.n, R2.p)
        connect(R2.n, voltage.n, ground.g)
    ]

    @named model = System(
        connections, t,
        systems = [R0, R1, R2, source, short, voltage, ground]; guesses = [
            R2.v => 0.0, R1.v => 0.0,
        ]
    )
    sys = mtkcompile(model)
    prob = ODEProblem(sys, [], (0, 2.0))
    sol = solve(prob, Rodas4()) # has no state; does not work with Tsit5
    @test SciMLBase.successful_retcode(sol)
    @test sol[short.v] == sol[R0.v] == zeros(length(sol.t))
    @test sol[R0.i] == zeros(length(sol.t))
    @test sol[R1.p.v][end] ≈ 10 atol = 1.0e-3
    @test sol[R1.n.v][end] ≈ 5 atol = 1.0e-3
    @test sol[R2.n.v][end] ≈ 0 atol = 1.0e-3
end

# simple RC
@testset "RC" begin
    @named source = Constant(k = 10)
    @named voltage = Voltage()
    @named resistor = Resistor(R = 1)
    @named capacitor = Capacitor(C = 1, v = 0.0)
    @named ground = Ground()

    connections = [
        connect(source.output, voltage.V)
        connect(voltage.p, resistor.p)
        connect(resistor.n, capacitor.p)
        connect(capacitor.n, voltage.n, ground.g)
    ]

    @named model = System(
        connections, t;
        systems = [resistor, capacitor, source, voltage, ground]
    )
    sys = mtkcompile(model)
    prob = ODEProblem(sys, Pair[], (0.0, 10.0))
    sol = solve(prob, Tsit5())

    # Plots.plot(sol; vars=[source.v, capacitor.v])
    @test SciMLBase.successful_retcode(sol)
    @test sol[capacitor.v][end] ≈ 10 atol = 1.0e-3
end

# simple RL
@testset "RL" begin
    @named source = Constant(k = 10)
    @named voltage = Voltage()
    @named resistor = Resistor(R = 1)
    @named inductor = Inductor(L = 1.0, i = 0.0)
    @named ground = Ground()

    connections = [
        connect(source.output, voltage.V)
        connect(voltage.p, resistor.p)
        connect(resistor.n, inductor.p)
        connect(inductor.n, voltage.n, ground.g)
    ]

    @named model = System(
        connections, t;
        systems = [resistor, inductor, source, voltage, ground]
    )
    sys = mtkcompile(model)
    prob = ODEProblem(sys, Pair[], (0.0, 10.0))
    sol = solve(prob, Tsit5())

    # Plots.plot(sol; vars=[inductor.i, inductor.i])
    @test SciMLBase.successful_retcode(sol)
    @test sol[inductor.i][end] ≈ 10 atol = 1.0e-3
end

@testset "RC with voltage sources" begin
    R, C = 1, 1
    @named voltage = Voltage()
    @named source_const = Constant(k = 10)
    @named source_sin = Sine(
        offset = 1, amplitude = 10, frequency = 2, start_time = 0.5,
        phase = 0
    )
    @named source_step = Step(offset = 1, height = 10, start_time = 0.5)
    @named source_tri = Triangular(
        offset = 1, start_time = 0.5, amplitude = 10,
        frequency = 2
    )
    @named source_dsin = ExpSine(
        offset = 1, amplitude = 10, frequency = 2,
        start_time = 0.5, phase = 0, damping = 0.5
    )
    @named source_ramp = Ramp(offset = 1, height = 10, start_time = 0.5, duration = 1)
    sources = [source_const, source_sin, source_step, source_tri, source_dsin, source_ramp]

    @named resistor = Resistor(; R)
    @named capacitor = Capacitor(; C, v = 0.0)
    @named ground = Ground()

    for source in sources
        connections = [
            connect(source.output, voltage.V)
            connect(voltage.p, resistor.p)
            connect(resistor.n, capacitor.p)
            connect(capacitor.n, voltage.n, ground.g)
        ]

        @named model = System(
            connections, t;
            systems = [resistor, capacitor, source, ground, voltage]
        )
        sys = mtkcompile(model)
        prob = ODEProblem(sys, Pair[], (0.0, 10.0))
        sol = solve(prob, Tsit5())
        @test SciMLBase.successful_retcode(sol)
        sol = solve(prob, Rodas4())
        @test SciMLBase.successful_retcode(sol)

        # Plots.plot(sol; vars=[voltage.v, capacitor.v])
    end
end

# RC with current sources
@testset "RC with current sources" begin
    start_time = 2
    @named current = Current()
    @named source = Step(start_time = 2)
    @named resistor = Resistor(R = 1)
    @named capacitor = Capacitor(C = 1, v = 0.0)
    @named ground = Ground()

    connections = [
        connect(source.output, current.I)
        connect(current.p, resistor.n)
        connect(capacitor.n, resistor.p)
        connect(capacitor.p, current.n, ground.g)
    ]

    @named model = System(
        connections, t;
        systems = [ground, resistor, current, capacitor, source]
    )
    sys = mtkcompile(model)
    prob = ODEProblem(sys, Pair[], (0.0, 10.0))
    sol = solve(prob, Tsit5())
    y(x, st) = (x .> st) .* abs.(collect(x) .- st)
    @test SciMLBase.successful_retcode(sol)
    @test sum(reduce(vcat, sol[capacitor.v]) .- y(sol.t, start_time)) ≈ 0 atol = 1.0e-2
end

@testset "Integrator" begin
    R = 1.0e3
    f = 1
    Vin = 5
    @named ground = Ground()
    @named R1 = Resistor(R = R)
    @named R2 = Resistor(R = 100 * R)
    @named C1 = Capacitor(C = 1 / (2 * pi * f * R), v = 0.0)
    @named opamp = IdealOpAmp()
    @named square_source = Square(amplitude = Vin)
    @named voltage = Voltage()
    @named sensor = VoltageSensor()

    connections = [
        connect(square_source.output, voltage.V)
        connect(voltage.p, R1.p)
        connect(R1.n, C1.n, R2.p, opamp.n1)
        connect(opamp.p2, C1.p, R2.n)
        connect(opamp.p1, ground.g, opamp.n2, voltage.n)
        connect(opamp.p2, sensor.p)
        connect(sensor.n, ground.g)
    ]
    @named model = System(
        connections, t,
        systems = [
            R1,
            R2,
            opamp,
            square_source,
            voltage,
            C1,
            ground,
            sensor,
        ]
    )
    sys = mtkcompile(model)
    u0 = [
        C1.v => 0.0
        R1.v => 0.0
    ]
    prob = ODEProblem(sys, u0, (0, 100.0))
    sol = solve(prob, Rodas4())
    @test SciMLBase.successful_retcode(sol)
    @test sol[opamp.v2] == sol[C1.v] # Not a great one however. Rely on the plot
    @test sol[opamp.p2.v] == sol[sensor.v]

    # plot(sol, vars=[sensor.v, square.v, C1.v])
end

_step(x, h, st) = ifelse(x < st, 0, h)
_cos_wave(x, f, A, st, ϕ) = A * cos(2 * π * f * (x - st) + ϕ)
_ramp(x, st, d, h) = ifelse(
    x < st, 0,
    ifelse(x < (st + d), (x - st) * h / d, h)
)
_sine_wave(x, f, A, st, ϕ) = A * sin(2 * π * f * (x - st) + ϕ)
_damped_sine_wave(x, f, A, st, ϕ, d) = exp((st - x) * d) * A * sin(2 * π * f * (x - st) + ϕ)

@testset "Voltage function generators" begin
    st, o, h, f, A, et, ϕ, d, δ = 0.7, 1.25, 3, 2, 2.5, 2, π / 4, 0.1, 0.0001

    @named res = Resistor(R = 1)
    @named cap = Capacitor(C = 1, v = 0.0)
    @named ground = Ground()
    @named voltage = Voltage()
    @named voltage_sensor = VoltageSensor()
    @named step = Step(start_time = st, offset = o, height = h)
    @named cosine = Cosine(
        offset = o, amplitude = A, frequency = f, start_time = st,
        phase = ϕ
    )
    @named sine = Sine(offset = o, amplitude = A, frequency = f, start_time = st, phase = ϕ)
    @named damped_sine = ExpSine(
        offset = o, amplitude = A, frequency = f, start_time = st,
        phase = ϕ, damping = d
    )
    @named ramp = Ramp(offset = o, start_time = st, duration = et - st, height = h)
    @named vsquare = Square(offset = o, start_time = st, amplitude = A, frequency = f)
    @named tri = Triangular(offset = o, start_time = st, amplitude = A, frequency = f)
    # @named vsawtooth = SawTooth(amplitude=A, start_time=st, frequency=f, offset=o)

    sources = [step, cosine, sine, damped_sine, ramp, tri, vsquare] #, vsawtooth]
    function waveforms(i, x)
        getindex(
            [
                o .+ _step.(x, h, st),
                o .+ (x .> st) .* _cos_wave.(x, f, A, st, ϕ),
                o .+ (x .> st) .* _sine_wave.(x, f, A, st, ϕ),
                o .+ (x .> st) .* _damped_sine_wave.(x, f, A, st, ϕ, d),
                o .+ _ramp.(x, st, (et - st), h),
                triangular.(x, f, A, o, st),
                square.(x, f, A, o, st),
            ],
            i
        )
    end
    # o .+ (x .> st). * _sawtooth_wave.(x, δ, f, A, st),

    for i in 1:lastindex(sources)
        source = sources[i]
        @info "Testing Voltage with $(nameof(source)) source"
        eqs = [
            connect(source.output, voltage.V)
            connect(voltage.p, voltage_sensor.p, res.p)
            connect(res.n, cap.p)
            connect(ground.g, voltage_sensor.n, voltage.n, cap.n)
        ]
        @named vmodel = System(
            eqs, t,
            systems = [
                voltage_sensor,
                res,
                cap,
                source,
                voltage,
                ground,
            ]
        )
        vsys = mtkcompile(vmodel)

        u0 = [cap.v => 0.0]

        prob = ODEProblem(vsys, u0, (0, 10.0))
        sol = solve(prob, dt = 0.1, Tsit5())

        @test SciMLBase.successful_retcode(sol)
        @test sol[voltage.V.u] ≈ waveforms(i, sol.t) atol = 1.0e-1
        @test sol[voltage.p.v] ≈ sol[voltage.V.u]
        # For visual inspection
        # plt = plot(sol; vars=[voltage.v])
        # savefig(plt, "test_voltage_$(source.name)")
    end
end

@testset "Current function generators" begin
    st, o, h, f, A, et, ϕ, d, δ = 0.7, 1.25, 3, 2, 2.5, 2, π / 4, 0.1, 0.0001

    @named ground = Ground()
    @named res = Resistor(R = 1.0)
    @named cap = Capacitor(C = 1, v = 0.0)
    @named current_sensor = CurrentSensor()
    @named current = Current()
    @named step = Step(start_time = st, offset = o, height = h)
    @named cosine = Cosine(
        offset = o, amplitude = A, frequency = f, start_time = st,
        phase = ϕ
    )
    @named sine = Sine(offset = o, amplitude = A, frequency = f, start_time = st, phase = ϕ)
    @named damped_sine = ExpSine(
        offset = o, amplitude = A, frequency = f, start_time = st,
        phase = ϕ, damping = d
    )
    @named ramp = Ramp(offset = o, start_time = st, duration = et - st, height = h)
    @named vsquare = Square(offset = o, start_time = st, amplitude = A, frequency = f)
    @named tri = Triangular(offset = o, start_time = st, amplitude = A, frequency = f)
    # @named isawtooth = SawTooth(amplitude=A, start_time=st, frequency=f, offset=o)

    sources = [step, cosine, sine, damped_sine, ramp, tri, vsquare] #, idamped_sine]
    function waveforms(i, x)
        getindex(
            [
                o .+ _step.(x, h, st),
                o .+ (x .> st) .* _cos_wave.(x, f, A, st, ϕ),
                o .+ (x .> st) .* _sine_wave.(x, f, A, st, ϕ),
                o .+ (x .> st) .* _damped_sine_wave.(x, f, A, st, ϕ, d),
                o .+ _ramp.(x, st, (et - st), h),
                triangular.(x, f, A, o, st),
                square.(x, f, A, o, st),
            ],
            i
        )
    end
    # # o .+ (x .> st). * _sawtooth_wave.(x, δ, f, A, st)

    for i in 1:lastindex(sources)
        source = sources[i]
        @info "Testing Current with $(nameof(source)) source"
        eqs = [
            connect(source.output, current.I)
            connect(current.p, current_sensor.n)
            connect(current_sensor.p, res.p)
            connect(res.n, cap.p)
            connect(current.n, ground.g, cap.n)
        ]
        @named model = System(
            eqs, t,
            systems = [
                current_sensor,
                source,
                current,
                res,
                cap,
                ground,
            ]
        )
        isys = mtkcompile(model)

        u0 = [cap.v => 0.0]

        prob = ODEProblem(isys, u0, (0, 10.0))
        sol = solve(prob, dt = 0.1, Tsit5())

        @test SciMLBase.successful_retcode(sol)
        @test sol[current.I.u] ≈ waveforms(i, sol.t) atol = 1.0e-1
        @test sol[current.I.u] ≈ sol[current.p.i] atol = 1.0e-1
        # For visual inspection
        # plt = plot(sol)
        # savefig(plt, "test_current_$(source.name)")
    end
end

@testset "Diode component test" begin
    @component function DiodeTest(;
            name, R = 1.0, C = 1.0, V = 10.0, n = 1.0,
            Is = 1.0e-3, f = 1.0
        )
        pars = @parameters begin
            R = R
            C = C
            V = V
            n = n
            Is = Is
            f = f
        end
        systems = @named begin
            resistor = Resistor(R = R)
            capacitor = Capacitor(C = C, v = 0.0)
            source = Voltage()
            diode = Diode(n = n, Is = Is)
            ac = Sine(frequency = f, amplitude = V)
            ground = Ground()
        end
        eqs = [
            connect(ac.output, source.V)
            connect(source.p, diode.p)
            connect(diode.n, resistor.p)
            connect(resistor.n, capacitor.p)
            connect(capacitor.n, source.n, ground.g)
        ]
        return System(eqs, t, [], pars; name, systems)
    end

    @mtkcompile sys = DiodeTest()
    prob = ODEProblem(sys, Pair[], (0.0, 10.0))
    sol = solve(prob, Rodas4())

    # Extract solutions for testing
    diode_voltage = sol[sys.diode.v]
    diode_current = sol[sys.diode.i]
    resistor_current = sol[sys.resistor.i]
    capacitor_voltage = sol[sys.capacitor.v]

    # Tests
    @test all(diode_current .>= -1.0e-3)
    @test capacitor_voltage[end] .≈ 8.26 rtol = 3.0e-1

    # For visual inspection
    # plt = plot(sol; idxs = [diode.i, resistor.i, capacitor.v],
    #     size = (800, 600), dpi = 300,
    #     labels = ["Diode Current" "Resistor Current" "Capacitor Voltage"],
    #     title = "Diode Test")
    # savefig(plt, "diode_test")
end

@testset "HeatingDiode component test" begin
    @component function HeatingDiodeTest(;
            name, R = 1.0, C = 1.0, V = 10.0,
            T = 300.0, n = 2.0, Is = 1.0e-6, f = 1.0
        )
        pars = @parameters begin
            R = R
            C = C
            V = V
            T = T # Ambient temperature in Kelvin
            n = n
            Is = Is
            f = f
        end
        systems = @named begin
            resistor = Resistor(R = R)
            capacitor = Capacitor(C = C, v = 0.0)
            source = Voltage()
            heating_diode = Diode(n = n, Is = Is, T_dep = true)
            ac = Sine(frequency = f, amplitude = V)
            ground = Ground()
            temp = FixedTemperature(T = T)
        end
        eqs = [
            connect(ac.output, source.V)
            connect(source.p, heating_diode.p)
            connect(heating_diode.n, resistor.p)
            connect(resistor.n, capacitor.p)
            connect(capacitor.n, ground.g)
            connect(source.n, ground.g)
            connect(temp.port, heating_diode.port)
        ]
        return System(eqs, t, [], pars; name, systems)
    end

    @mtkcompile sys = HeatingDiodeTest()
    prob = ODEProblem(sys, Pair[], (0.0, 10.0))
    sol = solve(prob, Rodas4())
    @test SciMLBase.successful_retcode(sol)

    # Extract solutions for testing
    diode_voltage = sol[sys.heating_diode.v]
    diode_current = sol[sys.heating_diode.i]
    resistor_current = sol[sys.resistor.i]
    capacitor_voltage = sol[sys.capacitor.v]

    # Expected thermal voltage at given temperature
    k = 1.380649e-23  # Boltzmann constant (J/K)
    q = 1.602176634e-19  # Elementary charge (C)

    # Tests
    @test all(diode_current .>= -1.0e-6) # Diode current should not exceed reverse saturation
    @test capacitor_voltage[end] ≈ 7.75 rtol = 3.0e-1 # Final capacitor voltage close to input voltage

    # For visual inspection
    # plt = plot(sol; vars = [heating_diode.i, resistor.i, capacitor.v],
    #     size = (800, 600), dpi = 300,
    #     labels = ["HeatingDiode Current" "Resistor Current" "Capacitor Voltage"],
    #     title = "HeatingDiode Test")
    # savefig(plt, "heating_diode_test")

    # Remake model with higher amb. temperature, final capacitor voltage should be lower
    T = 400.0
    reprob = remake(prob; p = [sys.T => T])
    sol = solve(reprob, Rodas4())
    @test SciMLBase.successful_retcode(sol)
    @test sol[sys.capacitor.v][end] < capacitor_voltage[end]
end

@testset "VariableResistor with Temperature Dependency" begin
    R_ref = 2.0
    R_const = 1.0

    # Define the RC model as described
    @component function RC(;
            name, R = R_ref, C = 1.0, k = 10.0, f = 0.2,
            T = 300.0
        )
        pars = @parameters begin
            R = R # Variable resistance reference value
            C = C # Capacitance
            k = k # Voltage source scaling factor
            f = f # Frequency of sine input
            T = T # Ambient temperature in Kelvin
        end
        systems = @named begin
            res_input = Sine(frequency = f, amplitude = 1.0, offset = 0.0)
            volt_input = Constant(k = 1.0)
            resistor = VariableResistor(R_ref = R_ref, R_const = R_const, T_dep = true)
            capacitor = Capacitor(C = C, v = 0.0)
            source = Voltage()
            temp = FixedTemperature(T = T)
            ground = Ground()
        end
        eqs = [
            connect(temp.port, resistor.port)
            connect(res_input.output, resistor.position)
            connect(volt_input.output, source.V)
            connect(source.p, resistor.p)
            connect(resistor.n, capacitor.p)
            connect(capacitor.n, source.n, ground.g)
        ]
        return System(eqs, t, [], pars; name, systems)
    end

    # Build and solve the system
    @mtkcompile sys = RC()
    prob = ODEProblem(sys, [], (0.0, 10.0); guesses = [sys.resistor.i => 0.0]) # No state variables initially
    sol = solve(prob)

    # Perform Tests
    resistor_resistance = sol[sys.resistor.R]
    capacitor_voltage = sol[sys.capacitor.v]

    @test SciMLBase.successful_retcode(sol) # Ensure the simulation is successful
    @test all(resistor_resistance .>= R_const) # Resistance should be >= constant value
    @test maximum(resistor_resistance) ≤ R_const + R_ref # Maximum resistance when pos=1 (R_const + R_ref)
    @test all(capacitor_voltage .>= 0.0) # Capacitor voltage should not be negative

    # For visual inspection
    # plt = plot(sol; vars = [sys.resistor.R, sys.capacitor.v],
    #     size = (800, 600), dpi = 300,
    #     labels = ["Variable Resistor Resistance" "Capacitor Voltage"],
    #     title = "RC Circuit Test with VariableResistor")
    # savefig(plt, "rc_circuit_test_variable_resistor")
end
@testset "NMOS Transistor" begin
    @component function SimpleNMOSCircuit(; name, V_cc = 5.0, V_b = 3.5)
        systems = @named begin
            Q1 = NMOS()
            Vcc = Voltage()
            Vb = Voltage()
            ground = Ground()

            Vcc_const = Constant(k = V_cc)
            Vb_const = Constant(k = V_b)
        end
        pars = @parameters begin
            V_cc = V_cc
            V_b = V_b
        end
        eqs = [
            #voltage sources
            connect(Vcc_const.output, Vcc.V)
            connect(Vb_const.output, Vb.V)

            #ground connections
            connect(Vcc.n, Vb.n, ground.g, Q1.s)

            #other stuff
            connect(Vcc.p, Q1.d)
            connect(Vb.p, Q1.g)
        ]
        return System(eqs, t, [], pars; name, systems)
    end

    @mtkcompile sys = SimpleNMOSCircuit(V_cc = 5.0, V_b = 3.5)

    prob = ODEProblem(sys, Pair[], (0.0, 10.0))
    sol = solve(prob)
    @test sol[sys.Q1.d.i][1] > 0.0
    @test sol[sys.Q1.s.i][1] < 0.0
    @test sol[sys.Q1.g.i][1] == 0.0
    @test sol[sys.Q1.d.v][1] == 5.0
    @test sol[sys.Q1.s.v] < sol[sys.Q1.d.v]

    # test device symmetry
    @component function FlippedNMOSCircuit(; name, V_cc = 5.0, V_b = 3.5)
        systems = @named begin
            Q1 = NMOS()
            Vcc = Voltage()
            Vb = Voltage()
            ground = Ground()

            Vcc_const = Constant(k = V_cc)
            Vb_const = Constant(k = V_b)
        end
        pars = @parameters begin
            V_cc = V_cc
            V_b = V_b
        end
        eqs = [
            #voltage sources
            connect(Vcc_const.output, Vcc.V)
            connect(Vb_const.output, Vb.V)

            #ground connections
            connect(Vcc.n, Vb.n, ground.g, Q1.d)

            #other stuff
            connect(Vcc.p, Q1.s)
            connect(Vb.p, Q1.g)
        ]
        return System(eqs, t, [], pars; name, systems)
    end

    @mtkcompile flipped_sys = FlippedNMOSCircuit(V_cc = 5.0, V_b = 3.5)

    flipped_prob = ODEProblem(flipped_sys, Pair[], (0.0, 10.0))
    flipped_sol = solve(flipped_prob)
    @test flipped_sol[flipped_sys.Q1.d.i][1] < 0
    @test flipped_sol[flipped_sys.Q1.s.i][1] > 0
    @test flipped_sol[flipped_sys.Q1.s.v] > flipped_sol[flipped_sys.Q1.d.v]
end

@testset "PMOS Transistor" begin
    @component function SimplePMOSCircuit(; name, V_s = 5.0, V_b = 3.5, V_d = 0.0)
        systems = @named begin
            Q1 = PMOS()
            Vs = Voltage()
            Vb = Voltage()
            Vd = Voltage()
            ground = Ground()

            Vs_const = Constant(k = V_s)
            Vb_const = Constant(k = V_b)
            Vd_const = Constant(k = V_d)
        end
        pars = @parameters begin
            V_s = V_s
            V_b = V_b
            V_d = V_d
        end
        eqs = [
            #voltage sources
            connect(Vs_const.output, Vs.V)
            connect(Vb_const.output, Vb.V)
            connect(Vd_const.output, Vd.V)

            #ground connections
            connect(Vs.n, Vb.n, ground.g, Vd.n)

            connect(Vd.p, Q1.d)
            #other stuff
            connect(Vs.p, Q1.s)
            connect(Vb.p, Q1.g)
        ]
        return System(eqs, t, [], pars; name, systems)
    end

    @mtkcompile sys = SimplePMOSCircuit(V_s = 5.0, V_b = 2.5, V_d = 3)

    prob = ODEProblem(sys, Pair[], (0.0, 10.0))
    sol = solve(prob)

    @test sol[sys.Q1.d.i][1] < 0.0
    @test sol[sys.Q1.s.i][1] > 0.0

    # device symmetry
    @component function FlippedPMOSCircuit(; name, V_s = 5.0, V_b = 3.5, V_d = 0.0)
        systems = @named begin
            Q1 = PMOS()
            Vs = Voltage()
            Vb = Voltage()
            Vd = Voltage()
            ground = Ground()

            Vs_const = Constant(k = V_s)
            Vb_const = Constant(k = V_b)
            Vd_const = Constant(k = V_d)
        end
        pars = @parameters begin
            V_s = V_s
            V_b = V_b
            V_d = V_d
        end
        eqs = [
            #voltage sources
            connect(Vs_const.output, Vs.V)
            connect(Vb_const.output, Vb.V)
            connect(Vd_const.output, Vd.V)

            #ground connections
            connect(Vs.n, Vb.n, ground.g, Vd.n)

            connect(Vd.p, Q1.s)
            #other stuff
            connect(Vs.p, Q1.d)
            connect(Vb.p, Q1.g)
        ]
        return System(eqs, t, [], pars; name, systems)
    end

    @mtkcompile flipped_sys = FlippedPMOSCircuit(V_s = 5.0, V_b = 2.5, V_d = 3)

    flipped_prob = ODEProblem(flipped_sys, Pair[], (0.0, 10.0))
    flipped_sol = solve(flipped_prob)

    @test flipped_sol[flipped_sys.Q1.d.i][1] > 0.0
    @test flipped_sol[flipped_sys.Q1.s.i][1] < 0.0
end

@testset "PMOS drain-source leakage is passive" begin
    # An OFF PMOS (gate tied to the higher-potential terminal) must discharge a
    # capacitor through R_DS, not charge it.
    for grounded_terminal in (:d, :s)
        @named pmos = PMOS(R_DS = 1.0)
        @named capacitor = Capacitor(C = 1.0, v = 1.0)
        @named ground = Ground()
        connections = if grounded_terminal === :d
            [
                connect(capacitor.p, pmos.s, pmos.g),
                connect(capacitor.n, pmos.d, ground.g),
            ]
        else
            [
                connect(capacitor.p, pmos.d, pmos.g),
                connect(capacitor.n, pmos.s, ground.g),
            ]
        end
        @named model = System(connections, t; systems = [pmos, capacitor, ground])
        sys = mtkcompile(model)
        prob = ODEProblem(sys, [], (0.0, 5.0))
        sol = solve(prob, Rodas4(); abstol = 1.0e-10, reltol = 1.0e-10)
        @test SciMLBase.successful_retcode(sol)
        @test sol[capacitor.v][end] ≈ exp(-5.0) rtol = 1.0e-6
    end
end

@testset "PMOS ON-state drain current with leakage" begin
    k_p, V_tp, R_DS = 20.0e-3, -1.5, 100.0
    # Square law at lambda = 0; current flows from the higher of d/s to the lower one.
    function expected_d_i(v_d, v_g, v_s)
        v_hi, v_lo = max(v_d, v_s), min(v_d, v_s)
        V_SD, V_ov = v_hi - v_lo, (v_hi - v_g) + V_tp
        I_channel = V_SD < V_ov ? k_p * (V_ov - V_SD / 2) * V_SD : k_p * V_ov^2 / 2
        I = I_channel + V_SD / R_DS
        return v_d > v_s ? I : -I
    end
    # (v_d, v_g, v_s): saturation and triode, in both orientations
    for (v_d, v_g, v_s) in ((0.0, 0.0, 5.0), (4.0, 0.0, 5.0), (5.0, 0.0, 0.0), (5.0, 0.0, 4.0))
        @named pmos = PMOS(; k_p, V_tp, R_DS, lambda = 0.0)
        @named Vd = Voltage()
        @named Vg = Voltage()
        @named Vs = Voltage()
        @named cd = Constant(k = v_d)
        @named cg = Constant(k = v_g)
        @named cs = Constant(k = v_s)
        @named ground = Ground()
        connections = [
            connect(cd.output, Vd.V), connect(cg.output, Vg.V), connect(cs.output, Vs.V),
            connect(Vd.p, pmos.d), connect(Vg.p, pmos.g), connect(Vs.p, pmos.s),
            connect(Vd.n, Vg.n, Vs.n, ground.g),
        ]
        @named model = System(
            connections, t; systems = [pmos, Vd, Vg, Vs, cd, cg, cs, ground]
        )
        sys = mtkcompile(model)
        sol = solve(ODEProblem(sys, [], (0.0, 1.0)), Rodas4())
        @test SciMLBase.successful_retcode(sol)
        @test sol[pmos.d.i][1] ≈ expected_d_i(v_d, v_g, v_s) rtol = 1.0e-10
    end
end


@testset "PMOS mirrors NMOS at nonzero channel-length modulation" begin
    # Issue #532: PMOS V_DS is <= 0 in conduction, so channel-length modulation is
    # (1 - lambda * V_DS) = (1 + lambda * |V_DS|). With negated terminal voltages,
    # the PMOS drain current is the negated NMOS drain current.
    lambda = 1 / 25
    k = 20.0e-3
    R_DS = 100.0
    function drain_current(device, v_d, v_g, v_s)
        @named Vd = Voltage()
        @named Vg = Voltage()
        @named Vs = Voltage()
        @named cd = Constant(k = v_d)
        @named cg = Constant(k = v_g)
        @named cs = Constant(k = v_s)
        @named ground = Ground()
        connections = [
            connect(cd.output, Vd.V), connect(cg.output, Vg.V), connect(cs.output, Vs.V),
            connect(Vd.p, device.d), connect(Vg.p, device.g), connect(Vs.p, device.s),
            connect(Vd.n, Vg.n, Vs.n, ground.g),
        ]
        @named model = System(
            connections, t; systems = [device, Vd, Vg, Vs, cd, cg, cs, ground]
        )
        sys = mtkcompile(model)
        sol = solve(ODEProblem(sys, [], (0.0, 1.0)), Rodas4())
        @test SciMLBase.successful_retcode(sol)
        return sol[device.d.i][1]
    end

    points = [
        (-5.0, -5.0, -3.0),
        (0.0, 0.0, 5.0),
        (4.0, 0.0, 5.0),
        (5.0, 0.0, 0.0),
        (5.0, 0.0, 4.0),
        (-4.0, -1.0, 0.0),
        (1.0, -2.0, -3.0),
    ]
    for (v_d, v_g, v_s) in points
        @named pmos = PMOS(; k_p = k, V_tp = -1.5, R_DS, lambda)
        @named nmos = NMOS(; k_n = k, V_tn = 1.5, R_DS, lambda)
        i_p = drain_current(pmos, v_d, v_g, v_s)
        i_n = drain_current(nmos, -v_d, -v_g, -v_s)
        @test i_p ≈ -i_n rtol = 1.0e-8
    end

    # Saturation current magnitude must grow with |V_DS| when lambda > 0.
    @named pmos_low = PMOS(; k_p = k, V_tp = -1.5, R_DS, lambda)
    @named pmos_high = PMOS(; k_p = k, V_tp = -1.5, R_DS, lambda)
    i_low = drain_current(pmos_low, 3.0, 0.0, 5.0)
    i_high = drain_current(pmos_high, 0.0, 0.0, 5.0)
    @test abs(i_high) > abs(i_low)
end

@testset "NPN Tests" begin
    @component function SimpleNPNCircuit(; name, V_cc = 0.0, V_b = 0.0)
        systems = @named begin
            Q1 = NPN()
            Vcc = Voltage()
            Vb = Voltage()
            ground = Ground()

            Vcc_const = Constant(k = V_cc)
            Vb_const = Constant(k = V_b)
        end
        pars = @parameters begin
            V_cc = V_cc
            V_b = V_b
        end
        eqs = [
            #voltage sources
            connect(Vcc_const.output, Vcc.V)
            connect(Vb_const.output, Vb.V)

            #ground connections
            connect(Vcc.n, Vb.n, ground.g, Q1.e)

            #other stuff
            connect(Vcc.p, Q1.c)
            connect(Vb.p, Q1.b)
        ]
        return System(eqs, t, [], pars; name, systems)
    end

    @mtkcompile sys = SimpleNPNCircuit(V_cc = 3.0, V_b = 0.7)

    prob = ODEProblem(sys, Pair[], (0.0, 10.0); guesses = [sys.Q1.I_sub => 1.0])
    sol = solve(prob)

    # make sure KCL is true
    @test sol[sys.Q1.b.i][1] + sol[sys.Q1.e.i][1] + sol[sys.Q1.c.i][1] ≈ 0.0

    # test NPN with substrate
    @component function SimpleNPNCircuitSubstrate(; name, V_cc = 0.0, V_b = 0.0)
        systems = @named begin
            Q1 = NPN(use_substrate = true)
            Vcc = Voltage()
            Vb = Voltage()
            ground = Ground()
            R1 = Resistor(R = 1000)

            Vcc_sine = Sine(frequency = 0.5)
            Vb_const = Constant(k = V_b)
        end
        pars = @parameters begin
            V_cc = V_cc
            V_b = V_b
        end
        eqs = [
            #voltage sources
            connect(Vcc_sine.output, Vcc.V)
            connect(Vb_const.output, Vb.V)

            #ground connections
            connect(Vcc.n, Vb.n, ground.g, Q1.e, Q1.s)

            #other stuff
            connect(Vcc.p, R1.p)
            connect(R1.n, Q1.c)
            connect(Vb.p, Q1.b)
        ]
        return System(eqs, t, [], pars; name, systems)
    end

    @mtkcompile sys = SimpleNPNCircuitSubstrate(V_b = 0.7)

    prob = ODEProblem(sys, [sys.Q1.c.i => 0.0], (0.0, 10.0); guesses = [sys.Q1.I_sub => 1.0, sys.Vcc_sine.output.u => 1.0])
    sol = solve(prob)

    @test isapprox(
        sol[sys.Q1.b.i][15] +
            sol[sys.Q1.e.i][15] +
            sol[sys.Q1.c.i][15] +
            sol[sys.Q1.s.i][15],
        0.0, atol = 1.0e-16
    )
end

@testset "PNP Tests" begin
    @component function SimplePNPCircuit(; name, V_cc = 0.0, V_b = 0.0)
        systems = @named begin
            Q1 = PNP()
            Vcc = Voltage()
            Vb = Voltage()
            ground = Ground()

            Vcc_const = Constant(k = V_cc)
            Vb_const = Constant(k = V_b)
        end
        pars = @parameters begin
            V_cc = V_cc
            V_b = V_b
        end
        eqs = [
            #voltage sources
            connect(Vcc_const.output, Vcc.V)
            connect(Vb_const.output, Vb.V)

            #ground connections
            connect(Vcc.n, Vb.n, ground.g, Q1.e)

            #other stuff
            connect(Vcc.p, Q1.c)
            connect(Vb.p, Q1.b)
        ]
        return System(eqs, t, [], pars; name, systems)
    end

    @mtkcompile sys = SimplePNPCircuit(V_cc = 3.0, V_b = 0.7)

    prob = ODEProblem(sys, Pair[], (0.0, 10.0))
    sol = solve(prob)

    # make sure KCL is true
    @test sol[sys.Q1.b.i][1] + sol[sys.Q1.e.i][1] + sol[sys.Q1.c.i][1] ≈ 0.0

    # test PNP with substrate
    @component function SimplePNPCircuitSubstrate(; name, V_cc = 0.0, V_b = 0.0)
        systems = @named begin
            Q1 = PNP(use_substrate = true)
            Vcc = Voltage()
            Vb = Voltage()
            ground = Ground()
            R1 = Resistor(R = 1000)

            Vcc_sine = Sine(frequency = 0.5)
            Vb_const = Constant(k = V_b)
        end
        pars = @parameters begin
            V_cc = V_cc
            V_b = V_b
        end
        eqs = [
            #voltage sources
            connect(Vcc_sine.output, Vcc.V)
            connect(Vb_const.output, Vb.V)

            #ground connections
            connect(Vcc.n, Vb.n, ground.g, Q1.e, Q1.s)

            #other stuff
            connect(Vcc.p, R1.p)
            connect(R1.n, Q1.c)
            connect(Vb.p, Q1.b)
        ]
        return System(eqs, t, [], pars; name, systems)
    end

    @mtkcompile sys = SimplePNPCircuitSubstrate(V_b = 0.7)

    prob = ODEProblem(sys, [sys.Q1.c.i => 0.0], (0.0, 10.0); guesses = [sys.Q1.I_sub => 1.0])
    sol = solve(prob)

    @test isapprox(
        sol[sys.Q1.b.i][15] +
            sol[sys.Q1.e.i][15] +
            sol[sys.Q1.c.i][15] +
            sol[sys.Q1.s.i][15],
        0.0,
        atol = 1.0e-16
    )
end

@testset "BJT emission coefficients" begin
    # C_DE/C_DC are defined as Tau_f/Tau_r times the derivative of the
    # transport currents, so ICC/IEC must use NF/NR.
    ev(x, d) = Symbolics.unwrap_const(
        Symbolics.unwrap(Symbolics.substitute(x, d; fold = Val(true)))
    )

    @named npn = NPN()
    eqs = equations(System(Equation[], t; systems = [npn], name = :w))
    rhs(v) = only(eq.rhs for eq in eqs if isequal(eq.lhs, v))
    for nf in (1.0, 2.0), v_be in (0.0, 0.4)
        d = Dict(
            npn.Is => 1.0, npn.V_T => 1.0, npn.Tau_f => 1.0,
            npn.NF => nf, npn.V_BE => v_be
        )
        @test ev(rhs(npn.ICC), d) ≈
            ev(npn.Is * (exp(npn.V_BE / (npn.NF * npn.V_T)) - 1), d)
        @test ev(rhs(npn.C_DE), d) ≈
            ev(npn.Tau_f * Symbolics.derivative(rhs(npn.ICC), npn.V_BE), d)
    end
    for nr in (1.0, 3.0), v_bc in (0.0, -0.4)
        d = Dict(
            npn.Is => 1.0, npn.V_T => 1.0, npn.Tau_r => 1.0,
            npn.NR => nr, npn.V_BC => v_bc
        )
        @test ev(rhs(npn.IEC), d) ≈
            ev(npn.Is * (exp(npn.V_BC / (npn.NR * npn.V_T)) - 1), d)
        @test ev(rhs(npn.C_DC), d) ≈
            ev(npn.Tau_r * Symbolics.derivative(rhs(npn.IEC), npn.V_BC), d)
    end

    @named pnp = PNP()
    eqs = equations(System(Equation[], t; systems = [pnp], name = :w))
    rhs(v) = only(eq.rhs for eq in eqs if isequal(eq.lhs, v))
    for nf in (1.0, 2.0), v_eb in (0.0, 0.4)
        d = Dict(
            pnp.Is => 1.0, pnp.V_T => 1.0, pnp.Tau_f => 1.0,
            pnp.NF => nf, pnp.V_EB => v_eb
        )
        @test ev(rhs(pnp.ICC), d) ≈
            ev(pnp.Is * (exp(pnp.V_EB / (pnp.NF * pnp.V_T)) - 1), d)
        @test ev(rhs(pnp.C_DE), d) ≈
            ev(pnp.Tau_f * Symbolics.derivative(rhs(pnp.ICC), pnp.V_EB), d)
    end
    for nr in (1.0, 3.0), v_cb in (0.0, -0.4)
        d = Dict(
            pnp.Is => 1.0, pnp.V_T => 1.0, pnp.Tau_r => 1.0,
            pnp.NR => nr, pnp.V_CB => v_cb
        )
        @test ev(rhs(pnp.IEC), d) ≈
            ev(pnp.Is * (exp(pnp.V_CB / (pnp.NR * pnp.V_T)) - 1), d)
        @test ev(rhs(pnp.C_DC), d) ≈
            ev(pnp.Tau_r * Symbolics.derivative(rhs(pnp.IEC), pnp.V_CB), d)
    end
end
