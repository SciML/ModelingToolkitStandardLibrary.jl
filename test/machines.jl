using ModelingToolkitStandardLibrary.Electrical
using ModelingToolkitStandardLibrary.Electrical.Machines
using ModelingToolkitStandardLibrary.Mechanical.Rotational
using ModelingToolkitStandardLibrary.Blocks
using ModelingToolkit, OrdinaryDiffEq, Test
using ModelingToolkit: t_nounits as t
using OrdinaryDiffEq: ReturnCode.Success
using OrdinaryDiffEqRosenbrock: Rodas4

# local mean (Statistics is not a test dependency of this package)
avg(x) = sum(x) / length(x)

# Machine under test (small surface PMSM)
R = 0.5
Ls = 1.0e-3
lambda = 0.01
pp = 4
Jr = 1.0e-4
Dr = 1.0e-4

@testset "PMSM: back-EMF constant" begin
    # Spin the shaft at a fixed speed; the PM back-EMF is then a balanced
    # 3-phase set of amplitude lambda*p*w0 (independent of stator load,
    # since e_x is an explicit function of speed and rotor angle).
    R = 0.7
    Ls = 1.2e-3
    lambda = 0.012
    pp = 3
    Dr = 1.5e-4
    w0 = 100.0
    load_resistance = 10.0
    electrical_speed = pp * w0
    A = lambda * pp * w0                      # expected back-EMF amplitude

    systems = @named begin
        machine = PMSM(
            R = R, Ls = Ls, lambda = lambda, p = pp,
            Jr = Jr, Dr = Dr
        )
        speed = Speed(exact = true)
        wref = Constant(k = w0)
        fixed = Fixed()
        ra = Resistor(R = load_resistance)
        rb = Resistor(R = load_resistance)
        rc = Resistor(R = load_resistance)
        ground = Ground()
    end
    connections = [
        connect(wref.output, speed.w_ref)
        connect(speed.flange, machine.flange)
        connect(machine.support, fixed.flange)
        connect(machine.pin_a, ra.p)
        connect(machine.pin_b, rb.p)
        connect(machine.pin_c, rc.p)
        connect(ra.n, rb.n, rc.n, ground.g)
    ]
    @named model = System(connections, t; systems)
    sys = mtkcompile(model)
    prob = ODEProblem(sys, unknowns(sys) .=> 0.0, (0.0, 0.1))
    sol = solve(prob, Rodas4(); abstol = 1.0e-9, reltol = 1.0e-7)
    @test sol.retcode == Success

    # Uniform samples over one electrical period after the current transient.
    times = range(0.03; step = 2 * pi / (256 * electrical_speed), length = 256)
    ea = sol.(times; idxs = sys.machine.e_a)
    eb = sol.(times; idxs = sys.machine.e_b)
    ec = sol.(times; idxs = sys.machine.e_c)

    # amplitude over a full electrical period
    @test maximum(ea) ≈ A rtol = 2.0e-2
    @test minimum(ea) ≈ -A rtol = 2.0e-2
    # balanced 3-phase invariant (sampling-robust): Σ e² = 3/2 · A²
    @test avg(ea .^ 2 .+ eb .^ 2 .+ ec .^ 2) ≈ 1.5 * A^2 rtol = 2.0e-2
    # isolated wye: phase currents sum to zero
    sumi = sol[sys.machine.i_a] .+ sol[sys.machine.i_b] .+ sol[sys.machine.i_c]
    @test maximum(abs.(sumi)) < 1.0e-8

    total_resistance = R + load_resistance
    reactance = electrical_speed * Ls
    current_amplitude = A / hypot(total_resistance, reactance)
    phase_lag = atan(reactance, total_resistance)
    ia = sol.(times; idxs = sys.machine.i_a)
    ib = sol.(times; idxs = sys.machine.i_b)
    ic = sol.(times; idxs = sys.machine.i_c)
    for (current, phase_offset) in zip((ia, ib, ic), (0.0, -2 * pi / 3, 2 * pi / 3))
        expected = current_amplitude .* sin.(electrical_speed .* times .+ phase_offset .- phase_lag)
        @test maximum(abs, current .- expected) < 0.005 * current_amplitude
    end
    shaft_power = w0 .* sol.(times; idxs = sys.machine.flange.tau)
    electrical_dissipation = total_resistance * avg(ia .^ 2 .+ ib .^ 2 .+ ic .^ 2)
    @test avg(shaft_power) ≈ electrical_dissipation + Dr * w0^2 rtol = 5.0e-3
end

@testset "PMSM: locked-rotor q-axis torque" begin
    # Rotor locked at theta_e = 0; inject a balanced q-axis current set
    # (0, -Iq, +Iq). Closed form magnitude: |tau_e| = sqrt(3)·p·lambda·Iq.
    Iq = 5.0

    # Single line-to-line current source (pin_b -> pin_c) gives
    # i_b = -Iq, i_c = +Iq, i_a = 0 -- consistent with the isolated wye
    # (3 sources would make Σi = 0 redundant -> structurally singular).
    systems = @named begin
        machine = PMSM(
            R = R, Ls = Ls, lambda = lambda, p = pp,
            Jr = Jr, Dr = Dr
        )
        fixed_shaft = Fixed()
        fixed_house = Fixed()
        isrc = Current()
        iq = Constant(k = Iq)
        ground = Ground()
    end
    connections = [
        connect(machine.flange, fixed_shaft.flange)
        connect(machine.support, fixed_house.flange)
        connect(iq.output, isrc.I)
        connect(isrc.p, machine.pin_b)
        connect(isrc.n, machine.pin_c)
        connect(machine.pin_a, ground.g)
    ]

    @named model = System(connections, t; systems)
    sys = mtkcompile(model)
    prob = ODEProblem(sys, unknowns(sys) .=> 0.0, (0.0, 0.05))
    sol = solve(prob, Rodas4())
    @test sol.retcode == Success

    expected_torque_magnitude = sqrt(3) * pp * lambda * Iq
    @test abs(sol[sys.machine.tau_e][end]) ≈ expected_torque_magnitude rtol = 1.0e-3
    @test sol[sys.machine.tau_e][end] ≈ -expected_torque_magnitude rtol = 1.0e-3
    @test sol[sys.machine.support.tau][end] ≈ -expected_torque_magnitude rtol = 1.0e-3
    @test sol[sys.machine.psi_a][end] ≈ lambda atol = 1.0e-10
    @test sol[sys.machine.psi_b][end] ≈ -lambda / 2 - Ls * Iq atol = 1.0e-10
    @test sol[sys.machine.psi_c][end] ≈ -lambda / 2 + Ls * Iq atol = 1.0e-10
    # isolated wye: phase currents sum to zero
    @test abs(
        sol[sys.machine.i_a][end] + sol[sys.machine.i_b][end] +
            sol[sys.machine.i_c][end]
    ) < 1.0e-8
end

@testset "PMSM: rotor inertia with co-rotating housing" begin
    w0 = 10.0
    acceleration = 1000.0

    @named machine = PMSM(Jr = Jr, Dr = 0.0)
    @named drive = Position(exact = true)
    @named ra = Resistor(R = 10.0)
    @named rb = Resistor(R = 10.0)
    @named rc = Resistor(R = 10.0)
    @named ground = Ground()

    @named model = System(
        [
            drive.phi_ref.u ~ w0 * t + acceleration * t^2 / 2,
            connect(drive.flange, machine.flange, machine.support),
            connect(machine.pin_a, ra.p),
            connect(machine.pin_b, rb.p),
            connect(machine.pin_c, rc.p),
            connect(ra.n, rb.n, rc.n, ground.g),
        ], t; systems = [machine, drive, ra, rb, rc, ground]
    )
    sys = mtkcompile(model)
    prob = ODEProblem(sys, unknowns(sys) .=> 0.0, (0.0, 0.02))
    sol = solve(prob, Rodas4(); saveat = 0.01)
    @test sol.retcode == Success

    shaft_torque = sol[sys.machine.flange.tau]
    housing_torque = sol[sys.machine.support.tau]
    absolute_speed = w0 .+ acceleration .* sol.t
    @test maximum(abs, sol[sys.machine.w]) < 1.0e-10
    @test shaft_torque ≈ fill(Jr * acceleration, length(sol.t))
    @test maximum(abs, housing_torque) < 1.0e-10
    @test (shaft_torque .+ housing_torque) .* absolute_speed ≈
        Jr * acceleration .* absolute_speed
end
