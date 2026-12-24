using ModelingToolkitStandardLibrary.Magnetic, ModelingToolkit, OrdinaryDiffEq, Test
using SciMLBase

import ModelingToolkitStandardLibrary.Electrical
import ModelingToolkitStandardLibrary.Blocks
import ModelingToolkitStandardLibrary.Magnetic
using ModelingToolkit, OrdinaryDiffEq, Test
using ModelingToolkit: t_nounits as t
using OrdinaryDiffEq: ReturnCode.Success
using OrdinaryDiffEqRosenbrock: Rodas4
# using Plots

@testset "Inductor" begin
    mu_air = 1
    l_air = 0.0001
    mu_Fe = 1000
    l_Fe = 4 * 0.065
    a = b = 0.25

    @named source = Blocks.Sine(amplitude = 230 * sqrt(2), frequency = 50, phase = pi / 2)
    @named voltage = Electrical.Voltage()
    @named r = Electrical.Resistor(R = 7.5)
    @named ground = Electrical.Ground()
    @named coil = Magnetic.FluxTubes.ElectroMagneticConverter(N = 600, Phi = 0.0)
    @named ground_m = Magnetic.FluxTubes.Ground()
    @named r_mAirPar = Magnetic.FluxTubes.ConstantReluctance(R_m = a * b * l_air * mu_air)
    @named r_mFe = Magnetic.FluxTubes.ConstantReluctance(R_m = a * b * l_Fe * mu_Fe)
    @named r_mLeak = Magnetic.FluxTubes.ConstantReluctance(R_m = 1.2e6)
    connections = [
        connect(source.output, voltage.V)
        connect(voltage.p, r.p)
        connect(r.n, coil.p)
        connect(voltage.n, coil.n)
        connect(coil.port_p, r_mLeak.port_p)
        connect(r_mLeak.port_p, r_mAirPar.port_p)
        connect(r_mAirPar.port_n, r_mFe.port_p)
        connect(r_mFe.port_n, r_mLeak.port_n)
        connect(r_mFe.port_n, coil.port_n)
        connect(ground.g, voltage.n)
        connect(ground_m.port, r_mFe.port_n)
    ]
    @named model = System(
        connections, t,
        systems = [
            source,
            r,
            ground,
            coil,
            ground_m,
            r_mAirPar,
            r_mFe,
            r_mLeak,
            voltage,
        ]
    )
    sys = mtkcompile(model)
    prob = ODEProblem(sys, Pair[], (0, 0.1))
    sol = solve(prob, Rodas4())

    # Plots.plot(sol; vars=[r.i])
    # Plots.plot(sol; vars=[r_mFe.V_m, r_mFe.Phi])

    @test SciMLBase.successful_retcode(sol)
    @test sol[r_mFe.Phi] == sol[r_mAirPar.Phi]
    coil_flux = sol[coil.port_p.Phi]
    leakage_flux = sol[r_mLeak.Phi]
    air_flux = sol[r_mAirPar.Phi]
    flux_balance = coil_flux + leakage_flux + air_flux
    flux_scale = maximum(maximum(abs, flux) for flux in (coil_flux, leakage_flux, air_flux))
    # Exact cancellation is lost when observables are reconstructed; four ULPs covers that
    # roundoff and the two additions.
    @test maximum(abs, flux_balance) <= 4 * eps(flux_scale)
end

# The instance name selects which flux coordinate `mtkcompile` retains, hence both names.
@testset "EddyCurrent $name" for name in (:ec, :zz)
    ec = Magnetic.FluxTubes.EddyCurrent(; name, Phi = 0.0, rho = 3.0, l = 2.0, A = 4.0)
    @named src = Magnetic.FluxTubes.ConstantMagneticPotentialDifference(V_m = 1.0)
    @named g = Magnetic.FluxTubes.Ground()
    @named model = System(
        [
            connect(src.port_p, ec.port_p),
            connect(ec.port_n, src.port_n),
            connect(src.port_n, g.port),
        ], t; systems = [src, ec, g]
    )
    sys = mtkcompile(model)
    ec = getproperty(sys, name)

    # Zero initial flux and a constant source V_m give Phi(1) = V_m * R.
    function check(prob, R, V_m)
        sol = solve(prob, Rodas4())
        @test sol.retcode == Success
        @test sol(1.0; idxs = ec.Phi) ≈ V_m * R
    end

    for (rho, l, A) in ((0.098e-6, 1.0, 1.0), (1.0, 1.0, 1.0), (1.0, 2.0, 1 / 2))
        prob = ODEProblem(sys, [ec.rho => rho, ec.l => l, ec.A => A], (0.0, 1.0))
        check(prob, rho * l / A, 1.0)
    end

    V_m = -2.0
    problem(op) = ODEProblem(sys, [sys.src.V_m => V_m; op], (0.0, 1.0))
    check(problem(Pair[]), 1.5, V_m)
    check(problem([ec.l => 8.0]), 6.0, V_m)
    check(problem([ec.A => 2.0]), 3.0, V_m)
    check(problem([ec.R => 7.0]), 7.0, V_m)
    check(problem([ec.R => 7.0, ec.l => 8.0]), 7.0, V_m)
    check(remake(problem(Pair[]); p = [ec.l => 8.0]), 6.0, V_m)

    # Geometry set in place on an existing problem reaches the dynamics.
    prob = problem(Pair[])
    prob.ps[ec.l] = 8.0
    check(prob, 6.0, V_m)

    # A measured resistance outranks the geometry and survives every partial `remake`.
    measured = problem([ec.R => 7.0])
    @test measured.ps[ec.R] ≈ 7.0
    for remade in (
            remake(measured),
            remake(measured; tspan = (0.0, 1.0)),
            remake(measured; p = [sys.src.V_m => 3.0]),
            remake(measured; p = [ec.rho => 6.0]),
            remake(measured; p = [ec.l => 8.0, sys.src.V_m => 3.0]),
        )
        @test remade.ps[ec.R] ≈ 7.0
        check(remade, 7.0, remade.ps[sys.src.V_m])
    end

    # A resistance given to `remake` replaces it, and later remakes keep the new value.
    replaced = remake(measured; p = [ec.R => 9.0])
    check(replaced, 9.0, V_m)
    check(remake(replaced; p = [sys.src.V_m => 3.0]), 9.0, 3.0)
    check(remake(replaced; p = [ec.A => 2.0]), 9.0, V_m)
end

@testset "EddyCurrent geometry from parent parameters, nested = $nested" for nested in
    (false, true)
    @parameters material_rho = 3.0 wire_l = 2.0 wire_A = 4.0
    @parameters wire_rho = (nested ? material_rho : 3.0)
    @named ec = Magnetic.FluxTubes.EddyCurrent(;
        Phi = 0.125, rho = wire_rho, l = wire_l, A = wire_A
    )
    @named src = Magnetic.FluxTubes.ConstantMagneticPotentialDifference(V_m = -2.0)
    @named g = Magnetic.FluxTubes.Ground()
    parameters = nested ? [material_rho, wire_rho, wire_l, wire_A] : [wire_rho, wire_l, wire_A]
    @named model = System(
        [
            connect(src.port_p, ec.port_p),
            connect(ec.port_n, src.port_n),
            connect(src.port_n, g.port),
        ], t, [], parameters; systems = [src, ec, g]
    )
    sys = mtkcompile(model)

    # Phi(0.75) = 0.125 + V_m * R * 0.75 with V_m = -2.
    function check(prob, R)
        sol = solve(prob, Rodas4())
        @test sol.retcode == Success
        @test sol(0.75; idxs = sys.ec.Phi) ≈ 0.125 - 2.0 * R * 0.75
    end

    prob = ODEProblem(sys, Pair[], (0.0, 0.75))
    measured = ODEProblem(sys, [sys.ec.R => 7.0], (0.0, 0.75))
    check(prob, 1.5)
    check(measured, 7.0)

    root = nested ? sys.material_rho : sys.wire_rho
    cases = ((root, 5.0, 2.5), (sys.wire_l, 8.0, 6.0), (sys.wire_A, 2.0, 3.0))
    for (parameter, value, R) in cases
        check(remake(prob; p = [parameter => value]), R)
        remade = remake(measured; p = [parameter => value])
        @test remade.ps[sys.ec.R] ≈ 7.0
        check(remade, 7.0)
    end
end
