using ModelingToolkit, OrdinaryDiffEq
using SciMLBase
using ModelingToolkitStandardLibrary.Blocks
using ModelingToolkit: t_nounits as t
using ModelingToolkitStandardLibrary.Blocks: _dead_zone
using OrdinaryDiffEq: ReturnCode.Success
using OrdinaryDiffEqRosenbrock: Rodas4

@testset "Limiter" begin
    @testset "Constant" begin
        @named c = Constant(; k = 1)
        @named int = Integrator(; k = 1)
        @named sat = Limiter(; y_min = -0.6, y_max = 0.8)
        @named model = System(
            [
                connect(c.output, int.input),
                connect(int.output, sat.input),
            ],
            t,
            systems = [int, c, sat]
        )
        sys = mtkcompile(model)
        prob = ODEProblem(sys, [int.x => 1.0], (0.0, 1.0))

        sol = solve(prob, Rodas4())
        @test SciMLBase.successful_retcode(sol)
        @test sol[int.output.u][end] ≈ 2
        @test sol[sat.output.u][end] ≈ 0.8
    end

    @testset "Sine" begin
        y_min, y_max = -0.3, 0.5
        @named source = Sine(; frequency = 1 / 2)
        @named lim = Limiter(; y_max = y_max, y_min = y_min)
        @named int = Integrator(; k = 1)
        @named iosys = System(
            [
                connect(source.output, lim.input),
                connect(lim.output, int.input),
            ],
            t,
            systems = [source, lim, int]
        )
        sys = mtkcompile(iosys)

        prob = ODEProblem(sys, unknowns(sys) .=> 0.0, (0.0, 10.0))

        sol = solve(prob, Rodas4())
        @test SciMLBase.successful_retcode(sol)
        @test all(abs.(sol[lim.output.u]) .<= 0.5)
        @test all(
            isapprox.(
                sol[lim.output.u], clamp.(sol[source.output.u], y_min, y_max),
                atol = 1.0e-2
            )
        )

        # Plots.plot(sol; vars=[source.output.u, lim.output.u])
        # Plots.scatter(sol[source.output.u], sol[lim.output.u])
        # Plots.scatter!(sol[source.output.u], clamp.(sol[source.output.u], y_min, y_max))
    end
end

@testset "DeadZone" begin
    @testset "Constant" begin
        @named c = Constant(; k = 1)
        @named int = Integrator(; k = 1)
        @named dz = DeadZone(; u_min = -2, u_max = 1)
        @named model = System(
            [
                connect(c.output, int.input),
                connect(int.output, dz.input),
            ],
            t,
            systems = [int, c, dz]
        )
        sys = mtkcompile(model)
        prob = ODEProblem(sys, [int.x => 1.0], (0.0, 1.0))
        sol = solve(prob, Rodas4())

        @test SciMLBase.successful_retcode(sol)
        @test all(sol[int.output.u][end] .≈ 2)
    end

    @testset "Sine" begin
        u_min, u_max = -2, 1
        @named source = Sine(; amplitude = 3, frequency = 1 / 2)
        @named dz = DeadZone(; u_min = u_min, u_max = u_max)
        @named int = Integrator(; k = 1)
        @named model = System(
            [
                connect(source.output, dz.input),
                connect(dz.output, int.input),
            ],
            t,
            systems = [int, source, dz]
        )
        sys = mtkcompile(model)
        prob = ODEProblem(sys, [int.x => 1.0], (0.0, 10.0))
        sol = solve(prob, Rodas4())

        @test SciMLBase.successful_retcode(sol)
        @test all(sol[dz.output.u] .<= 2)
        @test all(sol[dz.output.u] .>= -1)
        @test all(
            isapprox.(
                sol[dz.output.u],
                _dead_zone.(sol[source.output.u], u_min, u_max), atol = 1.0e-2
            )
        )

        # Plots.plot(sol; vars=[source.output.u, dz.output.u])
        # Plots.scatter(sol[source.output.u], sol[dz.output.u])
        # Plots.scatter!(sol[source.output.u], _dead_zone.(sol[source.output.u], u_min, u_max))
    end
end

@testset "SlewRateLimiter" begin
    @named source = Sine(; frequency = 1 / 2)
    @named rl = SlewRateLimiter(; rising = 1, falling = -1, Td = 0.001, y_start = -1 / 3)
    @named iosys = System(
        [
            connect(source.output, rl.input),
        ],
        t,
        systems = [source, rl]
    )
    sys = mtkcompile(iosys)

    prob = ODEProblem(sys, Pair[], (0.0, 10.0))

    tS = 0.01
    sol = solve(prob, Rodas4(), saveat = tS, abstol = 1.0e-10, reltol = 1.0e-10)
    @test SciMLBase.successful_retcode(sol)
    @test all(abs.(sol[rl.output.u]) .<= 0.51)
    @test all(-1 - 1.0e-5 .<= diff(sol[rl.output.u]) ./ tS .<= 1 + 1.0e-5) # just an approximation
end

@testset "SlewRateLimiter with symbolic defaults" begin
    @parameters rate = 1.0 time_constant = 0.001 initial_output = 0.125
    @named source = Constant(; k = -1.0)
    @named limiter = SlewRateLimiter(;
        rising = rate, Td = time_constant, y_start = initial_output
    )
    @named model = System(
        [connect(source.output, limiter.input)], t, [], [rate, time_constant, initial_output];
        systems = [source, limiter]
    )
    sys = mtkcompile(model)
    prob = ODEProblem(sys, [sys.rate => 0.5], (0.0, 0.5))
    sol = solve(prob, Rodas4())
    @test SciMLBase.successful_retcode(sol)
    # The falling rate is -0.5 throughout this interval, so y(t) = 0.125 - 0.5t.
    @test sol[sys.limiter.output.u][end] ≈ -0.125

    @parameters lower = -0.5
    @named falling_limiter = SlewRateLimiter(; falling = lower)
    @test falling_limiter isa System
    @test_throws ArgumentError SlewRateLimiter(; name = :limiter, rising = -1, falling = 0)
    @test_throws ArgumentError SlewRateLimiter(; name = :limiter, Td = 0)
    @test_throws ArgumentError SlewRateLimiter(; name = :limiter, Td = Num(-1))
    @test_throws ArgumentError SlewRateLimiter(;
        name = :limiter, rising = Num(-1), falling = 0
    )
    @test SlewRateLimiter(;
        name = :limiter, rising = Num(1), falling = Num(1), Td = Num(1)
    ) isa System

    @parameters unsaturated_td = 1.0 unsaturated_y0 = 0.25
    @named step_source = Constant(; k = 2.0)
    @named unsaturated = SlewRateLimiter(;
        rising = 10.0, falling = -10.0, Td = unsaturated_td, y_start = unsaturated_y0
    )
    @named unsaturated_model = System(
        [connect(step_source.output, unsaturated.input)],
        t,
        [],
        [unsaturated_td, unsaturated_y0];
        systems = [step_source, unsaturated]
    )
    usys = mtkcompile(unsaturated_model)
    uprob = ODEProblem(usys, [usys.unsaturated_td => 0.5], (0.0, 0.2))
    usol = solve(uprob, Rodas4(), abstol = 1.0e-10, reltol = 1.0e-10)
    @test SciMLBase.successful_retcode(usol)
    @test usol[usys.unsaturated.output.u][end] ≈ 2 - 1.75 * exp(-0.4)
end
