@safetestset "Interface Compatibility" begin
    using CommonSolve: solve
    using NBodySimulator, StaticArrays
    using OrdinaryDiffEqTsit5: Tsit5
    using SciMLBase: SecondOrderODEProblem

    @testset "BigFloat support" begin
        # Create bodies with BigFloat coordinates
        body1 = MassBody(
            SVector(big"1.0", big"0.0", big"0.0"),
            SVector(big"0.0", big"0.5", big"0.0"), big"1.0"
        )
        body2 = MassBody(
            SVector(big"-1.0", big"0.0", big"0.0"),
            SVector(big"0.0", big"-0.5", big"0.0"), big"1.0"
        )

        @test eltype(body1.r) == BigFloat
        @test eltype(body1.v) == BigFloat
        @test typeof(body1.m) == BigFloat

        # Create a gravitational system with BigFloat
        system = GravitationalSystem([body1, body2], big"1.0")
        @test typeof(system.G) == BigFloat

        # Create simulation with BigFloat time span and kb
        simulation = NBodySimulation(
            system, (big"0.0", big"1.0"), InfiniteBox(),
            big"1.38e-23"
        )
        @test typeof(simulation.tspan[1]) == BigFloat

        # Create ODE problem and verify element types are preserved
        prob = SecondOrderODEProblem(simulation)
        @test eltype(prob.u0) == BigFloat

        # Solve and verify solution maintains BigFloat precision
        sol = solve(prob, Tsit5(), dt = big"0.01", adaptive = false, save_everystep = false)
        @test eltype(sol.u[end]) == BigFloat
    end

    @testset "Float32 support" begin
        # Create bodies with Float32 coordinates
        body1 = MassBody(
            SVector(1.0f0, 0.0f0, 0.0f0),
            SVector(0.0f0, 0.5f0, 0.0f0), 1.0f0
        )
        body2 = MassBody(
            SVector(-1.0f0, 0.0f0, 0.0f0),
            SVector(0.0f0, -0.5f0, 0.0f0), 1.0f0
        )

        @test eltype(body1.r) == Float32
        @test eltype(body1.v) == Float32
        @test typeof(body1.m) == Float32

        # Create a gravitational system with Float32
        system = GravitationalSystem([body1, body2], 1.0f0)
        @test typeof(system.G) == Float32

        # Create simulation with Float32 time span and kb
        simulation = NBodySimulation(system, (0.0f0, 1.0f0), InfiniteBox(), 1.38f-23)

        # Create ODE problem and verify element types are preserved
        prob = SecondOrderODEProblem(simulation)
        @test eltype(prob.u0) == Float32

        # Solve and verify solution maintains Float32 precision
        sol = solve(prob, Tsit5(), dt = 0.01f0, adaptive = false, save_everystep = false)
        @test eltype(sol.u[end]) == Float32
    end

    @testset "Lennard-Jones BigFloat support" begin
        # Test that Lennard-Jones potential also works with BigFloat
        body1 = MassBody(
            SVector(big"0.0", big"0.0", big"0.0"),
            SVector(big"0.0", big"0.0", big"0.0"), big"1.0"
        )
        body2 = MassBody(
            SVector(big"2.0", big"0.0", big"0.0"),
            SVector(big"0.0", big"0.0", big"0.0"), big"1.0"
        )

        lj = LennardJonesParameters(big"1.0", big"1.0", big"2.5")
        potentials = Dict{Symbol, PotentialParameters}(:lennard_jones => lj)
        system = PotentialNBodySystem([body1, body2], potentials)

        simulation = NBodySimulation(
            system, (big"0.0", big"0.1"), InfiniteBox(),
            big"1.38e-23"
        )
        prob = SecondOrderODEProblem(simulation)

        @test eltype(prob.u0) == BigFloat

        sol = solve(prob, Tsit5(), dt = big"0.001", adaptive = false, save_everystep = false)
        @test eltype(sol.u[end]) == BigFloat
    end

    @testset "Problem type does not depend on the system" begin
        # `solve` is compiled once per problem type. Different systems must therefore
        # build the same problem type, or every new system recompiles the integrator.
        bodies = [
            MassBody(SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 0.0), 1.0),
            MassBody(SVector(1.0, 0.0, 0.0), SVector(0.0, 1.0, 0.0), 1.0),
        ]
        gravitational = NBodySimulation(GravitationalSystem(bodies, 1.0), (0.0, 1.0))
        lennard_jones = NBodySimulation(
            PotentialNBodySystem(
                bodies, Dict(:lennard_jones => LennardJonesParameters(1.0, 0.5, 1.5))
            ),
            (0.0, 1.0), CubicPeriodicBoundaryConditions(4.0)
        )
        charged = NBodySimulation(
            ChargedParticles(
                [ChargedParticle(b.r, b.v, b.m, 1.0e-3) for b in bodies], 9.0e9
            ), (0.0, 1.0)
        )

        T = typeof(SecondOrderODEProblem(gravitational))
        @test typeof(SecondOrderODEProblem(lennard_jones)) === T
        @test typeof(SecondOrderODEProblem(charged)) === T

        # The type-erased right-hand side still integrates correctly: two unit masses
        # (G = 1) on a circular orbit of separation 1 each move at v = 1/sqrt(2)
        # (m v^2 / r = G m^2 / d^2 with r = d / 2) and return after T = 2 pi r / v.
        v = 1 / sqrt(2)
        period = pi * sqrt(2)
        circular = [
            MassBody(SVector(-0.5, 0.0, 0.0), SVector(0.0, -v, 0.0), 1.0),
            MassBody(SVector(0.5, 0.0, 0.0), SVector(0.0, v, 0.0), 1.0),
        ]
        orbit = NBodySimulation(GravitationalSystem(circular, 1.0), (0.0, period))
        result = run_simulation(orbit, Tsit5(), reltol = 1.0e-10, abstol = 1.0e-10)
        @test get_position(result, period) ≈ get_position(result, 0.0) atol = 1.0e-6
    end
end
