using NBodySimulator, StaticArrays, Test
using OrdinaryDiffEqSymplecticRK: VelocityVerlet

struct CustomPotentialParameters <: PotentialParameters
    a::AbstractFloat
end

import NBodySimulator.get_accelerating_function
function get_accelerating_function(
        p::CustomPotentialParameters,
        simulation::NBodySimulation
    )
    return (dv, u, v, t, i) -> begin
        custom_accel = SVector(p.a, 0.0, 0.0)
        dv .= custom_accel
    end
end

struct DampedSpring <: PotentialParameters end

function get_accelerating_function(::DampedSpring, ::NBodySimulation)
    return (dv, u, v, t, i) -> (dv[1] -= u[1, i] + 2 * v[1, i])
end

struct ConstantDrive <: PotentialParameters end

function get_accelerating_function(::ConstantDrive, ::NBodySimulation)
    return (dv, u, v, t, i) -> (dv[1] += 1)
end

@testset "First-order ODE with combined custom potentials" begin
    bodies = [
        MassBody(SVector(1.0, 0.0, 0.0), SVector(2.0, 0.0, 0.0), 1.0),
        MassBody(SVector(-2.0, 0.0, 0.0), SVector(1.0, 0.0, 0.0), 1.0),
    ]
    system = PotentialNBodySystem(
        bodies, Dict{Symbol, PotentialParameters}(:spring => DampedSpring(), :drive => ConstantDrive())
    )
    problem = ODEProblem(NBodySimulation(system, (0.0, 1.0)))
    initial = copy(problem.u0)
    derivative = similar(initial)
    problem.f(derivative, problem.u0, problem.p, 0.0)
    @test derivative == [2.0 1.0 -4.0 1.0; 0.0 0.0 0.0 0.0; 0.0 0.0 0.0 0.0]
    @test problem.u0 == initial

    solution = solve(problem, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
    @test successful_retcode(solution)
    @test solution.u[end][1, :] ≈ [1.0, 1.0, 0.0, 0.0] + [2.0, -5.0, 0.0, 3.0] / exp(1)
end

function first_order_rhs(problem)
    (; f, u0, p) = problem
    du = similar(u0)
    f(du, u0, p, 0.0)
    bytes = @allocated f(du, u0, p, 0.0)
    return du, bytes
end

@testset "First-order RHS allocations" begin
    bodies = [
        MassBody(SVector(Float64(i), 0.0, 0.0), SVector(0.0, Float64(i), 0.0), 1.0)
            for i in 1:50
    ]
    free_flight = PotentialNBodySystem(bodies; potentials = Symbol[])
    problem = ODEProblem(NBodySimulation(free_flight, (0.0, 1.0)))
    derivative, bytes = first_order_rhs(problem)
    @test derivative == hcat(reduce(hcat, (body.v for body in bodies)), zeros(3, 50))
    @test bytes < sizeof(problem.u0) ÷ 2

    combined = PotentialNBodySystem(
        bodies, Dict{Symbol, PotentialParameters}(:spring => DampedSpring(), :drive => ConstantDrive())
    )
    problem = ODEProblem(NBodySimulation(combined, (0.0, 1.0)))
    _, bytes = first_order_rhs(problem)
    @test bytes < 2 * sizeof(problem.u0)
end

m1 = 1.0
m2 = 1.0

t1 = 0.0
t2 = 1.0
τ = (t2 - t1) / 100

p1 = MassBody(SVector(1, 0.0, 0.0), SVector(0.0, 0.0, 0.0), m1)
p2 = MassBody(SVector(-1, 0.0, 0.0), SVector(0.0, 0.0, 0.0), m2)

parameters = CustomPotentialParameters(1.5)
system = PotentialNBodySystem([p1, p2], Dict(:custom_potential_params => parameters))
simulation = NBodySimulation(system, (t1, t2))

acceleration! = get_accelerating_function(parameters, simulation)
dv = zeros(3)
u = reduce(hcat, (p1.r, p2.r))
v = reduce(hcat, (p1.v, p2.v))
acceleration!(dv, u, v, t1, 1)
@test dv == [1.5, 0.0, 0.0]

simResult = run_simulation(simulation, VelocityVerlet(), dt = τ)

v2 = get_velocity(simResult, t2, 1)
r2 = get_position(simResult, t2, 1)

ε = 1.0e-6
@test 1.5 ≈ v2[1] atol = ε
@test 1.75 ≈ r2[1] atol = ε

potential_system = PotentialNBodySystem(
    [p1, p2];
    potentials = [
        :lennard_jones,
        :electrostatic,
        :gravitational,
        :magnetostatic,
    ]
)
@test sprint(io -> show(io, potential_system)) ==
    "Potentials: \nLennard-Jones:\n\tϵ:1.0\n\tσ:1.0\n\tR:2.5\nElectrostatic:\n\tk:9.0e9\nMagnetostatic:\n\tμ/4π:1.0e-7\nGravitational:\n\tG:6.67408e-11\n"
