using Test
using TrafficJamSimulation

@testset "Optimal velocity" begin
    p = OVMParams()
    @test optimal_velocity(0.0, p) ≈ 0.0 atol=1e-12
    @test 0 < optimal_velocity(8.0, p) < optimal_velocity(12.0, p) < p.max_speed
    @test_throws ArgumentError optimal_velocity(-1.0, p)
end

@testset "Periodic ring and car conservation" begin
    p = OVMParams()
    spacing = p.road_length / p.n_cars
    x = [(i - 1) * spacing for i in 1:p.n_cars]
    @test all(isapprox.(headways(x, p), spacing; atol=1e-10))
    @test sum(headways(x, p)) ≈ p.road_length atol=1e-10
end

@testset "Uniform solution" begin
    p = OVMParams()
    result = simulate_ovm(p; dt=0.02, t_final=4.0, perturbation=0.0)
    @test length(result.times) == 5
    @test maximum(abs.(result.speeds .- result.speeds[:, 1:1])) < 1e-10
    @test maximum(abs.(result.headways .- p.road_length / p.n_cars)) < 1e-10
end

@testset "Perturbed solution and reproducibility" begin
    p = OVMParams()
    result = simulate_ovm(p; dt=0.02, t_final=10.0, perturbation=0.2)
    again = simulate_ovm(p; dt=0.02, t_final=10.0, perturbation=0.2)
    @test result.positions == again.positions
    @test result.speeds == again.speeds
    @test minimum(result.headways) > 0.0
    @test maximum(abs.(vec(sum(result.headways; dims=1)) .- p.road_length)) < 1e-8
    @test maximum(result.speeds[:, end]) - minimum(result.speeds[:, end]) > 0
end

@testset "Time-step consistency (short run)" begin
    p = OVMParams()
    coarse = simulate_ovm(p; dt=0.02, t_final=5.0, perturbation=0.1)
    fine = simulate_ovm(p; dt=0.01, t_final=5.0, perturbation=0.1)
    @test maximum(abs.(coarse.speeds[:, end] .- fine.speeds[:, end])) < 0.10
end

include("test_spacetime.jl")
include("test_wavespeed.jl")
include("test_stability.jl")
include("test_animation.jl")
include("test_experiment.jl")
include("test_coarsening.jl")
include("test_lwr.jl")
include("test_asymmetric.jl")
include("test_continuum.jl")
