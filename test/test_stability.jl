include(joinpath(@__DIR__, "..", "src", "Stability.jl"))
using .Stability

@testset "Stability: theory" begin
    p = OVMParams()
    for h in (5.0, 10.0, 14.0)      # analytic slope vs central difference
        fd = (optimal_velocity(h + 1e-5, p) - optimal_velocity(h - 1e-5, p)) / 2e-5
        @test velocity_slope(h, p) ≈ fd rtol=1e-8
    end
    slope = velocity_slope(p.road_length / p.n_cars, p)
    for m in (1, 4, 11), l in mode_eigenvalues(p, m)
        residual = l^2 + 3.0 * l - 3.0 * slope * (cis(2pi * m / 22) - 1)
        @test abs(residual) < 1e-10
    end
    @test critical_response(p) ≈ 4.5968 atol=1e-4
    for n in (15, 19, 22, 30, 36)   # closed form is where the growth rate changes sign
        ac = critical_response(OVMParams(n_cars=n))
        @test growth_rate(OVMParams(n_cars=n, response_rate=0.999ac)).rate > 0
        @test growth_rate(OVMParams(n_cars=n, response_rate=1.001ac)).rate < 0
    end
    # the Euler boundary converges to the exact one at first order
    d1 = critical_response(p; dt=0.01) - critical_response(p)
    d2 = critical_response(p; dt=0.005) - critical_response(p)
    @test d1 > 0
    @test d1 / d2 ≈ 2 atol=0.05
    @test_throws ArgumentError mode_eigenvalues(p, 0)
end

@testset "Stability: growth rate in the simulation matches linear theory" begin
    for (n, a) in ((22, 3.0), (22, 4.0), (22, 6.0), (19, 2.0), (28, 2.5), (15, 3.0))
        p = OVMParams(n_cars=n, response_rate=a)
        r = simulate_ovm(p; dt=0.01, t_final=100.0, perturbation=1e-6, record_every=10)
        fit = fit_growth_rate(r.times, mode_amplitudes(r, p.road_length, 1),
                              max_disturbance(r, p.road_length))
        @test fit !== nothing
        @test fit.rate ≈ mode_growth_rate(p, 1; dt=0.01) atol=2e-4
    end
end

@testset "Given initial state" begin
    p = OVMParams()
    b = p.road_length / p.n_cars
    x = [(i - 1) * b for i in 1:p.n_cars]; x[1] += 0.2
    v = fill(optimal_velocity(b, p), p.n_cars)
    x_before = copy(x)
    given = simulate_ovm(p; t_final=5.0, initial_state=(positions=x, speeds=v))
    default = simulate_ovm(p; t_final=5.0, perturbation=0.2)
    @test given.positions == default.positions && given.speeds == default.speeds
    @test x == x_before                                  # caller's data untouched
    @test_throws DimensionMismatch simulate_ovm(p; initial_state=(positions=x[1:3], speeds=v))
    @test_throws ArgumentError simulate_ovm(p; initial_state=(positions=reverse(x), speeds=v))
    @test_throws ArgumentError simulate_ovm(p; initial_state=(positions=x, speeds=-v))
end

@testset "Linearly stable, yet a pre-formed jam survives (N = 18, a = 3)" begin
    p = OVMParams(n_cars=18)
    @test growth_rate(p; dt=0.01).rate < 0
    gaps = [j <= 4 ? 5.6 : (p.road_length - 4 * 5.6) / 14 for j in 1:18]
    state = (positions=[0.0; cumsum(gaps[1:17])], speeds=optimal_velocity.(gaps, Ref(p)))
    spread(r) = maximum(r.speeds[:, end]) - minimum(r.speeds[:, end])
    cluster = simulate_ovm(p; dt=0.01, t_final=600.0, record_every=100, initial_state=state)
    small = simulate_ovm(p; dt=0.01, t_final=600.0, record_every=100)
    @test spread(cluster) > 10.0
    @test spread(small) < 0.05
end

@testset "Stability: outcome labels" begin
    t = collect(0.0:1.0:400.0)
    @test classify_outcome(t, fill(10.0, length(t))) == :jam
    @test classify_outcome(t, 0.04 .* exp.(-0.01 .* t)) == :decayed
    @test classify_outcome(t, 0.001 .* exp.(0.005 .* t)) == :undecided   # slow growth
    @test classify_outcome(t, 0.01 .* t) == :undecided                   # still growing
    @test_throws ArgumentError classify_outcome(t[1:100], t[1:100])
end

@testset "Stability: fitting rules" begin
    t = collect(0.0:1.0:100.0)
    amp = 1e-6 .* exp.(0.05 .* t)
    @test fit_growth_rate(t, amp, amp).rate ≈ 0.05
    # small fitted mode but large total disturbance: not the linear regime
    @test fit_growth_rate(t, amp, fill(1.0, length(t))) === nothing
end
