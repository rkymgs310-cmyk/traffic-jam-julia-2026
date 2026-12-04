include(joinpath(@__DIR__, "..", "src", "Continuum.jl"))
using .Continuum

@testset "Continuum: FFT" begin
    x = ComplexF64[sin(0.7i) + 0.3im * cos(2i) for i in 1:16]
    direct = [sum(x[j+1] * cispi(-2 * j * k / 16) for j in 0:15) for k in 0:15]
    @test maximum(abs.(fft!(copy(x)) .- direct)) < 1e-12
    @test maximum(abs.(ifft!(fft!(copy(x))) .- x)) < 1e-13
    @test_throws ArgumentError fft!(zeros(ComplexF64, 12))
end

@testset "Continuum: long waves match the car-following operator" begin
    for (model, order) in ((:pade1, 3), (:taylor2, 3), (:pade2, 5))
        err(k) = abs(symbol(model, im * k) - symbol(:lattice, im * k))
        @test log2(err(0.1) / err(0.05)) ≈ order atol=0.1
    end
    # same long-wave stability limit a = 2V' for every model
    for model in (:lattice, :pade1, :pade2, :taylor2)
        @test growth_rate_continuum(model, 0.01, 1.9, 1.0) > 0
        @test growth_rate_continuum(model, 0.01, 2.1, 1.0) < 0
    end
    # short waves: pade1 damps them; taylor2 lets them grow without decaying
    # with k; pade2 grows them weakly, (72 dV / k^2)(2 dV / a - 1) for large k
    @test growth_rate_continuum(:pade1, 50.0, 3.0, 2.4) < 0
    @test growth_rate_continuum(:taylor2, 50.0, 3.0, 2.4) > 0.3
    for k in (200.0, 800.0)
        @test growth_rate_continuum(:pade2, k, 3.0, 2.4) ≈
              72 * 2.4 / k^2 * (2 * 2.4 / 3.0 - 1) rtol=0.02
    end
    @test growth_rate_continuum(:pade2, 200.0, 3.0, 1.0) < 0
end

@testset "Continuum: lattice symbol reproduces the car-following model" begin
    p = OVMParams(n_cars=16, road_length=160.0)
    V = h -> optimal_velocity(h, p)
    h0 = [10 + 2sin(2pi * i / 16) + 0.5cos(6pi * i / 16) for i in 1:16]
    v0 = V.(h0)
    spec = simulate_continuum((_, _, _) -> nothing, :lattice, V, 3.0, h0, v0;
                              dn=1.0, dt=0.01, t_end=10.0)
    x0 = [0.0; cumsum(h0[1:end-1])]
    cars = Main.Coarsening.rk4_run((_, _, _) -> false, p, x0, v0;
                                   dt=0.01, t_max=10.0, every=10^6)
    h = similar(x0)
    Main.Coarsening.ring_headways!(h, cars.x, p.road_length)
    @test maximum(abs.(spec.h .- h)) < 1e-9
    @test maximum(abs.(spec.v .- cars.v)) < 1e-9
    @test sum(spec.h) ≈ sum(h0) atol=1e-9
end

@testset "Continuum: tail rates and the exact pade1 front" begin
    p = OVMParams()
    exact = Main.Coarsening.tail_rates(3.0, 1.615, 0.662)
    same = tail_rates_continuum(:lattice, 3.0, 1.615, 0.662)
    @test same.minus ≈ exact.minus atol=1e-6
    @test same.plus ≈ exact.plus atol=1e-6
    front = pade1_front(3.0, p.max_speed, p.critical_gap, p.transition_width)
    @test front.speed == 1.5
    @test front.h_jam + front.h_free ≈ 2p.critical_gap
    u = front.h_free - p.critical_gap
    @test 1.5u ≈ p.max_speed / 2 * tanh(u / p.transition_width) atol=1e-10
    @test pade1_front(5.0, p.max_speed, p.critical_gap, p.transition_width) === nothing
    # pade2: all three nonzero roots satisfy the tail equation
    a, s, dV = 3.0, 1.609, 0.654
    r = tail_rates_continuum(:pade2, a, s, dV)
    @test isnan(r.plus)
    for mu in (r.minus, pade2_other_roots(a, s, dV, r.minus)...)
        @test abs(s^2 * mu^2 + a * s * mu - a * dV * symbol(:pade2, mu)) < 1e-6
    end
end
