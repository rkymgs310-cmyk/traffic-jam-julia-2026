include(joinpath(@__DIR__, "..", "src", "Coarsening.jl"))
using .Coarsening

@testset "Coarsening: RK4" begin
    p = OVMParams()
    b = p.road_length / p.n_cars
    x = [(i - 1) * b for i in 1:p.n_cars]; x[1] += 0.2
    v = fill(optimal_velocity(b, p), p.n_cars)
    run(dt) = rk4_run((t, h, v) -> false, p, x, v; dt=dt, t_max=20.0, every=1000)
    ref = run(0.00125)
    err(dt) = maximum(abs.(run(dt).v .- ref.v))
    @test 12 < err(0.04) / err(0.02) < 20            # fourth order: about 16
    euler = simulate_ovm(p; dt=0.0001, t_final=20.0, record_every=200000)
    @test maximum(abs.(euler.speeds[:, end] .- ref.v)) < 2e-3
    @test x[1] == 0.2                                # input not modified
end

@testset "Coarsening: tail decay rates" begin
    for (a, s, dV) in ((3.0, 1.61, 0.66), (2.5, 1.6, 0.5), (3.0, 2.0, 1.9))
        r = tail_rates(a, s, dV)
        f(m) = s^2 * m^2 + a * s * m - a * dV * expm1(m)
        @test r.minus < 0 < r.plus
        @test abs(f(r.minus)) < 1e-9 && abs(f(r.plus)) < 1e-7
    end
    @test_throws ArgumentError tail_rates(3.0, 1.0, 1.5)
end

@testset "Coarsening: segments" begin
    h = vcat(fill(5.0, 6), fill(15.0, 4), fill(5.0, 3), fill(15.0, 7))
    s = segments(h, 10.0)
    @test s.jams == 2
    @test sort(s.lengths_jam) ≈ [3.0, 6.0]
    @test sort(s.lengths_free) ≈ [4.0, 7.0]
    shifted = segments(circshift(h, 11), 10.0)        # across the ring seam
    @test sort(shifted.lengths_jam) ≈ [3.0, 6.0]
    @test sum(shifted.lengths_jam) + sum(shifted.lengths_free) ≈ length(h)
    wiggle = vcat(fill(5.0, 5), [9.5, 10.5, 9.5], fill(5.0, 5), fill(15.0, 7))
    @test segments(wiggle, 10.0).jams == 1            # inside the band: ignored
    @test segments(fill(10.2, 8), 10.0).jams == 0

    p = OVMParams(n_cars=20, road_length=200.0)
    st = block_state(p, [(10, 5.6), (10, 14.4)])
    hh = ring_headways!(zeros(20), st.positions, 200.0)
    @test sum(hh) ≈ 200.0 && hh[1] ≈ 5.6 && hh[end] ≈ 14.4
    @test_throws DimensionMismatch block_state(p, [(3, 5.0)])
end
