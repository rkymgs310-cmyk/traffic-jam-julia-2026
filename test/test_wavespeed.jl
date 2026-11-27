include(joinpath(@__DIR__, "..", "src", "WaveSpeed.jl"))
using .WaveSpeed

# Artificial travelling wave with an exactly known ground speed c:
#   x_j(t) = v0*t + b*j + A*sin(k*j + w*t),  k = 2pi*m/N,  L = N*b
# A fixed phase k*j + w*t moves at c = v0 - b*w/k.
function artificial_wave(; c, v0=9.0, b=10.0, n=22, m=2, A=2.0)
    k = 2pi * m / n
    w = (v0 - c) * k / b
    times = collect(0.0:0.05:60.0)
    positions = [v0 * t + b * (j - 1) + A * sin(k * j + w * t) for j in 1:n, t in times]
    speeds = [v0 + A * w * cos(k * j + w * t) for j in 1:n, t in times]
    return (times = times, positions = positions, speeds = speeds), n * b
end

@testset "Wave speed: artificial wave (c = $c, m = $m)" for (c, m) in
        ((-7.0, 2), (-7.0, 1), (-15.0, 3), (3.0, 2))
    wave, L = artificial_wave(c=c, m=m)
    swing = maximum(wave.speeds) - 9.0      # speed amplitude A*w of this wave
    for fraction in (-0.4, 0.0, 0.4)
        events = downward_crossings(wave, 9.0 + fraction * swing, 5.0, 55.0;
                                    margin=0.3 * swing)
        samples = follower_wave_speeds(events, L)
        @test length(samples) > 50
        # every sample, including the pair (car 1 -> last car) across the ring seam
        @test maximum(abs.(samples .- c)) < 0.02
        seam = follower_wave_speeds(
            [i in (1, 22) ? events[i] : empty(events[i]) for i in 1:22], L)
        @test !isempty(seam) && all(s -> abs(s - c) < 0.02, seam)
    end
    fit = fourier_wave_speed(wave, L, 5.0, 55.0)
    @test fit.mode == m
    @test fit.speed ≈ c atol=0.01
end

@testset "Wave speed: no wave, no measurement" begin
    p = OVMParams()
    uniform = simulate_ovm(p; dt=0.02, t_final=20.0, perturbation=0.0, record_every=5)
    V = optimal_velocity(p.road_length / p.n_cars, p)
    # threshold exactly at the uniform speed: round-off must not create events
    events = downward_crossings(uniform, V, 0.0, 20.0)
    @test all(isempty, events)
    @test summarize(follower_wave_speeds(events, p.road_length)) === nothing
    @test fourier_wave_speed(uniform, p.road_length, 0.0, 20.0) === nothing
end

@testset "Wave speed: crossing rules" begin
    one_car(v) = (times = collect(0.0:(length(v)-1)), speeds = permutedims(v),
                  positions = permutedims(collect(0.0:(length(v)-1))))
    wiggle = one_car([5.1, 4.9, 5.1, 4.9, 5.1])
    @test isempty(downward_crossings(wiggle, 5.0, 0.0, 4.0; margin=0.5)[1])
    fall = one_car([8.0, 6.0, 4.0, 2.0])
    found = downward_crossings(fall, 5.0, 0.0, 3.0; margin=0.5)[1]
    @test length(found) == 1 && found[1].t ≈ 1.5 && found[1].x ≈ 1.5
    @test isempty(downward_crossings(fall, 5.0, 2.0, 3.0; margin=0.5)[1])
    @test_throws ArgumentError downward_crossings(fall, 5.0, 0.0, 9.0)
    @test_throws ArgumentError downward_crossings(fall, 5.0, 0.0, 3.0; margin=0.0)
end

@testset "Wave speed: OVM jam moves backward (a = 3)" begin
    p = OVMParams()
    r = simulate_ovm(p; dt=0.01, t_final=300.0, record_every=5)
    V = optimal_velocity(p.road_length / p.n_cars, p)
    s = summarize(follower_wave_speeds(
        downward_crossings(r, V, 200.0, 300.0), p.road_length))
    fit = fourier_wave_speed(r, p.road_length, 200.0, 300.0)
    @test s.mean < 0 && fit.speed < 0
    @test s.mean ≈ fit.speed atol=0.1     # two independent methods agree
    @test minimum(r.speeds) > 0 && minimum(r.headways) > 0
end
