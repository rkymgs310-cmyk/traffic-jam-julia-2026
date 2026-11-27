using TrafficJamSimulation
include(joinpath(@__DIR__, "..", "src", "WaveSpeed.jl"))
using .WaveSpeed

# Wave speed of the developed jam for a = 3 /s, and how it depends on the
# time step, the measurement window and the threshold.
const FRAME = 0.05                      # recording interval [s]
const DTS = (0.01, 0.005, 0.0025, 0.00125, 0.000625)
const WINDOWS = ((200.0, 300.0), (400.0, 600.0), (800.0, 1000.0))
# Two jams (Fourier mode m = 2) can later merge into one (m = 1), and WHEN this
# happens depends on dt. Compare speeds only between windows with the same m and
# a small fit_rms. A large fit_rms marks a window where the pattern is changing.
const FRACTIONS = (0.7, 1.0, 1.3)       # threshold / uniform-flow speed

p = OVMParams(response_rate=3.0)
V = optimal_velocity(p.road_length / p.n_cars, p)

output_dir = normpath(joinpath(@__DIR__, "..", "results"))
mkpath(output_dir)
output_file = joinpath(output_dir, "wave_speed.csv")

r6(a) = round(a; digits=6)

"""
Consistency check, assuming a rigidly moving wave with uniform slow and fast
states: v = c + h/tau on both, so c is the intercept of the line through
(h_min, v_min) and (h_max, v_max).
"""
function two_state_speed(r, cols)
    h, v = vec(r.headways[:, cols]), vec(r.speeds[:, cols])
    lo, hi = argmin(h), argmax(h)
    return v[lo] - h[lo] * (v[hi] - v[lo]) / (h[hi] - h[lo])
end

open(output_file, "w") do io
    println(io, "dt_s,t0_s,t1_s,threshold_m_s,samples,crossing_mean_m_s,crossing_std_m_s," *
                "fourier_m_s,fourier_mode,fourier_amplitude,fourier_fit_rms_rad," *
                "two_state_m_s,events_per_car_min,events_per_car_max," *
                "min_headway_m,max_headway_m,min_speed_m_s,max_speed_m_s")
    for dt in DTS
        r = simulate_ovm(p; dt=dt, t_final=last(WINDOWS)[2], perturbation=0.2,
                         record_every=round(Int, FRAME / dt))
        for (t0, t1) in WINDOWS
            cols = findall(t -> t0 <= t <= t1, r.times)
            fit = fourier_wave_speed(r, p.road_length, t0, t1)
            two = two_state_speed(r, cols)
            h, v = r.headways[:, cols], r.speeds[:, cols]
            for fraction in FRACTIONS
                events = downward_crossings(r, fraction * V, t0, t1)
                s = summarize(follower_wave_speeds(events, p.road_length))
                s === nothing && error("no wave detected: dt=$dt, window=$t0-$t1")
                counts = length.(events)
                println(io, join((dt, t0, t1, r6(fraction * V), s.n, r6(s.mean), r6(s.std),
                    r6(fit.speed), fit.mode, r6(fit.amplitude), r6(fit.fit_rms), r6(two),
                    minimum(counts), maximum(counts), r6(minimum(h)), r6(maximum(h)),
                    r6(minimum(v)), r6(maximum(v))), ","))
                fraction == 1.0 && println(
                    "dt=$dt window=$(Int(t0))-$(Int(t1)) s: crossing=$(round(s.mean; digits=4))" *
                    " (sd $(round(s.std; digits=4))), fourier=$(round(fit.speed; digits=4))" *
                    " (m=$(fit.mode), rms $(round(fit.fit_rms; digits=4)))," *
                    " two-state=$(round(two; digits=3)) m/s")
            end
        end
    end
end
println("Saved CSV: ", output_file)
