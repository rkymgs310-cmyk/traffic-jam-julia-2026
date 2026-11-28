using TrafficJamSimulation
include(joinpath(@__DIR__, "..", "src", "WaveSpeed.jl"))
include(joinpath(@__DIR__, "..", "src", "Stability.jl"))
include(joinpath(@__DIR__, "..", "src", "Nakayama2016.jl"))
using .WaveSpeed, .Stability, .Nakayama2016

# OVM with the functions fitted by Nakayama et al. (2016) to the 230 m circuit
# experiment. NOTE: V(h) was fitted to data of the same experiment, so this is a
# consistency check of "fitted V(h) + model", NOT an independent prediction.
const L = 230.0
const CARS = (22, 23)
const DTS = (0.01, 0.005, 0.0025, 0.00125)
const RATES_FOR_SENSITIVITY = (1.5, 2.1)      # around the paper's a = 1.8
const T_FINAL = 2000.0                         # Run(II) is still changing at 1000 s
const WINDOW = (1800.0, 2000.0)
const FRAME = 0.05
const STOPPED = 1.0                            # [m/s] "nearly stopped" (our choice)

output_file = normpath(joinpath(@__DIR__, "..", "results", "experiment_comparison.csv"))
mkpath(dirname(output_file))
r4(a) = round(a; digits=4)

function measure(run, n, a, dt)
    p = OVMParams(; road_length=L, n_cars=n, response_rate=a, ov_keywords(run)...)
    r = try
        simulate_ovm(p; dt=dt, t_final=T_FINAL, perturbation=0.2,
                     record_every=round(Int, FRAME / dt))
    catch err
        err isa ErrorException || rethrow()      # car ordering lost
        return nothing
    end
    cols = findall(t -> WINDOW[1] <= t <= WINDOW[2], r.times)
    v, h = r.speeds[:, cols], r.headways[:, cols]
    vlo, vhi, hlo, hhi = minimum(v), maximum(v), minimum(h), maximum(h)
    fit = fourier_wave_speed(r, L, WINDOW...)
    samples = follower_wave_speeds(
        downward_crossings(r, (vlo + vhi) / 2, WINDOW...), L)
    cross = summarize(samples)
    # near the stability boundary the wave may not have developed by T_FINAL
    (vhi - vlo < 1.0 || fit === nothing || cross === nothing) && return :no_developed_wave
    i, j = argmin(h), argmax(h)
    two_state = v[i] - h[i] * (v[j] - v[i]) / (h[j] - h[i])
    spread = vec(maximum(r.speeds; dims=1) .- minimum(r.speeds; dims=1))
    onset = findfirst(>(0.5 * (vhi - vlo)), spread)
    return (physical = minimum(r.speeds) >= -1e-9,    # no car drives backward
        linear_growth = growth_rate(p; dt=dt).rate,
        h_sum_over_2h0 = (hlo + hhi) / (2run.h0),     # 1 for a symmetric loop
        uniform_speed = optimal_velocity(L / n, p),
        fourier = fit.speed, mode = fit.mode, fit_rms = fit.fit_rms,
        crossing = cross.mean, crossing_std = cross.std, two_state = two_state,
        v_min = vlo, v_max = vhi, h_min = hlo, h_max = hhi,
        min_speed_whole_run = minimum(r.speeds),
        stopped_cars = count(<(STOPPED), v) / length(cols),
        t_half_amplitude = r.times[onset])
end

const COLUMNS = (:physical, :linear_growth, :h_sum_over_2h0, :uniform_speed,
    :fourier, :mode, :fit_rms, :crossing, :crossing_std, :two_state, :v_min, :v_max,
    :h_min, :h_max, :min_speed_whole_run, :stopped_cars, :t_half_amplitude)

open(output_file, "w") do io
    println(io, join(("run", "n_cars", "a_1_s", "dt_s", "status",
                      string.(COLUMNS)...), ","))
    for run in RUNS, n in CARS
        cases = vcat([(SENSITIVITY, dt) for dt in DTS],
                     [(a, 0.0025) for a in RATES_FOR_SENSITIVITY])
        for (a, dt) in cases
            m = measure(run, n, a, dt)
            if m === nothing || m === :no_developed_wave
                status = m === nothing ? "collision" : "no_developed_wave"
                println(io, join((run.name, n, a, dt, status,
                                  fill("", length(COLUMNS))...), ","))
                println("$(run.name) N=$n a=$a dt=$dt: $status")
                continue
            end
            println(io, join((run.name, n, a, dt, "completed",
                (x isa AbstractFloat ? r4(x) : x for x in (m[c] for c in COLUMNS))...), ","))
            println("$(run.name) N=$n a=$a dt=$dt: physical=$(m.physical) hsum=$(r4(m.h_sum_over_2h0))" *
                " wave=$(r4(m.fourier)) (crossing $(r4(m.crossing))," *
                " two-state $(r4(m.two_state))) m=$(m.mode) rms=$(r4(m.fit_rms))" *
                " v=$(r4(m.v_min))..$(r4(m.v_max)) h=$(r4(m.h_min))..$(r4(m.h_max))" *
                " vmin_all=$(r4(m.min_speed_whole_run)) slow=$(r4(m.stopped_cars))" *
                " uniform=$(r4(m.uniform_speed)) t_half=$(m.t_half_amplitude)")
        end
    end
end
println("Saved: ", output_file)
