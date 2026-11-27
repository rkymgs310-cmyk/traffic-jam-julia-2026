using TrafficJamSimulation
include(joinpath(@__DIR__, "..", "src", "Stability.jl"))
using .Stability

# Re-run the near-boundary cases of compare_stability.jl longer and with smaller
# time steps. (N, a, kind): "small" = 0.2 m, "large" = 0.45 * spacing.
const CASES = ((20, 4.0, "large"), (28, 4.0, "large"), (31, 3.0, "large"),
               (36, 2.0, "large"), (22, 4.5, "small"), (22, 4.5, "large"),
               (25, 4.5, "small"), (25, 4.5, "large"), (30, 3.0, "small"))
const DTS = (0.01, 0.005, 0.0025)
const SAMPLE_TIMES = (500, 1000, 2000, 3000, 4000)

output_file = normpath(joinpath(@__DIR__, "..", "results", "stability_boundary.csv"))
mkpath(dirname(output_file))
r6(a) = round(a; digits=6)

open(output_file, "w") do io
    println(io, "n_cars,response_rate_1_s,perturbation_kind,dt_s,critical_a_exact_1_s," *
                "critical_a_euler_1_s," *
                join(("spread_t$(t)_m_s" for t in SAMPLE_TIMES), ",") * ",outcome")
    for (n, a, kind) in CASES, dt in DTS
        p = OVMParams(n_cars=n, response_rate=a)
        d = kind == "small" ? 0.2 : 0.45 * p.road_length / n
        r = simulate_ovm(p; dt=dt, t_final=Float64(last(SAMPLE_TIMES)),
                         perturbation=d, record_every=round(Int, 1 / dt))
        spread = vec(maximum(r.speeds; dims=1) .- minimum(r.speeds; dims=1))
        samples = [spread[t+1] for t in SAMPLE_TIMES]    # one frame per second
        label = classify_outcome(r.times, spread; window=200.0)
        exact, euler = critical_response(p), critical_response(p; dt=dt)
        println(io, join((n, a, kind, dt, r6(exact), r6(euler), r6.(samples)..., label), ","))
        println("N=$n a=$a $kind dt=$dt  ac=$(round(exact; digits=3))/$(round(euler; digits=3))",
                "  spread=", join(round.(samples; sigdigits=3), " "), "  ", label)
    end
end
println("Saved: ", output_file)
