using TrafficJamSimulation
include(joinpath(@__DIR__, "..", "src", "Stability.jl"))
using .Stability

# Density (number of cars N on L = 230 m) versus response rate a.
const CARS = (14, 16, 18, 19, 20, 22, 25, 28, 30, 31, 32, 33, 34, 36)
const RATES = (1.0, 2.0, 3.0, 4.0, 4.5, 5.0)
const DT = 0.01
const T_FINAL = 1000.0

output_dir = normpath(joinpath(@__DIR__, "..", "results"))
mkpath(output_dir)
r6(a) = round(a; digits=6)

# 1) Linear theory: stability boundary for every N.
theory_file = joinpath(output_dir, "stability_theory.csv")
open(theory_file, "w") do io
    println(io, "n_cars,density_veh_per_km,headway_m,velocity_slope_1_s," *
                "critical_a_exact_1_s,critical_a_euler_dt0.01_1_s")
    for n in 12:40
        p = OVMParams(n_cars=n)
        b = p.road_length / n
        println(io, join((n, r6(1000n / p.road_length), r6(b), r6(velocity_slope(b, p)),
            r6(critical_response(p)), r6(critical_response(p; dt=DT))), ","))
    end
end

# 2) Long nonlinear runs: a small and a large initial displacement of one car.
function run_case(n, a, perturbation; dt=DT, t_final=T_FINAL)
    p = OVMParams(n_cars=n, response_rate=a)
    result = try
        simulate_ovm(p; dt=dt, t_final=t_final, perturbation=perturbation,
                     record_every=round(Int, 0.1 / dt))
    catch err
        err isa ErrorException || rethrow()       # car ordering lost (collision)
        return (label = :collision, spread = NaN, min_speed = NaN, min_headway = NaN)
    end
    spread = vec(maximum(result.speeds; dims=1) .- minimum(result.speeds; dims=1))
    vmin = minimum(result.speeds)
    # a car driving backward is outside what this point-car model can describe
    label = vmin < -1e-9 ? :negative_speed : classify_outcome(result.times, spread)
    return (label = label, spread = spread[end], min_speed = vmin,
            min_headway = minimum(result.headways))
end

sweep_file = joinpath(output_dir, "stability_sweep.csv")
open(sweep_file, "w") do io
    println(io, "n_cars,response_rate_1_s,linear_growth_rate_euler_1_s,perturbation_kind," *
                "perturbation_m,outcome,final_spread_m_s,min_speed_m_s,min_headway_m")
    for n in CARS, a in RATES
        p = OVMParams(n_cars=n, response_rate=a)
        sigma = growth_rate(p; dt=DT).rate
        labels = Symbol[]
        for (kind, d) in (("small", 0.2), ("large", 0.45 * p.road_length / n))
            c = run_case(n, a, d)
            push!(labels, c.label)
            println(io, join((n, a, r6(sigma), kind, r6(d), c.label, r6(c.spread),
                              r6(c.min_speed), r6(c.min_headway)), ","))
        end
        println("N=$n a=$a  linear=$(sigma > 0 ? "unstable" : "stable") " *
                "($(round(sigma; digits=4)))  small=$(labels[1])  large=$(labels[2])")
    end
end
println("Saved: ", theory_file)
println("Saved: ", sweep_file)
