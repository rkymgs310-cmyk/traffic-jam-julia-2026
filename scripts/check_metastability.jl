using TrafficJamSimulation
include(joinpath(@__DIR__, "..", "src", "Stability.jl"))
using .Stability

# Does a PRE-FORMED jam survive where uniform flow is linearly stable? (a = 3 /s)
# Initial state: one block of cars with a small gap, the others with a large gap,
# each car at its optimal speed. The target gaps are close to those measured in
# the developed jam at N = 22; the large gap is adjusted to fit the road.
const JAM_GAP, FREE_GAP = 5.6, 14.4
const CARS = (16, 17, 18, 19, 30, 31, 32, 33, 34)
const DTS = (0.01, 0.005, 0.0025)
const SAMPLE_TIMES = (500, 1000, 2000, 3000)

function cluster_state(p)
    n, L = p.n_cars, p.road_length
    nj = clamp(round(Int, (n * FREE_GAP - L) / (FREE_GAP - JAM_GAP)), 2, n - 2)
    free = (L - nj * JAM_GAP) / (n - nj)
    gaps = [j <= nj ? JAM_GAP : free for j in 1:n]
    state = (positions = [0.0; cumsum(gaps[1:n-1])],
             speeds = optimal_velocity.(gaps, Ref(p)))
    return state, nj
end

output_file = normpath(joinpath(@__DIR__, "..", "results", "metastability.csv"))
mkpath(dirname(output_file))
r6(a) = round(a; digits=6)

open(output_file, "w") do io
    println(io, "n_cars,response_rate_1_s,dt_s,linear_growth_rate_euler_1_s," *
                "initial_jam_cars," *
                join(("spread_t$(t)_m_s" for t in SAMPLE_TIMES), ",") * ",outcome")
    for n in CARS, dt in DTS
        p = OVMParams(n_cars=n, response_rate=3.0)
        state, nj = cluster_state(p)
        r = simulate_ovm(p; dt=dt, t_final=Float64(last(SAMPLE_TIMES)),
                         record_every=round(Int, 1 / dt), initial_state=state)
        spread = vec(maximum(r.speeds; dims=1) .- minimum(r.speeds; dims=1))
        samples = [spread[t+1] for t in SAMPLE_TIMES]
        label = minimum(r.speeds) < -1e-9 ? :negative_speed :
                classify_outcome(r.times, spread; window=200.0)
        sigma = growth_rate(p; dt=dt).rate
        println(io, join((n, 3.0, dt, r6(sigma), nj, r6.(samples)..., label), ","))
        println("N=$n dt=$dt linear=$(sigma > 0 ? "unstable" : "stable")  jam cars=$nj  spread=",
                join(round.(samples; sigdigits=3), " "), "  ", label)
    end
end
println("Saved: ", output_file)
