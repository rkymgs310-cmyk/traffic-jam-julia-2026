# STEP 1 (run before any merge experiment): predict the exponent kappa.
# Plateau values come from ONE large jam; no two-jam data are used.
using TrafficJamSimulation
include(joinpath(@__DIR__, "..", "src", "Stability.jl"))
include(joinpath(@__DIR__, "..", "src", "Coarsening.jl"))
using .Stability, .Coarsening

const N, L = 80, 800.0                 # mean headway 10 m = critical_gap
const RATES = (3.0, 2.5)

output_file = normpath(joinpath(@__DIR__, "..", "results", "merge_prediction.csv"))
mkpath(dirname(output_file))
open(output_file, "w") do io
    println(io, "a_1_s,h_minus_m,h_plus_m,v_minus_m_s,v_plus_m_s,front_speed_cars_s," *
                "slope_1_s,mu_minus_per_car,mu_plus_per_car,kappa_per_car")
    for a in RATES
        p = OVMParams(n_cars=N, road_length=L, response_rate=a)
        st = block_state(p, [(40, 5.6), (40, 14.4)])
        lo, hi = [Inf, Inf], [-Inf, -Inf]              # (h, v) extremes, late times
        rk4_run(p, st.positions, st.speeds; dt=0.05, t_max=600.0, every=20) do t, h, v
            if t >= 500
                i, j = argmin(h), argmax(h)
                h[i] < lo[1] && (lo .= (h[i], v[i]))
                h[j] > hi[1] && (hi .= (h[j], v[j]))
            end
            false
        end
        s = front_speed(lo[1], lo[2], hi[1], hi[2])
        # tanh is symmetric, so both plateaus share (almost) the same slope
        dV = (velocity_slope(lo[1], p) + velocity_slope(hi[1], p)) / 2
        r = tail_rates(a, s, dV)
        kappa = min(-r.minus, r.plus)
        println(io, join(round.((a, lo[1], hi[1], lo[2], hi[2], s, dV,
                                 r.minus, r.plus, kappa); digits=5), ","))
        println("a=$a plateaus h=$(round(lo[1]; digits=4))/$(round(hi[1]; digits=4)) " *
                "(sum $(round(lo[1]+hi[1]; digits=4))) s=$(round(s; digits=4)) cars/s " *
                "V'=$(round(dV; digits=4))  mu=$(round(r.minus; digits=4)), $(round(r.plus; digits=4))" *
                "  PREDICTED kappa=$(round(kappa; digits=4)) per car")
    end
end
println("Saved: ", output_file)
