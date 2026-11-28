# STEP 3: independent checks of the merge-time law (a jam is the small segment).
#  A. halve the time step
#  B. longer ring with more cars, same small block (the law says T is unchanged)
#  C. ONE run only: if d' = -C exp(-kappa d), then
#     d(t) = (1/kappa) ln(T_merge - t) + const while the segment shrinks
#  D. (added AFTER seeing the results of B) the shortest segment at the same
#     time-to-merge tau should agree between different runs and ring lengths
using TrafficJamSimulation
include(joinpath(@__DIR__, "..", "src", "Coarsening.jl"))
using .Coarsening

const MID, T_MAX = 10.0, 2.0e5

"""Run one two-jam case. Returns mean d for 40..60 s, merge time and d(t)."""
function run_case(a, m; n=80, dt=0.05)
    p = OVMParams(n_cars=n, road_length=10.0n, response_rate=a)
    quarter = n ÷ 4
    st = block_state(p, [(2quarter - m, 5.6), (quarter, 14.4), (m, 5.6), (quarter, 14.4)])
    early, ts, ds = Float64[], Float64[], Float64[]
    merged, quiet = Ref(NaN), Ref(0)
    rk4_run(p, st.positions, st.speeds; dt=dt, t_max=T_MAX,
            every=round(Int, 1.0 / dt)) do t, h, v
        s = segments(h, MID)
        if s.jams == 2
            d = min(minimum(s.lengths_jam), minimum(s.lengths_free))
            40 <= t <= 60 && push!(early, d)
            push!(ts, t); push!(ds, d)
        end
        if s.jams <= 1
            quiet[] == 0 && (merged[] = t)
            quiet[] += 1
        else
            quiet[] = 0
        end
        quiet[] >= 20
    end
    return (d = sum(early) / length(early), T = quiet[] >= 20 ? merged[] : NaN,
            times = ts, lengths = ds)
end

function slope(x, y)
    xm, ym = sum(x) / length(x), sum(y) / length(y)
    return sum((x .- xm) .* (y .- ym)) / sum(abs2, x .- xm)
end

out = normpath(joinpath(@__DIR__, "..", "results", "merge_law_checks.csv"))
mkpath(dirname(out))
open(out, "w") do io
    println(io, "check,a_1_s,initial_size_cars,n_cars,dt_s,measured_d_cars,value")
    row(check, a, m, n, dt, d, value) = (println(io, join((check, a, m, n, dt,
        round(d; digits=4), value), ",")); flush(io);
        println("$check a=$a m=$m N=$n dt=$dt d=$(round(d; digits=3)) value=$value");
        flush(stdout))
    for (a, m) in ((3.0, 5), (3.0, 6), (3.0, 7), (2.5, 3), (2.5, 4))
        for (check, n, dt) in (("base", 80, 0.05), ("half_dt", 80, 0.025),
                               ("longer_ring", 120, 0.05))
            r = run_case(a, m; n=n, dt=dt)
            row(check, a, m, n, dt, r.d, r.T)
            (check == "half_dt" || isnan(r.T)) && continue
            for tau in (8000, 4000, 2000, 1000, 500, 200)
                r.T - tau >= 200 || continue          # skip the formation stage
                i = findfirst(>=(r.T - tau), r.times)
                row("d_at_tau_$tau", a, m, n, dt, r.d, round(r.lengths[i]; digits=4))
            end
        end
    end
    # C: value = kappa from d(t) inside a single run, using d in [lo, hi]
    for (a, m, lo, hi) in ((3.0, 8, 4.0, 7.5), (2.5, 5, 4.0, 7.0))
        r = run_case(a, m)
        use = findall(i -> lo <= r.lengths[i] <= hi, eachindex(r.lengths))
        kappa = 1 / slope(log.(r.T .- r.times[use]), r.lengths[use])
        row("single_run_kappa", a, m, 80, 0.05, r.d, round(kappa; digits=4))
    end
end
println("Saved: ", out)
