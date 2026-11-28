# STEP 2: measure two-jam merge times and compare with the exponent predicted by
# predict_merge_rate.jl. The analysis settings below were fixed in HANDOFF.md
# before the first run.
using TrafficJamSimulation
include(joinpath(@__DIR__, "..", "src", "Coarsening.jl"))
using .Coarsening

const N, L, MID = 80, 800.0, 10.0
const DT = 0.05
const D_WINDOW = (40.0, 60.0)       # shortest segment is measured here
const FIT_MIN_D = 4.0               # asymptotic range used for the verdict
const T_MAX = 2.0e5

function merge_time(p, blocks; dt=DT)
    st = block_state(p, blocks)
    samples = Tuple{Float64,Float64,Symbol}[]
    merged = Ref(NaN)
    quiet = Ref(0)
    rk4_run(p, st.positions, st.speeds; dt=dt, t_max=T_MAX,
            every=round(Int, 1.0 / dt)) do t, h, v
        s = segments(h, MID)
        if D_WINDOW[1] <= t <= D_WINDOW[2] && s.jams == 2
            j, f = minimum(s.lengths_jam), minimum(s.lengths_free)
            push!(samples, (j, f, j < f ? :jam : :free))
        end
        if s.jams <= 1
            quiet[] == 0 && (merged[] = t)
            quiet[] += 1
        else
            quiet[] = 0
        end
        quiet[] >= 20                 # one jam for 20 s in a row
    end
    expected = round(Int, D_WINDOW[2] - D_WINDOW[1]) + 1
    length(samples) == expected || return nothing     # merged too early
    d = sum(s -> min(s[1], s[2]), samples) / expected
    kind = samples[end][3]
    return (d = d, kind = kind, T = quiet[] >= 20 ? merged[] : NaN)
end

"""Least-squares line y = c0 + c1 x; returns (c1, rms residual)."""
function line_fit(x, y)
    xm, ym = sum(x) / length(x), sum(y) / length(y)
    c1 = sum((x .- xm) .* (y .- ym)) / sum(abs2, x .- xm)
    res = y .- ym .- c1 .* (x .- xm)
    return c1, sqrt(sum(abs2, res) / length(res))
end

pred = Dict{Float64,Float64}()
for line in readlines(joinpath(@__DIR__, "..", "results", "merge_prediction.csv"))[2:end]
    f = split(line, ",")
    pred[parse(Float64, f[1])] = parse(Float64, f[end])
end

# (kind of the small segment, its initial size m)
blocks_for(kind, m) = kind == :jam ?
    [(40 - m, 5.6), (20, 14.4), (m, 5.6), (20, 14.4)] :
    [(20, 5.6), (40 - m, 14.4), (20, 5.6), (m, 14.4)]

output_file = normpath(joinpath(@__DIR__, "..", "results", "merge_law.csv"))
open(output_file, "w") do io
    println(io, "a_1_s,small_segment,initial_size_cars,measured_d_cars,merge_time_s,dt_s")
    for a in (3.0, 2.5)
        p = OVMParams(n_cars=N, road_length=L, response_rate=a)
        points = NamedTuple[]
        for kind in (:jam, :free), m in 3:10
            r = merge_time(p, blocks_for(kind, m))
            if r === nothing
                println("a=$a small=$kind m=$m: merged before d could be measured")
                continue
            end
            println(io, join((a, r.kind, m, round(r.d; digits=4), r.T, DT), ","))
            flush(io)
            println("a=$a small=$(r.kind) m=$m d=$(round(r.d; digits=3)) T=$(r.T)")
            isnan(r.T) || push!(points, (d=r.d, T=r.T, kind=r.kind))
        end
        use = [q for q in points if q.d >= FIT_MIN_D]
        for (label, sel) in (("all", use), ("jam", [q for q in use if q.kind == :jam]),
                             ("free", [q for q in use if q.kind == :free]))
            length(sel) >= 3 || (println("  [$label] too few points"); continue)
            d, lt = [q.d for q in sel], log.([q.T for q in sel])
            k, rms_exp = line_fit(d, lt)
            pw, rms_pow = line_fit(log.(d), lt)
            println("  FIT a=$a [$label] n=$(length(sel)) slope=$(round(k; digits=4)) " *
                    "predicted=$(pred[a]) diff=$(round(100 * (k / pred[a] - 1); digits=2))% " *
                    "rms_exp=$(round(rms_exp; digits=3)) rms_power=$(round(rms_pow; digits=3)) " *
                    "(power p=$(round(pw; digits=2)))")
        end
    end
end
println("Saved: ", output_file)
