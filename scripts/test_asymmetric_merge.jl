# H2, STEP 2: two-jam merge runs and the pre-registered analysis.
#
#   julia --project=. scripts/test_asymmetric_merge.jl --control
#       symmetric case nu = 1, a = 3 (already known from H1; checks the pipeline)
#   julia --project=. scripts/test_asymmetric_merge.jl --registered
#       the asymmetric conditions. Run only AFTER the prediction, this file and
#       the criteria in HANDOFF.md are committed and pushed.
#
# For every run the shortest segment d(t) [cars] and the time left until the
# merge, tau = T - t, are recorded. Hypothesis: ln tau = kappa_K d + const, where
# K (jam or free) is the kind of the shortest segment. The slope is fitted per
# run inside a window fixed in advance:
#   kappa_K(predicted) * d >= 5   (tails of the two edges barely overlap)
#   tau <= T/2                    (the jams have finished forming)
# A run counts if the window has >= 20 samples (1 s apart) spanning at least
# 1/kappa_K cars in d. Per kind, the median slope of the counting runs is used.
using TrafficJamSimulation
include(joinpath(@__DIR__, "..", "src", "Coarsening.jl"))
include(joinpath(@__DIR__, "..", "src", "Asymmetric.jl"))
using .Coarsening, .Asymmetric
using Printf

const N = 80
const DT = 0.05
const T_MAX = 2.0e5
const SIZES = 3:10                    # initial size [cars] of the small segment
const MIN_KD, MIN_SAMPLES, MIN_RUNS = 5.0, 20, 3
const SLOPE_TOL = 0.10

# predicted values from scripts/predict_asymmetric.jl (nu = 1: from H1)
const CONTROL = [(nu = 1.0, a = 3.0, h_jam = 5.60435, h_free = 14.39565,
                  kappa_jam = 1.4568, kappa_free = 1.4568)]
const REGISTERED = [(nu = 4.0, a = 2.0, h_jam = 2.0545, h_free = 11.7646,
                     kappa_jam = 1.0607, kappa_free = 1.3166),
                    (nu = 3.0, a = 2.0, h_jam = 1.3723, h_free = 13.2940,
                     kappa_jam = 1.2688, kappa_free = 1.5125)]

function run_pair(c, kind, m; dt=DT)
    r = RichardsOV(nu=c.nu)
    ov = h -> richards(h, r)
    p = OVMParams(n_cars=N, road_length=N * (c.h_jam + c.h_free) / 2,
                  response_rate=c.a)
    J, F = c.h_jam, c.h_free
    blocks = kind == :jam ? [(40 - m, J), (20, F), (m, J), (20, F)] :
                            [(20, J), (40 - m, F), (20, J), (m, F)]
    st = block_state(p, blocks; ov=ov)
    mid = (J + F) / 2
    margin = min(1.5, (F - J) / 4)
    samples = Tuple{Float64,Float64,Symbol}[]          # (t, d, kind of d)
    merged, quiet = Ref(NaN), Ref(0)
    rk4_run(p, st.positions, st.speeds; dt=dt, t_max=T_MAX,
            every=round(Int, 1.0 / dt), ov=ov) do t, h, v
        s = segments(h, mid; margin=margin)
        if s.jams == 2
            j, f = minimum(s.lengths_jam), minimum(s.lengths_free)
            push!(samples, (t, min(j, f), j < f ? :jam : :free))
        end
        if s.jams <= 1
            quiet[] == 0 && (merged[] = t)
            quiet[] += 1
        else
            quiet[] = 0
        end
        quiet[] >= 20
    end
    return (T = quiet[] >= 20 ? merged[] : NaN, samples = samples)
end

function line_slope(x, y)
    xm, ym = sum(x) / length(x), sum(y) / length(y)
    return sum((x .- xm) .* (y .- ym)) / sum(abs2, x .- xm)
end

"""Pre-registered per-run fit; `nothing` if the window is too small."""
function fit_run(run, kind, kappa)
    isnan(run.T) && return nothing
    window = [(d, run.T - t) for (t, d, k) in run.samples
              if k == kind && kappa * d >= MIN_KD && 0 < run.T - t <= run.T / 2]
    length(window) >= MIN_SAMPLES || return nothing
    d, tau = first.(window), last.(window)
    maximum(d) - minimum(d) >= 1 / kappa || return nothing
    return (slope = line_slope(d, log.(tau)), n = length(window),
            d_min = minimum(d), d_max = maximum(d))
end

median_of(v) = (s = sort(v); n = length(s);
                isodd(n) ? s[(n+1)÷2] : (s[n÷2] + s[n÷2+1]) / 2)

mode = ARGS == ["--control"] ? "control" :
       ARGS == ["--registered"] ? "registered" :
       error("give exactly one of --control or --registered")
conditions = mode == "control" ? CONTROL : REGISTERED
out = joinpath(@__DIR__, "..", "results")
mkpath(out)

open(joinpath(out, "asym_merge_$mode.csv"), "w") do io
    println(io, "nu,a_1_s,small_segment,initial_size_cars,merge_time_s," *
                "fit_samples,d_min,d_max,fitted_slope,predicted_kappa")
    for c in conditions
        medians = Dict{Symbol,Float64}()
        for kind in (:jam, :free)
            kappa = kind == :jam ? c.kappa_jam : c.kappa_free
            slopes = Float64[]
            for m in SIZES
                run = run_pair(c, kind, m)
                fit = fit_run(run, kind, kappa)
                row = fit === nothing ? (0, NaN, NaN, NaN) :
                      (fit.n, fit.d_min, fit.d_max, fit.slope)
                println(io, join((c.nu, c.a, kind, m, run.T,
                                  round.(row; digits=4)..., kappa), ","))
                flush(io)
                fit === nothing || push!(slopes, fit.slope)
                @printf("nu=%g small=%s m=%d T=%.0f %s\n", c.nu, kind, m, run.T,
                        fit === nothing ? "(not counted)" :
                        @sprintf("slope=%.4f (d %.2f-%.2f, %d samples)",
                                 fit.slope, fit.d_min, fit.d_max, fit.n))
                flush(stdout)
            end
            if length(slopes) < MIN_RUNS
                println("  VERDICT nu=$(c.nu) $kind: UNDETERMINED ($(length(slopes)) runs)")
                continue
            end
            medians[kind] = median_of(slopes)
            diff = medians[kind] / kappa - 1
            @printf("  VERDICT nu=%g %s: median slope=%.4f predicted=%.4f diff=%+.2f%% -> %s\n",
                    c.nu, kind, medians[kind], kappa, 100diff,
                    abs(diff) <= SLOPE_TOL ? "not rejected" : "REJECTED")
        end
        if length(medians) == 2
            measured = medians[:free] / medians[:jam]
            predicted = c.kappa_free / c.kappa_jam
            @printf("  RATIO nu=%g free/jam: measured=%.4f predicted=%.4f", c.nu,
                    measured, predicted)
            predicted == 1 ? println() :
                println(measured > (1 + predicted) / 2 ?
                        " -> distinct rates not rejected" :
                        " -> distinct rates REJECTED (closer to a common rate)")
        end
    end
end
