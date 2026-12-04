# Check "the merging-time exponent is the slower tail decay rate" in a different
# kind of system: two jams in the Pade continuum models (src/Continuum.jl).
# The predicted rates come from ONE developed jam (scripts/compare_continuum.jl)
# and the window rules are those registered for H2:
#   kappa * d >= 5, tau <= T/2, at least 20 samples spanning 1/kappa cars.
using TrafficJamSimulation
using Printf
include(joinpath(@__DIR__, "..", "src", "Continuum.jl"))
using .Continuum

const p = OVMParams()
const A, HC = 3.0, p.critical_gap
const V = h -> optimal_velocity(h, p)
const NCARS = 64
const T_MAX = 1.0e5
# model => (h_jam, h_free, predicted kappa), from compare_continuum.jl
const MODELS = (:pade1 => (5.0585, 14.9415, 1.6286), :pade2 => (5.5792, 14.4208, 1.4683))

struct Merged <: Exception end

"""Lengths [cars] of the jam and free segments on the periodic grid."""
function segment_lengths(h, dn)
    m = length(h)
    fronts = Tuple{Float64,Bool}[]                      # (position, rising)
    for i in 1:m
        a, b = h[i] - HC, h[mod1(i + 1, m)] - HC
        a * b < 0 && push!(fronts, ((i - 1 + a / (a - b)) * dn, a < 0))
    end
    jam, free = Float64[], Float64[]
    for (k, (x, rising)) in enumerate(fronts)
        next = fronts[mod1(k + 1, length(fronts))][1]
        push!(rising ? free : jam, mod(next - x, m * dn))
    end
    return jam, free
end

"""Two jams; the small jam segment starts `small` cars long."""
function run_pair(model, h_jam, h_free, small; dn, dt)
    half, quarter = NCARS / 2, NCARS / 4
    edges = cumsum([half - small, quarter, small, quarter])   # jam, free, jam, free
    smooth(x, x0) = (1 + tanh((x - x0) / 0.7)) / 2
    grid = [(j - 1) * dn for j in 1:round(Int, NCARS / dn)]
    h0 = [begin
              y = mod(x - 2.0, NCARS)
              free = smooth(y, edges[1]) - smooth(y, edges[2]) +
                     smooth(y, edges[3]) - smooth(y, edges[4]) + 1 - smooth(y, 0.0)
              h_jam + (h_free - h_jam) * clamp(free, 0, 1)
          end for x in grid]
    samples = Tuple{Float64,Float64}[]
    merged = Ref(NaN)
    quiet = Ref(0)
    try
        simulate_continuum(model, V, A, h0, V.(h0); dn=dn, dt=dt, t_end=T_MAX,
                           every=round(Int, 1.0 / dt)) do t, h, v
            jam, free = segment_lengths(h, dn)
            if length(jam) == 2
                j, f = minimum(jam), minimum(free)
                j < f && push!(samples, (t, j))
            end
            if length(jam) <= 1
                quiet[] == 0 && (merged[] = t)
                quiet[] += 1
            else
                quiet[] = 0
            end
            quiet[] >= 20 && throw(Merged())
        end
    catch e
        e isa Merged || rethrow()
    end
    return (T = quiet[] >= 20 ? merged[] : NaN, samples = samples)
end

function fit(run, kappa)
    isnan(run.T) && return nothing
    window = [(d, run.T - t) for (t, d) in run.samples
              if kappa * d >= 5 && 0 < run.T - t <= run.T / 2]
    length(window) >= 20 || return nothing
    x, y = first.(window), log.(last.(window))
    maximum(x) - minimum(x) >= 1 / kappa || return nothing
    xm, ym = sum(x) / length(x), sum(y) / length(y)
    return (slope = sum((x .- xm) .* (y .- ym)) / sum(abs2, x .- xm),
            d_min = minimum(x), d_max = maximum(x), n = length(x))
end

open(joinpath(@__DIR__, "..", "results", "continuum_merge.csv"), "w") do io
    println(io, "model,initial_small_cars,dn_cars,dt_s,merge_time_s,d_min,d_max," *
                "fitted_slope,predicted_kappa")
    for (model, (hj, hf, kappa)) in MODELS
        # (5, 0.125) was added after (7, 0.125) failed to merge for :pade2 before
        # T_MAX: on the fine grid its start-up transient leaves the small segment
        # about 8.2 cars long instead of about 7, so the merge takes far longer.
        for (small, dn, dt) in ((6, 0.25, 0.04), (7, 0.25, 0.04), (8, 0.25, 0.04),
                                (7, 0.125, 0.04), (7, 0.25, 0.02), (5, 0.125, 0.04),
                                (5, 0.25, 0.04))
            run = run_pair(model, hj, hf, small; dn=dn, dt=dt)
            f = fit(run, kappa)
            row = f === nothing ? (NaN, NaN, NaN) : (f.d_min, f.d_max, f.slope)
            println(io, join((model, small, dn, dt, run.T, round.(row; digits=4)...,
                              kappa), ","))
            flush(io)
            if f === nothing
                @printf("%s small=%d dn=%.3f dt=%.2f T=%.0f (no fit window)\n",
                        model, small, dn, dt, run.T)
            else
                @printf("%s small=%d dn=%.3f dt=%.2f T=%.0f slope=%.4f predicted=%.4f (%+.2f%%) d %.2f-%.2f\n",
                        model, small, dn, dt, run.T, f.slope, kappa,
                        100 * (f.slope / kappa - 1), f.d_min, f.d_max)
            end
            flush(stdout)
        end
    end
end
