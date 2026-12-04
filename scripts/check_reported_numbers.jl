# Check the numbers quoted in RESULT_REVIEW_2026-12-04.md against the CSV files
# in results/ (run reproduce_all.jl first). Exits with status 1 on a mismatch.
const RESULTS = normpath(joinpath(@__DIR__, "..", "results"))

function table(name)
    lines = readlines(joinpath(RESULTS, name))
    header = split(lines[1], ",")
    return [Dict(zip(header, split(l, ","))) for l in lines[2:end]]
end
num(r, k) = parse(Float64, r[k])

const failures = String[]
const total = Ref(0)
function check(label, value, expected, tol)
    total[] += 1
    ok = abs(value - expected) <= tol
    ok || push!(failures, label)
    println(ok ? "ok    " : "WRONG ", label, ": ", round(value; digits=4),
            " (quoted ", expected, " ± ", tol, ")")
end
checktrue(label, cond) = check(label, cond ? 1.0 : 0.0, 1.0, 0.0)

# 1. growth / decay after 60 s (dt = 0.02, not a converged value)
last_row = table("response_comparison.csv")[end]
check("speed spread a=3 at 60 s", num(last_row, "spread_slow_m_s"), 13.55, 0.005)
check("speed spread a=6 at 60 s", num(last_row, "spread_fast_m_s"), 0.0085, 0.00005)

# 2. wave speed: first-order extrapolation to dt -> 0
ws = table("wave_speed.csv")
function speed(dt, t0, mode)
    r = only(unique(r -> (r["dt_s"], r["t0_s"]), filter(r -> num(r, "dt_s") == dt &&
        num(r, "t0_s") == t0 && r["fourier_mode"] == string(mode), ws)))
    return num(r, "fourier_m_s")
end
extrapolate(t0, mode) = 2speed(0.000625, t0, mode) - speed(0.00125, t0, mode)
check("wave speed, one jam", extrapolate(800.0, 1), -7.850, 0.002)
check("wave speed, two jams", extrapolate(200.0, 2), -7.878, 0.002)
quiet = filter(r -> num(r, "fourier_fit_rms_rad") < 0.005, ws)
check("two methods, largest gap in quasi-steady windows",
      maximum(abs(num(r, "crossing_mean_m_s") - num(r, "fourier_m_s")) for r in quiet),
      0.0, 0.001)

shock = unique(num(r, "two_state_m_s") for r in ws
               if num(r, "dt_s") == 0.000625 && num(r, "t0_s") == 800)
check("two-state (shock) speed, one jam", only(shock), -7.833, 0.001)

# 3. linear stability
theory = table("stability_theory.csv")
n22 = only(filter(r -> r["n_cars"] == "22", theory))
check("critical a for N=22", num(n22, "critical_a_exact_1_s"), 4.597, 0.001)
unstable = [parse(Int, r["n_cars"]) for r in theory if num(r, "critical_a_exact_1_s") > 3]
checktrue("a=3 unstable exactly for N=19..30", unstable == collect(19:30))

# 4. linearly stable, but a pre-formed jam survives
meta = table("metastability.csv")
outcomes(n) = [r["outcome"] for r in meta if r["n_cars"] == string(n)]
for n in (18, 31, 32, 33, 34)
    checktrue("pre-formed jam survives for 3 dt, N=$n",
              length(outcomes(n)) == 3 && all(==("jam"), outcomes(n)))
end
sweep = table("stability_sweep.csv")
for n in (18, 31, 32, 33, 34)
    small = only(filter(r -> r["n_cars"] == string(n) && num(r, "response_rate_1_s") == 3 &&
                             r["perturbation_kind"] == "small", sweep))
    checktrue("0.2 m displacement decays, N=$n", small["outcome"] == "decayed")
end

# 5. functions fitted to the experiment (a = 1.8)
experiment = table("experiment_comparison.csv")
for (run, quoted) in (("Run(I)", -3.96), ("Run(II)", -4.99)), n in (22, 23)
    rows = filter(r -> r["run"] == run && r["n_cars"] == string(n) &&
                       num(r, "a_1_s") == 1.8, experiment)
    at(dt) = num(only(filter(r -> num(r, "dt_s") == dt, rows)), "fourier")
    check("$run N=$n wave speed", 2at(0.00125) - at(0.0025), quoted, 0.01)
    checktrue("$run N=$n has backward-driving cars at every dt",
              all(r -> r["physical"] == "false", rows))
end

symmetry = [num(r, "h_sum_over_2h0") for r in experiment
            if r["run"] == "Run(I)" && num(r, "a_1_s") == 1.8]
checktrue("Run(I): (h_min + h_max) / 2h0 is within 1.0004..1.0019",
          length(symmetry) == 8 && all(x -> 1.0004 <= x <= 1.0019, symmetry))

# 6. LWR started from the same developed jam
waves = Dict(r["quantity"] => num(r, "value") for r in table("lwr_waves.csv"))
check("chord (Rankine-Hugoniot) speed of the jam plateaus", waves["chord_speed"], -7.850, 0.001)
checktrue("neither jam edge is a single LWR entropy shock",
          waves["upstream_single_shock_admissible"] == 0 &&
          waves["downstream_single_shock_admissible"] == 0)
check("LWR upstream shock speed", waves["upstream_shock_speed"], -10.29, 0.005)
check("LWR downstream shock speed", waves["downstream_shock_speed"], -8.80, 0.005)
check("LWR plateau lifetime", waves["jam_plateau_lifetime"], 35.7, 0.05)
at300 = only(filter(r -> num(r, "time_s") == 300, table("lwr_evolution.csv")))
check("OVM density range at 300 s",
      num(at300, "ovm_max_density") - num(at300, "ovm_min_density"), 0.109, 0.0005)
check("LWR density range at 300 s",
      num(at300, "lwr_max_density") - num(at300, "lwr_min_density"), 0.028, 0.0005)

# 7. continuum models (car-number coordinate)
fronts = table("continuum_fronts.csv")
for (model, hj, hf, wave, mu) in (("lattice", 5.60, 14.40, -7.85, 1.457),
        ("pade1", 5.06, 14.94, -6.71, 1.629), ("pade2", 5.58, 14.42, -7.80, 1.468))
    r = first(filter(r -> r["model"] == model, fronts))
    check("$model jam headway", num(r, "h_jam_m"), hj, 0.005)
    check("$model free headway", num(r, "h_free_m"), hf, 0.005)
    check("$model wave speed", num(r, "wave_speed_m_s"), wave, 0.005)
    check("$model slower tail rate", num(r, "slower_rate"), mu, 0.001)
end

# 8. H2 (only if the long steps were run)
if isfile(joinpath(RESULTS, "asym_merge_registered.csv"))
    rows = table("asym_merge_registered.csv")
    worst = 0.0
    for nu in ("4.0", "3.0"), kind in ("jam", "free")
        sel = filter(r -> r["nu"] == nu && r["small_segment"] == kind &&
                          r["fitted_slope"] != "NaN", rows)
        checktrue("H2 nu=$nu $kind has at least 3 counting runs", length(sel) >= 3)
        v = sort([num(r, "fitted_slope") for r in sel])
        n = length(v)
        med = isodd(n) ? v[(n+1)÷2] : (v[n÷2] + v[n÷2+1]) / 2
        global worst = max(worst, abs(med / num(sel[1], "predicted_kappa") - 1))
    end
    check("H2 largest slope deviation [%]", 100worst, 1.53, 0.05)
else
    println("skip  H2 numbers (run reproduce_all.jl --with-merge)")
end

# 9. published merge-time scales of Yang et al. (log10 reading, see HANDOFF.md)
if isfile(joinpath(RESULTS, "yang2016_comparison.csv"))
    dev = [abs(num(r, "n0_predicted_if_log10") / num(r, "n0_figure") - 1)
           for r in table("yang2016_comparison.csv")]
    check("Yang figure: points within 1.6%", count(<=(0.016), dev), 8, 0)
else
    println("skip  Yang comparison (run reproduce_all.jl --with-merge)")
end

# 10. merge times (only if the long steps were run)
if isfile(joinpath(RESULTS, "merge_law.csv"))
    kappa = Dict(num(r, "a_1_s") => num(r, "kappa_per_car")
                 for r in table("merge_prediction.csv"))
    for (a, predicted, measured) in ((3.0, 1.457, 1.459), (2.5, 1.568, 1.485))
        check("predicted kappa a=$a", kappa[a], predicted, 0.001)
        pts = [(num(r, "measured_d_cars"), log(num(r, "merge_time_s")))
               for r in table("merge_law.csv") if num(r, "a_1_s") == a &&
               r["merge_time_s"] != "NaN" && num(r, "measured_d_cars") >= 4]
        x, y = first.(pts), last.(pts)
        xm, ym = sum(x) / length(x), sum(y) / length(y)
        check("measured slope a=$a",
              sum((x .- xm) .* (y .- ym)) / sum(abs2, x .- xm), measured, 0.001)
    end
else
    println("skip  merge-time numbers (run reproduce_all.jl --with-merge)")
end

println("$(total[] - length(failures)) / $(total[]) checks passed")
isempty(failures) || exit(1)
