# Start the car-following model (OVM) and the LWR conservation law from the same
# developed jam on the same ring and compare how the jam evolves.
# Outputs: results/lwr_waves.csv, lwr_evolution.csv, lwr_grid.csv, lwr_comparison.svg
using TrafficJamSimulation
using Printf
include(joinpath(@__DIR__, "..", "src", "Coarsening.jl"))
include(joinpath(@__DIR__, "..", "src", "LWR.jl"))
using .Coarsening, .LWR

const N, L, MID = 80, 800.0, 10.0
const TIMES = [0.0, 10.0, 30.0, 60.0, 120.0, 300.0]
const CELLS = 3200
const p = OVMParams(n_cars=N, road_length=L, response_rate=3.0)
const OUT = normpath(joinpath(@__DIR__, "..", "results"))
mkpath(OUT)

# ---- 1. developed OVM jam and its plateau headways ----
st = block_state(p, [(40, 5.6), (40, 14.4)])
extremes = [Inf, -Inf]
dev = rk4_run(p, st.positions, st.speeds; dt=0.05, t_max=600.0, every=20) do t, h, v
    t >= 500 && (extremes[1] = min(extremes[1], minimum(h));
                 extremes[2] = max(extremes[2], maximum(h)))
    false
end
h_jam, h_free = extremes
rho_J, rho_F = 1 / h_jam, 1 / h_free
chord = shock_speed(rho_F, rho_J, p)

# ---- 2. exact LWR waves for the two edges of that jam ----
up = tangent_density(rho_F, 1 / MID, rho_J, p)        # free (behind) -> jam
down = tangent_density(rho_J, rho_F, 1 / MID, p)      # jam -> free (ahead)
s_up, s_down = characteristic_speed(up, p), characteristic_speed(down, p)
open(joinpath(OUT, "lwr_waves.csv"), "w") do io
    println(io, "quantity,value,unit")
    for (name, value, unit) in (
            ("h_jam", h_jam, "m"), ("h_free", h_free, "m"),
            ("chord_speed", chord, "m/s"),
            ("upstream_single_shock_admissible",
             Int(single_shock_admissible(rho_F, rho_J, p)), "0/1"),
            ("downstream_single_shock_admissible",
             Int(single_shock_admissible(rho_J, rho_F, p)), "0/1"),
            ("upstream_shock_speed", s_up, "m/s"),
            ("upstream_fan_end_speed", characteristic_speed(rho_J, p), "m/s"),
            ("upstream_tangent_density", up, "cars/m"),
            ("downstream_shock_speed", s_down, "m/s"),
            ("downstream_fan_end_speed", characteristic_speed(rho_F, p), "m/s"),
            ("downstream_tangent_density", down, "cars/m"))
        println(io, name, ",", round(value; digits=5), ",", unit)
        println(rpad(name, 36), round(value; digits=4), " ", unit)
    end
end

# ---- 3. same initial jam for both models ----
"""OVM density samples: 1/headway placed halfway between a car and its leader."""
function ovm_profile(x, h)
    mid = mod.(x .+ h ./ 2, L)
    order = sortperm(mid)
    return mid[order], 1 ./ h[order]
end

h0 = similar(dev.x)
ring_headways!(h0, dev.x, L)
# centre of the jam (circular mean of the gaps shorter than MID)
jam_mid = [dev.x[i] + h0[i] / 2 for i in 1:N if h0[i] < MID]
centre = angle(sum(x -> cis(2pi * x / L), jam_mid)) / (2pi) * L
shift = L / 2 - centre                                 # put the jam mid-ring
x0 = dev.x .+ shift
v0 = dev.v
# length from conservation of cars: rho_J l + rho_F (L - l) = N
len = (N - rho_F * L) / (rho_J - rho_F)
lwr_initial(n) = block_density(L, n, L/2 - len/2, L/2 + len/2, rho_J, rho_F)

lwr = simulate_lwr(p, lwr_initial(CELLS); times=TIMES)
ovm = Dict(0.0 => ovm_profile(x0, h0))
let x = x0, v = v0, last = 0.0
    for t in TIMES[2:end]
        r = rk4_run((_, _, _) -> false, p, x, v; dt=0.05, t_max=t - last, every=20)
        x, v, last = r.x, r.v, t
        h = similar(x)
        ring_headways!(h, x, L)
        ovm[t] = ovm_profile(x, h)
    end
end

open(joinpath(OUT, "lwr_evolution.csv"), "w") do io
    println(io, "time_s,ovm_min_density,ovm_max_density,lwr_min_density,lwr_max_density")
    println("\n  t [s]   density range max-min [cars/m]:  OVM     LWR")
    for (k, t) in enumerate(TIMES)
        o = extrema(ovm[t][2])
        w = extrema(lwr[:, k])
        println(io, join((t, round.((o..., w...); digits=6)...), ","))
        @printf("  %5.0f                                %.4f  %.4f\n",
                t, o[2] - o[1], w[2] - w[1])
    end
end

# Exact prediction: the flat top of the LWR jam disappears when the end of the
# upstream fan meets the downstream shock. Check it against the numerics.
life = len / (characteristic_speed(rho_J, p) - s_down)
let out = simulate_lwr(p, lwr_initial(6400); times=[0.8life, 1.2life])
    peaks = [maximum(out[:, k]) for k in 1:2]
    open(joinpath(OUT, "lwr_waves.csv"), "a") do io
        println(io, "jam_plateau_lifetime,", round(life; digits=3), ",s")
        println(io, "peak_density_at_0.8_lifetime,", round(peaks[1]; digits=6), ",cars/m")
        println(io, "peak_density_at_1.2_lifetime,", round(peaks[2]; digits=6), ",cars/m")
    end
    @printf("\n  LWR jam plateau predicted to vanish at %.1f s\n", life)
    @printf("  numerical peak / rho_jam:  %.4f at 0.8x,  %.4f at 1.2x\n",
            (peaks ./ rho_J)...)
end

# ---- 4. does the LWR decay depend on the grid? (numerical diffusion check) ----
open(joinpath(OUT, "lwr_grid.csv"), "w") do io
    println(io, "cells,dx_m,time_s,density_range_cars_m")
    println("\n  grid check: LWR density range at t = 60 s and 300 s")
    for n in (800, 1600, 3200, 6400)
        out = simulate_lwr(p, lwr_initial(n); times=[60.0, 300.0])
        ranges = [maximum(out[:, k]) - minimum(out[:, k]) for k in 1:2]
        for (k, t) in enumerate((60.0, 300.0))
            println(io, join((n, L / n, t, round(ranges[k]; digits=6)), ","))
        end
        @printf("  cells %5d  dx %.3f m:  %.5f  %.5f\n", n, L / n, ranges...)
    end
end

# ---- 5. figure: density profiles ----
const W, PH, LEFT, TOP = 900, 120, 70, 56
rmax = 0.2
open(joinpath(OUT, "lwr_comparison.svg"), "w") do io
    H = TOP + length(TIMES) * (PH + 22) + 40
    println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$(W+LEFT+30)" height="$H" font-family="sans-serif" font-size="12">""")
    println(io, """<rect width="100%" height="100%" fill="white"/>""")
    println(io, """<text x="$LEFT" y="22" font-size="16">Same initial jam: car-following (OVM, dots) vs LWR conservation law (line)</text>""")
    println(io, """<text x="$LEFT" y="40" fill="#555">Ring L = 800 m, N = 80, a = 3 /s (illustrative parameters, numerical results). Cars drive to the right.</text>""")
    for (k, t) in enumerate(TIMES)
        y0 = TOP + (k - 1) * (PH + 22) + 14
        sx(x) = LEFT + W * x / L
        sy(r) = y0 + PH * (1 - r / rmax)
        println(io, """<text x="$LEFT" y="$(y0 - 3)">t = $(round(Int, t)) s</text>""")
        println(io, """<rect x="$LEFT" y="$y0" width="$W" height="$PH" fill="none" stroke="#bbb"/>""")
        for r in (0.0, 0.1, 0.2)
            println(io, """<text x="$(LEFT-8)" y="$(sy(r)+4)" text-anchor="end">$r</text>""")
        end
        println(io, """<line x1="$LEFT" x2="$(LEFT+W)" y1="$(sy(0.1))" y2="$(sy(0.1))" stroke="#ddd" stroke-dasharray="4 4"/>""")
        pts = join((@sprintf("%.1f,%.1f", sx((i - 0.5) * L / CELLS), sy(lwr[i, k]))
                    for i in 1:CELLS), " ")
        println(io, """<polyline points="$pts" fill="none" stroke="#1f5fa8" stroke-width="1.8"/>""")
        for (x, r) in zip(ovm[t]...)
            println(io, @sprintf("""<circle cx="%.1f" cy="%.1f" r="2.6" fill="#d9731a"/>""", sx(x), sy(r)))
        end
    end
    yb = TOP + length(TIMES) * (PH + 22) + 14
    for x in 0:100:800
        println(io, """<text x="$(LEFT + W*x/L)" y="$yb" text-anchor="middle">$x</text>""")
    end
    println(io, """<text x="$(LEFT + W/2)" y="$(yb+18)" text-anchor="middle">position on the ring [m]  (vertical axis: density [cars/m])</text>""")
    println(io, "</svg>")
end
println("\nSaved: ", joinpath(OUT, "lwr_comparison.svg"))
