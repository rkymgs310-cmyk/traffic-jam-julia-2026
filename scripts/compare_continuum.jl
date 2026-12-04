# Compare second-order continuum versions of the OVM (src/Continuum.jl) with the
# car-following model itself, in the car-number coordinate: jam and free
# headways, front speed, and the tail decay rate that sets the
# merging-time exponent. Parameters are the illustrative ones with a = 3.
# Outputs: results/continuum_fronts.csv, continuum_growth.csv, continuum_profiles.svg
using TrafficJamSimulation
using Printf
include(joinpath(@__DIR__, "..", "src", "Coarsening.jl"))
include(joinpath(@__DIR__, "..", "src", "Continuum.jl"))
using .Coarsening, .Continuum

const p = OVMParams()
const A, HC, W = 3.0, p.critical_gap, p.transition_width
const VMAX = p.max_speed
const V = h -> optimal_velocity(h, p)
const slope = h -> VMAX / (2W) / cosh((h - HC) / W)^2
const NCARS = 128
const TEND = 600.0
const OUT = normpath(joinpath(@__DIR__, "..", "results"))
mkpath(OUT)

"""Jam in the middle half of the ring, with smooth edges one car wide."""
function initial(dn)
    n = [(j - 1) * dn for j in 1:round(Int, NCARS / dn)]
    h = [HC + 4.4 * (1 - tanh(x - NCARS / 4) + tanh(x - 3NCARS / 4)) for x in n]
    return h .+ (HC - sum(h) / length(h)), V.(h)
end

"""Positions [cars] where h crosses `level` upward / downward (periodic)."""
function crossings(h, level, dn)
    up, down = Float64[], Float64[]
    m = length(h)
    for i in 1:m
        a, b = h[i] - level, h[mod1(i + 1, m)] - level
        a * b < 0 || continue
        push!(a < 0 ? up : down, (i - 1 + a / (a - b)) * dn)
    end
    return up, down
end

"""Plateaus and front speed [cars/s]."""
function measure(model; dn, dt)
    h0, v0 = initial(dn)
    track = Tuple{Float64,Float64}[]
    final = simulate_continuum(model, V, A, h0, v0; dn=dn, dt=dt, t_end=TEND,
                               every=round(Int, 0.5 / dt)) do t, h, v
        if t >= TEND - 50
            up, _ = crossings(h, HC, dn)
            length(up) == 1 && push!(track, (t, up[1]))
        end
    end
    h = final.h
    m = length(h)
    up, down = crossings(h, HC, dn)
    length(up) == 1 && length(down) == 1 || error("$model: expected one jam")
    L = m * dn
    # plateau = value half way between the two fronts
    value(x) = h[mod1(round(Int, mod(x, L) / dn) + 1, m)]
    mid_free = up[1] + mod(down[1] - up[1], L) / 2
    mid_jam = down[1] + mod(up[1] - down[1], L) / 2
    hj, hf = value(mid_jam), value(mid_free)
    pos = [track[1][2]]
    for k in 2:length(track)
        step = mod(track[k][2] - track[k-1][2] + L / 2, L) - L / 2
        push!(pos, pos[end] + step)
    end
    t = first.(track)
    tm, xm = sum(t) / length(t), sum(pos) / length(pos)
    s = -sum((t .- tm) .* (pos .- xm)) / sum(abs2, t .- tm)  # toward smaller n
    return (h = h, dn = dn, h_jam = hj, h_free = hf, s = s,
            overshoot = max(hj - minimum(h), maximum(h) - hf, 0.0))
end

"""Merging-time exponent = slower tail rate on the jam plateau."""
function tails(model, s, h)
    r = tail_rates_continuum(model, A, s, slope(h))
    return r
end

results = Dict{Symbol,Any}()
open(joinpath(OUT, "continuum_fronts.csv"), "w") do io
    println(io, "model,dn_cars,dt_s,h_jam_m,h_free_m,front_speed_cars_s,wave_speed_m_s," *
                "overshoot_m,mu_minus,mu_plus,other_roots_real_part,slower_rate")
    for model in (:lattice, :pade1, :pade2, :taylor2)
        runs = model == :lattice ? [(1.0, 0.02)] :
                                   [(0.25, 0.02), (0.125, 0.02), (0.25, 0.01)]
        for (dn, dt) in runs
            r = try
                measure(model; dn=dn, dt=dt)
            catch e
                println("$model dn=$dn dt=$dt: FAILED: ", sprint(showerror, e))
                println(io, "$model,$dn,$dt,failed")
                continue
            end
            haskey(results, model) || (results[model] = r)
            wave = V(r.h_jam) - r.h_jam * r.s
            q = tails(model, r.s, r.h_jam)
            # :pade2 has a complex pair on the plus side; :taylor2 has one root only
            other = model == :pade2 ?
                real(pade2_other_roots(A, r.s, slope(r.h_jam), q.minus)[1]) : NaN
            plus = isnan(q.plus) ? other : q.plus
            slow = isnan(plus) ? -q.minus : min(-q.minus, plus)
            row = (r.h_jam, r.h_free, r.s, wave, r.overshoot,
                   q.minus, q.plus, other, slow)
            println(io, join((model, dn, dt, round.(row; digits=5)...), ","))
            @printf("%-8s dn=%.3f dt=%.2f  h=%.4f/%.4f  s=%.4f cars/s  c=%.3f m/s  overshoot=%.3f  mu=%.3f/%.3f (complex re %.3f)  slower=%.4f\n",
                    model, dn, dt, r.h_jam, r.h_free, r.s, wave,
                    r.overshoot, q.minus, q.plus, other, slow)
            flush(stdout)
        end
    end
end
exact = pade1_front(A, VMAX, HC, W)
@printf("\nexact pade1 theory: s = a/2 = %.4f, h = %.4f/%.4f\n",
        exact.speed, exact.h_jam, exact.h_free)

# growth rate of small disturbances on uniform flow h = HC, versus wave number
open(joinpath(OUT, "continuum_growth.csv"), "w") do io
    println(io, "k_rad_per_car,lattice,pade1,pade2,taylor2")
    for k in 0.05:0.05:2pi
        rates = [growth_rate_continuum(m, k, A, slope(HC))
                 for m in (:lattice, :pade1, :pade2, :taylor2)]
        println(io, join(round.((k, rates...); digits=6), ","))
    end
end

# figure: final jam profiles, each centred on its jam
const COLORS = Dict(:lattice => "#d9731a", :pade1 => "#1f5fa8",
                    :pade2 => "#1d7a57", :taylor2 => "#8a4fa8")
const LABEL = Dict(:lattice => "car-following (OVM)", :pade1 => "continuum, 1st-order Pade",
                   :pade2 => "continuum, 2nd-order Pade", :taylor2 => "continuum, Taylor 2nd order")
open(joinpath(OUT, "continuum_profiles.svg"), "w") do io
    println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="980" height="470" font-family="sans-serif" font-size="12">""")
    println(io, """<rect width="100%" height="100%" fill="white"/>""")
    println(io, """<text x="60" y="22" font-size="16">One developed jam: car-following model vs continuum versions (a = 3 /s)</text>""")
    println(io, """<text x="60" y="40" fill="#555">Numerical results, illustrative parameters. Horizontal axis: car number relative to the jam centre.</text>""")
    sx(n) = 60 + (n + 50) * 9.0
    sy(h) = 420 - (h - 3) * 28.0
    for h in 4:2:16
        println(io, """<line x1="60" x2="960" y1="$(sy(h))" y2="$(sy(h))" stroke="#eee"/><text x="52" y="$(sy(h)+4)" text-anchor="end">$h</text>""")
    end
    for n in -50:10:50
        println(io, """<text x="$(sx(n))" y="440" text-anchor="middle">$n</text>""")
    end
    println(io, """<text x="14" y="240" transform="rotate(-90 14 240)" text-anchor="middle">headway h [m]</text><text x="510" y="460" text-anchor="middle">car number</text>""")
    row = 0
    for model in (:pade1, :pade2, :taylor2, :lattice)
        haskey(results, model) || continue
        r = results[model]
        m, L = length(r.h), length(r.h) * r.dn
        up, down = crossings(r.h, HC, r.dn)
        centre = down[1] + mod(up[1] - down[1], L) / 2
        pts = [(mod((i - 1) * r.dn - centre + L / 2, L) - L / 2, r.h[i]) for i in 1:m]
        pts = sort(filter(q -> -50 <= q[1] <= 50, pts))
        if model == :lattice
            for (n, h) in pts
                println(io, @sprintf("""<circle cx="%.1f" cy="%.1f" r="3" fill="%s"/>""", sx(n), sy(h), COLORS[model]))
            end
        else
            line = join((@sprintf("%.1f,%.1f", sx(n), sy(h)) for (n, h) in pts), " ")
            println(io, """<polyline points="$line" fill="none" stroke="$(COLORS[model])" stroke-width="1.8"/>""")
        end
        y = 175 + 18row
        println(io, """<rect x="400" y="$(y-9)" width="14" height="6" fill="$(COLORS[model])"/><text x="420" y="$y">$(LABEL[model])</text>""")
        row += 1
    end
    println(io, "</svg>")
end
println("Saved: ", joinpath(OUT, "continuum_profiles.svg"))
