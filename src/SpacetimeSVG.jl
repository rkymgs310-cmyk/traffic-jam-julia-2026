"""
Space-time diagram of cars on a ring, written directly as SVG.

No external packages are used. This module only draws existing simulation
results; it does not change the numerical model.
"""
module SpacetimeSVG

export speed_color, spacetime_points, write_spacetime_svg

# One-hue sequential ramp, ordered from slow (dark) to fast (light).
const RAMP = ((13, 54, 107), (24, 79, 149), (37, 106, 191), (57, 135, 229),
              (109, 167, 236), (158, 197, 244))
const HIGHLIGHT = "#eb6834"

"""Color for speed `v` on the fixed scale 0..`vmax`. Out-of-range values are clamped."""
function speed_color(v::Real, vmax::Real)
    vmax > 0 || throw(ArgumentError("vmax must be positive"))
    isfinite(v) || throw(ArgumentError("speed must be finite"))
    s = clamp(v / vmax, 0, 1) * (length(RAMP) - 1)
    k = min(floor(Int, s) + 1, length(RAMP) - 1)
    f = s - (k - 1)
    rgb = ntuple(j -> round(Int, RAMP[k][j] + f * (RAMP[k+1][j] - RAMP[k][j])), 3)
    return "#" * join(string(c; base=16, pad=2) for c in rgb)
end

"""
Points `(t, x, v, car)` with `t0 <= t <= t1`.

`x` is the position on the ring, `mod(unwrapped position, road_length)`.
`result` has the layout returned by `simulate_ovm`.
"""
function spacetime_points(result, road_length::Real, t0::Real, t1::Real)
    road_length > 0 || throw(ArgumentError("road_length must be positive"))
    t0 < t1 || throw(ArgumentError("time window must satisfy t0 < t1"))
    tol = 1e-9
    (first(result.times) <= t0 + tol && last(result.times) >= t1 - tol) ||
        throw(ArgumentError("time window is outside the simulated times"))
    cols = findall(t -> t0 - tol <= t <= t1 + tol, result.times)
    isempty(cols) && throw(ArgumentError("no recorded frame in the time window"))
    return [(t = result.times[k], x = mod(result.positions[i, k], road_length),
             v = result.speeds[i, k], car = i)
            for k in cols for i in axes(result.positions, 1)]
end

escape_xml(s) = replace(s, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;")
num(a) = string(round(Float64(a); digits=2))

# Evenly spaced "round" tick values inside [lo, hi].
function ticks(lo, hi, step)
    return (ceil(Int, lo / step - 1e-9):floor(Int, hi / step + 1e-9)) .* step
end

"""
Write a space-time diagram: time (horizontal), ring position (vertical, in the
driving direction upward), color = speed. `highlight_car` is overdrawn so that
one car's motion can be compared with the motion of the slow regions.
Points are not joined, so no false line appears where the ring wraps around.
"""
function write_spacetime_svg(path::AbstractString, result;
        road_length::Real, vmax::Real, t0::Real, t1::Real,
        title::AbstractString, subtitle::AbstractString = "",
        highlight_car::Int = 1)
    points = spacetime_points(result, road_length, t0, t1)
    1 <= highlight_car <= size(result.positions, 1) ||
        throw(ArgumentError("highlight_car is out of range"))

    left, top, width, height = 70.0, 78.0, 900.0, 460.0
    total_w, total_h = 1100, 600
    px(t) = left + (t - t0) / (t1 - t0) * width
    py(x) = top + height - x / road_length * height

    open(path, "w") do io
        println(io, """<?xml version="1.0" encoding="UTF-8"?>""")
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$total_w" height="$total_h" viewBox="0 0 $total_w $total_h" font-family="system-ui, 'Segoe UI', 'Yu Gothic UI', sans-serif">""")
        println(io, """<rect width="100%" height="100%" fill="#fcfcfb"/>""")
        println(io, """<text x="$left" y="28" font-size="18" font-weight="600" fill="#0b0b0b">$(escape_xml(title))</text>""")
        println(io, """<text x="$left" y="50" font-size="13" fill="#52514e">$(escape_xml(subtitle))</text>""")

        step_t = (t1 - t0) > 80 ? 20 : 10
        for t in ticks(t0, t1, step_t)
            println(io, """<line x1="$(num(px(t)))" y1="$top" x2="$(num(px(t)))" y2="$(top+height)" stroke="#e1e0d9"/>""")
            println(io, """<text x="$(num(px(t)))" y="$(top+height+20)" font-size="12" text-anchor="middle" fill="#52514e">$(round(Int, t))</text>""")
        end
        step_x = road_length > 150 ? 50 : 10
        for x in ticks(0, road_length, step_x)
            println(io, """<line x1="$left" y1="$(num(py(x)))" x2="$(left+width)" y2="$(num(py(x)))" stroke="#e1e0d9"/>""")
            println(io, """<text x="$(left-8)" y="$(num(py(x)+4))" font-size="12" text-anchor="end" fill="#52514e">$(round(Int, x))</text>""")
        end

        println(io, """<g class="cars">""")
        for p in points
            println(io, """<circle cx="$(num(px(p.t)))" cy="$(num(py(p.x)))" r="1.4" fill="$(speed_color(p.v, vmax))"/>""")
        end
        println(io, "</g>")
        println(io, """<g class="highlight" fill="$HIGHLIGHT">""")
        for p in points
            p.car == highlight_car || continue
            println(io, """<circle cx="$(num(px(p.t)))" cy="$(num(py(p.x)))" r="1.7"/>""")
        end
        println(io, "</g>")

        println(io, """<rect x="$left" y="$top" width="$width" height="$height" fill="none" stroke="#c3c2b7"/>""")
        println(io, """<text x="$(left+width/2)" y="$(top+height+42)" font-size="13" text-anchor="middle" fill="#0b0b0b">時刻 t [s]</text>""")
        println(io, """<text transform="translate(20 $(top+height/2)) rotate(-90)" font-size="13" text-anchor="middle" fill="#0b0b0b">円周上の位置 x mod L [m]（上向きが進行方向）</text>""")

        # Color bar on a fixed 0..vmax scale, so different figures are comparable.
        bar_x, bar_h, n = left + width + 40, 300.0, 100
        println(io, """<text x="$(bar_x-8)" y="$(top+14)" font-size="12" fill="#0b0b0b">速度 [m/s]</text>""")
        for j in 0:(n-1)
            y = top + 30 + bar_h * (1 - (j + 1) / n)
            println(io, """<rect x="$bar_x" y="$(num(y))" width="18" height="$(num(bar_h/n+0.6))" fill="$(speed_color((j+0.5)/n*vmax, vmax))"/>""")
        end
        for f in (0.0, 0.25, 0.5, 0.75, 1.0)
            y = top + 30 + bar_h * (1 - f)
            println(io, """<text x="$(bar_x+26)" y="$(num(y+4))" font-size="12" fill="#52514e">$(round(f*vmax; digits=1))</text>""")
        end
        println(io, """<circle cx="$(bar_x+5)" cy="$(top+bar_h+62)" r="5" fill="$HIGHLIGHT"/>""")
        println(io, """<text x="$(bar_x+16)" y="$(top+bar_h+66)" font-size="12" fill="#0b0b0b">$(highlight_car)号車</text>""")
        println(io, "</svg>")
    end
    return path
end

end # module
