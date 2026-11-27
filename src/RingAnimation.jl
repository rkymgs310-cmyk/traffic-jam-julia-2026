"""
Animation of cars on the ring road, written as one self-contained HTML file.

No external packages, scripts or network access. The page only replays
simulation results; between recorded frames it interpolates linearly.
"""
module RingAnimation

include("SpacetimeSVG.jl")
using .SpacetimeSVG: speed_color

export animation_data, write_ring_animation

json_string(s) = "\"" * replace(s, "\\" => "\\\\", "\"" => "\\\"",
                                "\n" => "\\n", "<" => "\\u003c") * "\""
json_numbers(v) = "[" * join((round(Float64(a); digits=3) for a in v), ",") * "]"
json_frames(m) = "[" * join((json_numbers(view(m, :, k)) for k in axes(m, 2)), ",") * "]"

"""
JSON text for the page. `runs` is a vector of `(label, result)`, where
`result` has the layout returned by `simulate_ovm`. All runs must share the
same recorded times (equally spaced, starting at 0) and number of cars, so
that one clock can drive them side by side.
"""
function animation_data(runs; road_length::Real, vmax::Real)
    isempty(runs) && throw(ArgumentError("need at least one run"))
    (road_length > 0 && vmax > 0) ||
        throw(ArgumentError("road_length and vmax must be positive"))
    times = runs[1].result.times
    length(times) >= 2 || throw(ArgumentError("need at least two frames"))
    step = times[2] - times[1]
    (abs(times[1]) < 1e-9 && all(d -> isapprox(d, step; atol=1e-9), diff(times))) ||
        throw(ArgumentError("times must start at 0 and be equally spaced"))
    sizes = size(runs[1].result.positions)
    for r in runs
        res = r.result
        (length(res.times) == length(times) && isapprox(res.times, times)) ||
            throw(ArgumentError("all runs need the same recorded times"))
        size(res.positions) == size(res.speeds) == sizes && sizes[2] == length(times) ||
            throw(DimensionMismatch("positions and speeds must be cars x frames"))
        (all(isfinite, res.positions) && all(isfinite, res.speeds)) ||
            throw(ArgumentError("positions and speeds must be finite"))
    end
    colors = join((json_string(speed_color(j / 100 * vmax, vmax)) for j in 0:100), ",")
    body = join(("{\"label\":$(json_string(r.label))," *
                 "\"x\":$(json_frames(r.result.positions))," *
                 "\"v\":$(json_frames(r.result.speeds))}" for r in runs), ",")
    return "{\"L\":$(Float64(road_length)),\"vmax\":$(Float64(vmax))," *
           "\"frameStep\":$(round(step; digits=9)),\"frames\":$(length(times))," *
           "\"colors\":[$colors],\"runs\":[$body]}"
end

function write_ring_animation(path::AbstractString, runs;
        road_length::Real, vmax::Real, note::AbstractString = "")
    data = animation_data(runs; road_length=road_length, vmax=vmax)
    template = read(joinpath(@__DIR__, "ring_animation.html"), String)
    html_note = replace(note, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;")
    # NOTE is replaced first so that nothing inside the data is ever rewritten
    page = replace(template, "__NOTE__" => html_note)
    page = replace(page, "__DATA__" => data)
    write(path, page)
    return path
end

end # module
