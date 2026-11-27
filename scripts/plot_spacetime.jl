using TrafficJamSimulation
include(joinpath(@__DIR__, "..", "src", "SpacetimeSVG.jl"))
using .SpacetimeSVG

# dt = 0.005 s, one frame every 20 steps = 0.1 s.
# Pointwise time-step convergence has NOT been reached at late times;
# the figures are for the qualitative pattern. See HANDOFF.md.
const DT = 0.005
const RECORD_EVERY = 20

output_dir = normpath(joinpath(@__DIR__, "..", "results"))
mkpath(output_dir)

function draw(result, p, name, t0, t1, label)
    file = joinpath(output_dir, name)
    write_spacetime_svg(file, result;
        road_length=p.road_length, vmax=p.max_speed, t0=t0, t1=t1,
        title="時空間図（OVM・数値計算）：$label",
        subtitle="a = $(p.response_rate) /s, N = $(p.n_cars), L = $(p.road_length) m, " *
                 "陽的Euler法 dt = $DT s, 初期変位 0.2 m")
    println("Saved: ", file)
end

for (a, t_final) in ((3.0, 460.0), (6.0, 120.0))
    p = OVMParams(response_rate=a)
    result = simulate_ovm(p; dt=DT, t_final=t_final,
                          perturbation=0.2, record_every=RECORD_EVERY)
    tag = "a$(round(Int, a))"
    draw(result, p, "spacetime_$(tag)_000-120s.svg", 0.0, 120.0, "0〜120 s")
    t_final >= 460 &&
        draw(result, p, "spacetime_$(tag)_400-460s.svg", 400.0, 460.0, "400〜460 s")
end
