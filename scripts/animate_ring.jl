using TrafficJamSimulation
include(joinpath(@__DIR__, "..", "src", "RingAnimation.jl"))
using .RingAnimation

# Same settings as the space-time diagrams: dt = 0.005 s, one frame every 0.1 s.
const DT = 0.005
const T_FINAL = 200.0

runs = map((3.0, 6.0)) do a
    p = OVMParams(response_rate=a)
    result = simulate_ovm(p; dt=DT, t_final=T_FINAL, perturbation=0.2,
                          record_every=round(Int, 0.1 / DT))
    (label = "a = $a /s（$(a < 5 ? "反応が遅い" : "反応が速い")）", result = result)
end

p = OVMParams()
output_file = normpath(joinpath(@__DIR__, "..", "results", "ring_animation.html"))
mkpath(dirname(output_file))
write_ring_animation(output_file, collect(runs);
    road_length=p.road_length, vmax=p.max_speed,
    note="N = $(p.n_cars) 台、道路1周 $(round(Int, p.road_length)) m、" *
         "最初に1台だけ 0.2 m ずらす。陽的Euler法 dt = $DT s。" *
         "後半の各車の位置は時間刻みに依存します。")
println("Saved: ", output_file, " (", round(filesize(output_file) / 1e6; digits=2), " MB)")
println("Open it in a web browser.")
