using TrafficJamSimulation

# A first reproducible, illustrative experiment on a 230 m ring with 22 cars.
p = OVMParams()
result = simulate_ovm(p; dt=0.02, t_final=60.0,
                      perturbation=0.2, record_every=50)

output_dir = normpath(joinpath(@__DIR__, "..", "results"))
mkpath(output_dir)
output_file = joinpath(output_dir, "ovm_trajectories.csv")

open(output_file, "w") do io
    println(io, "time_s,car_id,position_on_ring_m,speed_m_s,headway_m")
    for col in eachindex(result.times)
        for i in 1:p.n_cars
            t = result.times[col]
            x = mod(result.positions[i, col], p.road_length)
            v = result.speeds[i, col]
            h = result.headways[i, col]
            println(io, "$t,$i,$x,$v,$h")
        end
    end
end

first_spread = maximum(result.speeds[:, 1]) - minimum(result.speeds[:, 1])
last_spread = maximum(result.speeds[:, end]) - minimum(result.speeds[:, end])
println("Cars: ", p.n_cars, ", ring length: ", p.road_length, " m")
println("Frames: ", length(result.times), ", final time: ", result.times[end], " s")
println("Initial speed spread: ", round(first_spread, digits=6), " m/s")
println("Final speed spread: ", round(last_spread, digits=6), " m/s")
println("Minimum recorded headway: ", round(minimum(result.headways), digits=4), " m")
println("Saved CSV: ", output_file)
