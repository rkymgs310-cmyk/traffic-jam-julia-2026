using TrafficJamSimulation

# Compare a slow-to-adjust driver population with a quick-to-adjust one.
# Both runs use the same physical road, number of cars, and displacement.
slow = simulate_ovm(OVMParams(response_rate=3.0);
                    dt=0.02, t_final=60.0, perturbation=0.2, record_every=50)
fast = simulate_ovm(OVMParams(response_rate=6.0);
                    dt=0.02, t_final=60.0, perturbation=0.2, record_every=50)

out = normpath(joinpath(@__DIR__, "..", "results", "response_comparison.csv"))
mkpath(dirname(out))
open(out, "w") do io
    println(io, "time_s,spread_slow_m_s,spread_fast_m_s,mean_slow_m_s,mean_fast_m_s")
    for k in eachindex(slow.times)
        s = slow.speeds[:, k]
        f = fast.speeds[:, k]
        println(io, "$(slow.times[k]),$(maximum(s)-minimum(s)),$(maximum(f)-minimum(f)),$(sum(s)/length(s)),$(sum(f)/length(f))")
    end
end

println("Saved comparison: ", out)
for k in (1, 11, 21, 31, 41, 51, 61)
    s = slow.speeds[:, k]
    f = fast.speeds[:, k]
    println("t=", slow.times[k],
            " s  slow spread=", round(maximum(s)-minimum(s), digits=4),
            " m/s, fast spread=", round(maximum(f)-minimum(f), digits=4), " m/s")
end
println("Slow min headway: ", round(minimum(slow.headways), digits=4), " m")
println("Fast min headway: ", round(minimum(fast.headways), digits=4), " m")
