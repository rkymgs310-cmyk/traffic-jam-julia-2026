# POST-HOC robustness checks of the registered H2 result (not part of the
# pre-registered verdict): halve the time step, and use a longer ring.
# Same window and fit rules as scripts/test_asymmetric_merge.jl.
using TrafficJamSimulation
include(joinpath(@__DIR__, "..", "src", "Coarsening.jl"))
include(joinpath(@__DIR__, "..", "src", "Asymmetric.jl"))
using .Coarsening, .Asymmetric
using Printf

const CONDITIONS = [(nu = 4.0, a = 2.0, h_jam = 2.0545, h_free = 11.7646,
                     kappa_jam = 1.0607, kappa_free = 1.3166),
                    (nu = 3.0, a = 2.0, h_jam = 1.3723, h_free = 13.2940,
                     kappa_jam = 1.2688, kappa_free = 1.5125)]
const SMALL = 7                       # initial size of the small segment

function run_fit(c, kind; n, dt, t_max=2.0e5)
    r = RichardsOV(nu=c.nu)
    ov = h -> richards(h, r)
    J, F = c.h_jam, c.h_free
    p = OVMParams(n_cars=n, road_length=n * (J + F) / 2, response_rate=c.a)
    half, quarter = n ÷ 2, n ÷ 4
    blocks = kind == :jam ?
        [(half - SMALL, J), (quarter, F), (SMALL, J), (quarter, F)] :
        [(quarter, J), (half - SMALL, F), (quarter, J), (SMALL, F)]
    st = block_state(p, blocks; ov=ov)
    mid, margin = (J + F) / 2, min(1.5, (F - J) / 4)
    samples = Tuple{Float64,Float64,Symbol}[]
    merged, quiet = Ref(NaN), Ref(0)
    rk4_run(p, st.positions, st.speeds; dt=dt, t_max=t_max,
            every=round(Int, 1.0 / dt), ov=ov) do t, h, v
        s = segments(h, mid; margin=margin)
        if s.jams == 2
            j, f = minimum(s.lengths_jam), minimum(s.lengths_free)
            push!(samples, (t, min(j, f), j < f ? :jam : :free))
        end
        if s.jams <= 1
            quiet[] == 0 && (merged[] = t)
            quiet[] += 1
        else
            quiet[] = 0
        end
        quiet[] >= 20
    end
    T = quiet[] >= 20 ? merged[] : NaN
    kappa = kind == :jam ? c.kappa_jam : c.kappa_free
    window = [(d, T - t) for (t, d, k) in samples
              if k == kind && kappa * d >= 5 && 0 < T - t <= T / 2]
    length(window) >= 20 || return (T = T, slope = NaN)
    x, y = first.(window), log.(last.(window))
    xm, ym = sum(x) / length(x), sum(y) / length(y)
    return (T = T, slope = sum((x .- xm) .* (y .- ym)) / sum(abs2, x .- xm))
end

open(joinpath(@__DIR__, "..", "results", "asym_merge_verify.csv"), "w") do io
    println(io, "nu,small_segment,n_cars,dt_s,merge_time_s,fitted_slope,predicted_kappa")
    for c in CONDITIONS, kind in (:jam, :free)
        kappa = kind == :jam ? c.kappa_jam : c.kappa_free
        for (n, dt) in ((80, 0.05), (80, 0.025), (120, 0.05))
            r = run_fit(c, kind; n=n, dt=dt)
            println(io, join((c.nu, kind, n, dt, r.T, round(r.slope; digits=4), kappa), ","))
            flush(io)
            @printf("nu=%g %s N=%d dt=%.3f: T=%.0f slope=%.4f (predicted %.4f, %+.2f%%)\n",
                    c.nu, kind, n, dt, r.T, r.slope, kappa, 100 * (r.slope / kappa - 1))
            flush(stdout)
        end
    end
end
