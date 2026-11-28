# H2, STEP 1 (run before any two-jam run with nu != 1): predict the tail decay
# rates of the jam side and the free side for asymmetric optimal velocities.
# Only ONE large jam per ring is simulated.
using TrafficJamSimulation
include(joinpath(@__DIR__, "..", "src", "Coarsening.jl"))
include(joinpath(@__DIR__, "..", "src", "Asymmetric.jl"))
using .Coarsening, .Asymmetric
using Printf

const CONDITIONS = [(nu = 4.0, a = 2.0, guess = (2.1, 11.7)),
                    (nu = 3.0, a = 2.0, guess = (1.4, 13.3))]
const RINGS = (80, 120)
const DT = 0.05
const FLAT = 1e-5          # plateau counts as flat below this spread [m]
const CHUNK, T_LIMIT = 500.0, 40000.0

"""Spread of h over five cars at the middle of the longest run satisfying `side`."""
function plateau(h, side)
    n = length(h)
    best, stop, len = 0, 0, 0
    for k in 1:2n
        len = side(h[mod1(k, n)]) ? len + 1 : 0
        best < len <= n && ((best, stop) = (len, k))
    end
    c = stop - best ÷ 2
    values = [h[mod1(c + j, n)] for j in -2:2]
    return (h = values[3], spread = maximum(values) - minimum(values))
end

"""Run one large jam until both plateaus are flat and stop changing."""
function converged_plateaus(nu, a, n, guess)
    r = RichardsOV(nu=nu)
    ov = h -> richards(h, r)
    p = OVMParams(n_cars=n, road_length=n * sum(guess) / 2, response_rate=a)
    st = block_state(p, [(n ÷ 2, guess[1]), (n - n ÷ 2, guess[2])]; ov=ov)
    x, v, t, previous = st.positions, st.speeds, 0.0, (Inf, Inf)
    while t < T_LIMIT
        s = rk4_run((_, _, _) -> false, p, x, v; dt=DT, t_max=CHUNK, every=1000, ov=ov)
        x, v, t = s.x, s.v, t + CHUNK
        h = similar(x)
        ring_headways!(h, x, p.road_length)
        mid = (minimum(h) + maximum(h)) / 2
        j, f = plateau(h, <(mid)), plateau(h, >(mid))
        f.h - j.h > 2 || error("jam decayed: nu=$nu a=$a n=$n at t=$t")
        change = max(abs(j.h - previous[1]), abs(f.h - previous[2]))
        if max(j.spread, f.spread) < FLAT && change < FLAT &&
           segments(h, mid).jams == 1
            return (h_jam = j.h, h_free = f.h, t = t, min_speed = minimum(v))
        end
        previous = (j.h, f.h)
    end
    error("plateaus did not converge: nu=$nu a=$a n=$n")
end

output_file = normpath(joinpath(@__DIR__, "..", "results", "asym_prediction.csv"))
mkpath(dirname(output_file))
open(output_file, "w") do io
    println(io, "nu,a_1_s,n_cars,converged_at_s,h_jam_m,h_free_m,front_speed_cars_s," *
                "dV_jam,dV_free,mu_minus_jam,mu_plus_jam,mu_minus_free,mu_plus_free," *
                "kappa_jam,kappa_free,kappa_ratio_free_over_jam")
    for c in CONDITIONS
        r = RichardsOV(nu=c.nu)
        steepest = richards_slope(inflection_headway(r), r)
        steepest > c.a / 2 || error("uniform flow is stable everywhere: nu=$(c.nu)")
        for n in RINGS
            q = converged_plateaus(c.nu, c.a, n, c.guess)
            s = front_speed(q.h_jam, richards(q.h_jam, r),
                            q.h_free, richards(q.h_free, r))
            dj, df = richards_slope(q.h_jam, r), richards_slope(q.h_free, r)
            rj, rf = tail_rates(c.a, s, dj), tail_rates(c.a, s, df)
            kj, kf = min(-rj.minus, rj.plus), min(-rf.minus, rf.plus)
            println(io, join(round.((c.nu, c.a, n, q.t, q.h_jam, q.h_free, s, dj, df,
                                     rj.minus, rj.plus, rf.minus, rf.plus,
                                     kj, kf, kf / kj); digits=5), ","))
            flush(io)
            @printf("nu=%g a=%g N=%d (t=%.0f): h=%.4f/%.4f s=%.4f min v=%.3f | jam: V'=%.3f mu=%.3f/%.3f | free: V'=%.3f mu=%.3f/%.3f | kJ=%.4f kF=%.4f ratio=%.4f\n",
                    c.nu, c.a, n, q.t, q.h_jam, q.h_free, s, q.min_speed,
                    dj, rj.minus, rj.plus, df, rf.minus, rf.plus, kj, kf, kf / kj)
        end
    end
end
println("Saved: ", output_file)
