# Compare the tail-linearization decay rate with the merging-time scale n0 that
# Yang, Xu, Pang, Monterola measured numerically (arXiv:1407.3177v3,
# Phys. Rev. E 93, 042212 (2016)): t_a ~ exp(n/n0), their Fig. 3.
#
# This is a RETROSPECTIVE comparison (their data were already published). The
# formula, `tail_rates`, is unchanged since commit 75a8072, made before this
# paper was read in this project.
#
# Data: (s_c2, n0) read from the circle centres in the vector figure
# https://arxiv.org/html/1407.3177v3/interaction2.svg using its axis ticks
# (x: 68.76257 -> 0.0 and 330.3854 -> 1.5; y: 223.8784 -> 0, 22.8405 per unit).
using TrafficJamSimulation
using Printf
include(joinpath(@__DIR__, "..", "src", "Coarsening.jl"))
using .Coarsening

const CENTRES = [(327.0715, 189.3208), (289.7466, 188.1331), (247.0149, 184.9126),
    (193.4694, 175.2282), (180.0395, 171.4824), (172.5396, 168.3076),
    (165.0398, 164.3105), (147.0750, 154.3064), (124.0522, 123.2662),
    (108.0060, 92.61439)]
const DATA = [((x - 68.76257) / ((330.3854 - 68.76257) / 1.5),
               (223.8784 - y) / 22.8405) for (x, y) in CENTRES]

# Their model: s'' + k1 s' = k2 (tanh s_{n+1} - tanh s_n), kappa = k1^2/k2.
# It is the model here with s = (h - hc)/w, k1 = a and k2 = a vmax/(2w).
const BASE = OVMParams()
sensitivity(kappa) = kappa * BASE.max_speed / (2 * BASE.transition_width)

"""Coexisting plateaus of one large jam, run until flat and stationary."""
function coexistence(kappa; n=160, dt=0.05, flat=1e-6, chunk=200.0, t_limit=2.0e5)
    a = sensitivity(kappa)
    p = OVMParams(n_cars=n, road_length=n * BASE.critical_gap, response_rate=a)
    hc, w = p.critical_gap, p.transition_width
    guess = min(1.6, sqrt(1.25 * (2 - kappa)) * 1.05)
    st = block_state(p, [(n ÷ 2, hc - w * guess), (n - n ÷ 2, hc + w * guess)])
    x, v, t, previous = st.positions, st.speeds, 0.0, Inf
    while t < t_limit
        r = rk4_run((_, _, _) -> false, p, x, v; dt=dt, t_max=chunk, every=10^6)
        x, v, t = r.x, r.v, t + chunk
        h = similar(x)
        ring_headways!(h, x, p.road_length)
        amplitude = (maximum(h) - minimum(h)) / (2w)
        # middle of each half: five cars far from both fronts
        order = sortperm(h)
        spread = max(h[order[20]] - h[order[1]], h[order[end]] - h[order[end-19]]) / w
        if spread < flat && abs(amplitude - previous) < flat
            segments(h, hc; margin=min(1.5, w * amplitude / 2)).jams == 1 ||
                error("not a single jam at kappa=$kappa")
            return amplitude
        end
        amplitude > 0.02 || error("jam decayed at kappa=$kappa")
        previous = amplitude
    end
    error("plateaus did not converge at kappa=$kappa")
end

"""Predicted tail decay rate per car on the plateau +-sc2."""
function decay_rate(kappa, sc2)
    a = sensitivity(kappa)
    dV = BASE.max_speed / (2 * BASE.transition_width) / cosh(sc2)^2   # V'(h*)
    # front speed in cars/s: (v+ - v-)/(h+ - h-)  (their Eq. (7))
    speed = BASE.max_speed / (2 * BASE.transition_width) * tanh(sc2) / sc2
    r = tail_rates(a, speed, dV)
    return min(-r.minus, r.plus)
end

"""kappa whose coexisting amplitude equals `target` (secant iteration)."""
function kappa_for(target)
    k0 = clamp(2 - target^2 / 1.25, 0.9, 1.97)
    k1 = k0 - 0.03
    f0, f1 = coexistence(k0) - target, coexistence(k1) - target
    for _ in 1:20
        abs(f1) < 2e-4 && return k1
        k2 = clamp(k1 - f1 * (k1 - k0) / (f1 - f0), 0.7, 1.985)
        k0, f0, k1 = k1, f1, k2
        f1 = coexistence(k1) - target
    end
    error("no kappa found for sc2=$target")
end

out = joinpath(@__DIR__, "..", "results", "yang2016_comparison.csv")
mkpath(dirname(out))
open(out, "w") do io
    println(io, "sc2,n0_figure,kappa_model,decay_rate_per_car," *
                "n0_predicted_if_log10,n0_predicted_if_ln,figure_times_decay_rate")
    println(" sc2    n0(fig)  kappa   mu     ln10/mu  1/mu    n0*mu")
    for (sc2, n0) in sort(DATA)
        kappa = kappa_for(sc2)
        mu = decay_rate(kappa, sc2)
        row = (sc2, n0, kappa, mu, log(10) / mu, 1 / mu, n0 * mu)
        println(io, join(round.(row; digits=5), ","))
        flush(io)
        @printf("%.3f  %.3f   %.4f  %.4f  %.3f    %.3f  %.4f\n", row...)
        flush(stdout)
    end
end
println("ln(10) = ", round(log(10); digits=4))
println("Saved: ", out)
