# Independent checks of the Antigravity peer review (docs/peer_review_2026-12-04.md).
# Uses no code from src/, so that it is a separate calculation, not a re-reading.
#
#   julia --pkgimages=no --project=. scripts/check_peer_review.jl     (about a minute)
#
# Results and verdicts are written up in docs/peer_review_2026-12-04_verification.md.
using Printf

# OVMParams defaults (src/TrafficJamSimulation.jl), written out again here.
const VMAX, HC, W = 16.7, 10.0, 3.5
V(h) = VMAX / 2 * (tanh((h - HC) / W) + tanh(HC / W))
Vp(h) = VMAX / (2W) * sech((h - HC) / W)^2

println("Review item 2: q(rho) = rho V(1/rho) does not vanish as rho -> infinity")
@printf("  V'(0) = %.5f 1/s; q at rho = 1e2, 1e4, 1e6: %s\n", Vp(0.0),
    join((@sprintf("%.5f", r * V(1 / r)) for r in (1e2, 1e4, 1e6)), ", "))

println("Review items 5, 6: exact linear thresholds on the ring (L = 230 m)")
for N in (22, 25)
    b = 230 / N
    @printf("  N = %d: a_c = V'(L/N)(1+cos(2pi/N)) = %.6f\n", N, Vp(b) * (1 + cos(2pi / N)))
end

println("Review item 3: mean headway between the two plateaus (a = 3, h = 5.604 / 14.396 m)")
@printf("  N from %.2f to %.2f; linearly unstable N: %s\n", 230 / 14.396, 230 / 5.604,
    string(extrema([N for N in 10:50 if 3.0 < Vp(230 / N) * (1 + cos(2pi / N))])))

println("Review item 8: share of equal-time samples in the top 1 car of d, 1 - exp(-kappa)")
for (label, k) in (("nu=4 jam", 1.0607), ("nu=4 free", 1.3166), ("nu=3 jam", 1.2688), ("nu=3 free", 1.5125))
    @printf("  %-9s kappa = %.4f: %.3f\n", label, k, 1 - exp(-k))
end

# Review item 1: does a jam keep its shape in LWR with a triangular (concave) diagram?
# Godunov scheme on a ring; for a concave flux, demand/supply gives the exact Riemann flux.
function godunov_ring(q, rhoc, rho, dx, T; cfl = 0.9, smax)
    dt = cfl * dx / smax
    n = length(rho)
    demand(r) = r <= rhoc ? q(r) : q(rhoc)
    supply(r) = r <= rhoc ? q(rhoc) : q(r)
    t = 0.0
    while t < T
        F = [min(demand(rho[i]), supply(rho[mod1(i + 1, n)])) for i in 1:n]
        rho = rho .- dt / dx .* (F .- F[[n; 1:n-1]])
        t += dt
    end
    return rho
end

println("Review item 1: LWR with a triangular diagram, jam of 100 m at 0.15 /m on an 800 m ring")
vf, wb, rmax = 16.7, 6.0, 0.18                 # free speed, backward wave speed, jam density
rhoc = wb * rmax / (vf + wb)
qtri(r) = min(vf * r, wb * (rmax - r))
@printf("  v_f = %.1f m/s, w = %.1f m/s, rho_max = %.2f /m, rho_c = %.4f /m\n", vf, wb, rmax, rhoc)
for (label, rF) in (("outside free flow", 0.03), ("outside also congested", 0.06)), n in (1600, 3200)
    dx = 800 / n
    x = ((1:n) .- 0.5) .* dx
    rho0 = [400 <= xi < 500 ? 0.15 : rF for xi in x]
    r30, r300 = (godunov_ring(qtri, rhoc, copy(rho0), dx, T; smax = max(vf, wb)) for T in (30.0, 300.0))
    above(r) = count(>(0.14), r) * dx
    @printf("  %-22s rho_out = %.2f, cells %4d: max rho at 30/300 s = %.4f/%.4f, length above 0.14 = %.1f/%.1f m, cars %.6f -> %.6f\n",
        label, rF, n, maximum(r30), maximum(r300), above(r30), above(r300), sum(rho0) * dx, sum(r300) * dx)
end
