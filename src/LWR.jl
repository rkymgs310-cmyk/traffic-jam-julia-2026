"""
LWR traffic model on a ring: conservation of cars with a flux that depends only
on the local density,

    d(rho)/dt + d(q(rho))/dx = 0,      q(rho) = rho * V(1/rho),

using the same optimal velocity V as the car-following model.

Facts used here (with v = V(h), h = 1/rho):
  q'(rho)  = V(h) - h V'(h)
  q''(rho) = h^3 V''(h)
For the tanh form, V'' > 0 for h < h_c and V'' < 0 for h > h_c, so q is concave
below rho = 1/h_c and convex above it. q has exactly one maximum.
"""
module LWR

using ..TrafficJamSimulation: OVMParams, optimal_velocity, validate

export flux, characteristic_speed, critical_density, godunov_flux, simulate_lwr,
       riemann_density, single_shock_admissible, tangent_density, shock_speed,
       block_density, total_variation

function check_params(p::OVMParams)
    validate(p)
    p.velocity_offset == 0 ||
        throw(ArgumentError("LWR here assumes V(0) = 0 (velocity_offset = 0)"))
end

slope_V(h, p) = p.max_speed / (2 * p.transition_width) /
                cosh((h - p.critical_gap) / p.transition_width)^2

"""Flow rate q [cars/s] at density `rho` [cars/m]."""
flux(rho::Real, p::OVMParams) = rho > 0 ? rho * optimal_velocity(1 / rho, p) : 0.0

"""Speed q'(rho) [m/s] of a small disturbance on uniform density `rho > 0`."""
function characteristic_speed(rho::Real, p::OVMParams)
    rho > 0 || throw(ArgumentError("density must be positive"))
    h = 1 / rho
    return optimal_velocity(h, p) - h * slope_V(h, p)
end

"""Density with the largest flow. `q'` changes sign once, at some h > h_c."""
function critical_density(p::OVMParams)
    check_params(p)
    g(h) = optimal_velocity(h, p) - h * slope_V(h, p)
    lo, hi = p.critical_gap, 2 * p.critical_gap
    while g(hi) <= 0
        hi *= 2
    end
    for _ in 1:100
        mid = (lo + hi) / 2
        g(mid) > 0 ? (hi = mid) : (lo = mid)
    end
    return 2 / (lo + hi)
end

"""
Godunov flux through an interface with `left` and `right` densities. Valid
because q has a single maximum at `rho_c`: min(demand of left, supply of right).
"""
godunov_flux(left, right, p::OVMParams, rho_c) =
    min(flux(min(left, rho_c), p), flux(max(right, rho_c), p))

"""
First-order finite-volume (Godunov) solution on a ring of length
`p.road_length`. `rho0` holds cell averages. Returns the densities at the
requested `times` (cells x times).
"""
function simulate_lwr(p::OVMParams, rho0::AbstractVector{<:Real};
                      times::AbstractVector{<:Real}, cfl::Float64 = 0.9)
    check_params(p)
    n = length(rho0)
    n >= 3 || throw(ArgumentError("need at least three cells"))
    all(r -> isfinite(r) && r > 0, rho0) ||
        throw(ArgumentError("densities must be positive and finite"))
    (!isempty(times) && issorted(times) && first(times) >= 0) ||
        throw(ArgumentError("times must be non-negative and increasing"))
    0 < cfl <= 1 || throw(ArgumentError("cfl must be in (0, 1]"))
    dx = p.road_length / n
    rho_c = critical_density(p)
    # densities stay inside the initial range; |q'| is largest at an end of the
    # range or at the inflection density 1/h_c
    lo, hi = extrema(rho0)
    fastest = maximum(r -> abs(characteristic_speed(r, p)),
                      (lo, hi, clamp(1 / p.critical_gap, lo, hi)))
    dt_max = cfl * dx / max(fastest, eps())

    rho = Vector{Float64}(rho0)
    F = similar(rho)                       # F[i]: flux from cell i to i+1
    out = Matrix{Float64}(undef, n, length(times))
    t = 0.0
    for (k, target) in enumerate(times)
        steps = ceil(Int, (target - t) / dt_max)
        if steps > 0
            dt = (target - t) / steps
            for _ in 1:steps
                @inbounds for i in 1:n
                    F[i] = godunov_flux(rho[i], rho[i == n ? 1 : i+1], p, rho_c)
                end
                @inbounds for i in 1:n
                    rho[i] -= dt / dx * (F[i] - F[i == 1 ? n : i-1])
                end
            end
        end
        t = Float64(target)
        out[:, k] = rho
    end
    return out
end

"""
Cell averages for a ring that holds density `inside` on `[start, stop)` and
`outside` elsewhere (`0 <= start < stop <= L`).
"""
function block_density(L::Real, n_cells::Int, start::Real, stop::Real,
                       inside::Real, outside::Real)
    0 <= start < stop <= L || throw(ArgumentError("need 0 <= start < stop <= L"))
    dx = L / n_cells
    return [begin
                covered = max(0.0, min(stop, i * dx) - max(start, (i - 1) * dx))
                outside + (inside - outside) * covered / dx
            end for i in 1:n_cells]
end

total_variation(rho) =
    sum(i -> abs(rho[mod1(i + 1, length(rho))] - rho[i]), eachindex(rho))

"""Rankine-Hugoniot speed of a jump between two densities."""
shock_speed(left, right, p::OVMParams) =
    (flux(right, p) - flux(left, p)) / (right - left)

"""
Oleinik's condition: is the single jump from `left` to `right` an entropy
solution? For left < right the graph of q must lie on or above the chord; for
left > right on or below it. (Checked at `samples` interior densities.)
"""
function single_shock_admissible(left, right, p::OVMParams; samples::Int = 2000)
    s = shock_speed(left, right, p)
    chord(r) = flux(left, p) + s * (r - left)
    sgn = left < right ? 1 : -1
    return all(1:(samples-1)) do k
        r = left + (right - left) * k / samples
        sgn * (flux(r, p) - chord(r)) >= -1e-12
    end
end

"""
Exact entropy solution of the Riemann problem at `xi = x/t` (valid for any
flux, Osher's formula): minimize `q(r) - xi r` over r between the states when
`left < right`, maximize it when `left > right`. Found by a fine scan followed
by golden-section refinement. Does not use the Godunov scheme.
"""
function riemann_density(left, right, xi, p::OVMParams; samples::Int = 400)
    left == right && return Float64(left)
    sgn = left < right ? 1.0 : -1.0
    lo, hi = minmax(Float64(left), Float64(right))
    f(r) = sgn * (flux(r, p) - xi * r)
    grid = range(lo, hi; length = samples + 1)
    k = argmin(f.(grid))
    a, b = grid[max(k - 1, 1)], grid[min(k + 1, samples + 1)]
    phi = (sqrt(5) - 1) / 2
    for _ in 1:60
        c, d = b - phi * (b - a), a + phi * (b - a)
        f(c) < f(d) ? (b = d) : (a = c)
    end
    best = (a + b) / 2
    return argmin(f, (lo, best, hi))
end

"""
Density r between `bracket_lo` and `bracket_hi` where the line from
`(anchor, q(anchor))` touches q: q'(r) = (q(r) - q(anchor)) / (r - anchor).
This is where the shock part of a composite wave ends and the fan begins.
"""
function tangent_density(anchor, bracket_lo, bracket_hi, p::OVMParams)
    g(r) = characteristic_speed(r, p) - shock_speed(anchor, r, p)
    lo, hi = Float64(bracket_lo), Float64(bracket_hi)
    glo = g(lo)
    glo * g(hi) < 0 || throw(ArgumentError("no tangent point inside the bracket"))
    for _ in 1:100
        mid = (lo + hi) / 2
        (g(mid) > 0) == (glo > 0) ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

end # module
