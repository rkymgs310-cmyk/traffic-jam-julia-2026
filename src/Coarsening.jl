"""
Tools to study how long two jams survive before merging.

Uses classical RK4: merge times can be very long and sensitive, so the
first-order Euler error of `simulate_ovm` would distort them. The model
equations and V(h) are the same as in `TrafficJamSimulation`.
"""
module Coarsening

using ..TrafficJamSimulation: OVMParams, optimal_velocity

export ring_headways!, rk4_run, front_speed, tail_rates, segments, block_state

function ring_headways!(h, x, L)
    n = length(x)
    for i in 1:(n-1)
        h[i] = x[i+1] - x[i]
    end
    h[n] = x[1] + L - x[n]
    return h
end

"""
Integrate from `(x, v)` with RK4. Every `every` steps `observe(t, h, v)` is
called; the run stops early when it returns `true`. Returns `(t, x, v)`.
`ov` is the optimal velocity function (by default the tanh one of `p`).
"""
function rk4_run(observe, p::OVMParams, x0, v0; dt::Float64, t_max::Float64,
                 every::Int, ov = h -> optimal_velocity(h, p))
    n = p.n_cars
    length(x0) == length(v0) == n || throw(DimensionMismatch("one x and v per car"))
    (dt > 0 && t_max > 0 && every >= 1) || throw(ArgumentError("bad step settings"))
    x, v = Vector{Float64}(x0), Vector{Float64}(v0)
    h = similar(x)
    xs, vs = similar(x), similar(v)                     # stage state
    k1x, k1v, k2x, k2v = (similar(x) for _ in 1:4)
    k3x, k3v, k4x, k4v = (similar(x) for _ in 1:4)
    function rhs!(dx, dv, x, v)
        ring_headways!(h, x, p.road_length)
        @inbounds for i in 1:n
            h[i] > 0 || error("car ordering lost")
            dx[i] = v[i]
            dv[i] = p.response_rate * (ov(h[i]) - v[i])
        end
    end
    t = 0.0
    for step in 1:round(Int, t_max / dt)
        rhs!(k1x, k1v, x, v)
        @. xs = x + dt / 2 * k1x; @. vs = v + dt / 2 * k1v
        rhs!(k2x, k2v, xs, vs)
        @. xs = x + dt / 2 * k2x; @. vs = v + dt / 2 * k2v
        rhs!(k3x, k3v, xs, vs)
        @. xs = x + dt * k3x; @. vs = v + dt * k3v
        rhs!(k4x, k4v, xs, vs)
        @. x += dt / 6 * (k1x + 2k2x + 2k3x + k4x)
        @. v += dt / 6 * (k1v + 2k2v + 2k3v + k4v)
        t = step * dt
        if step % every == 0
            ring_headways!(h, x, p.road_length)
            observe(t, h, v) === true && break
        end
    end
    return (t = t, x = x, v = v)
end

"""
Speed of a front in car index [cars/s] between plateaus `(h, v)`:
`s = (v_plus - v_minus) / (h_plus - h_minus)`.
"""
front_speed(h_minus, v_minus, h_plus, v_plus) = (v_plus - v_minus) / (h_plus - h_minus)

"""
Spatial decay rates of a front tail on a plateau with slope `dV = V'(h*)`.
For a wave `u_j(t) = exp(mu*(j + s*t))`, linearizing
`u'' + a u' = a V'(h*) (u_{j+1} - u_j)` gives
    f(mu) = s^2 mu^2 + a s mu - a dV (exp(mu) - 1) = 0.
Besides `mu = 0` there is one negative and one positive real root when
`dV < s`. Returns `(minus, plus)`.
"""
function tail_rates(a::Real, s::Real, dV::Real)
    (a > 0 && s > 0 && 0 < dV < s) || throw(ArgumentError("need 0 < dV < s and a > 0"))
    f(m) = s^2 * m^2 + a * s * m - a * dV * expm1(m)
    function bisect(lo, hi)
        flo = f(lo)
        for _ in 1:200
            mid = (lo + hi) / 2
            (f(mid) > 0) == (flo > 0) ? (lo = mid) : (hi = mid)
        end
        return (lo + hi) / 2
    end
    # f'(0) > 0, so f < 0 just left of 0 and f > 0 just right of 0
    far_left = -1.0
    while f(far_left) <= 0
        far_left *= 2
    end
    far_right = 1.0
    while f(far_right) >= 0
        far_right *= 2
    end
    return (minus = bisect(far_left, -1e-6), plus = bisect(1e-6, far_right))
end

"""
Split the ring (in car index) into alternating jam (`h < mid`) and free
segments. Returns `(jams, lengths_jam, lengths_free)`; lengths are in cars,
fractional, from linear interpolation of the points where `h` crosses `mid`.
A crossing counts only after `h` leaves the band `mid +- margin`.
"""
function segments(h::AbstractVector, mid::Real; margin::Real = 1.5)
    n = length(h)
    side(i) = h[i] < mid - margin ? -1 : h[i] > mid + margin ? 1 : 0
    start = findfirst(i -> side(i) != 0, 1:n)
    start === nothing && return (jams = 0, lengths_jam = Float64[], lengths_free = Float64[])
    at(k) = mod1(k, n)
    state, last_k = side(start), start
    fronts = Tuple{Float64,Int}[]               # (position, new state)
    for k in (start+1):(start+n)
        s = side(at(k))
        s == 0 && continue
        if s != state
            # last crossing of `mid` between the two decided cars
            j = findlast(m -> (h[at(m)] - mid) * (h[at(m+1)] - mid) <= 0, last_k:(k-1))
            m = last_k + j - 1
            frac = (mid - h[at(m)]) / (h[at(m+1)] - h[at(m)])
            push!(fronts, (m + frac, s))
            state = s
        end
        last_k = k
    end
    jam, free = Float64[], Float64[]
    for (q, (pos, s)) in enumerate(fronts)
        next = q == length(fronts) ? fronts[1][1] + n : fronts[q+1][1]
        push!(s == -1 ? jam : free, next - pos)
    end
    return (jams = length(jam), lengths_jam = jam, lengths_free = free)
end

"""
Initial state from consecutive blocks `[(number_of_cars, headway), ...]`,
each car at its optimal speed. The headways are shifted by one common amount
so that they add up to the road length.
"""
function block_state(p::OVMParams, blocks; ov = h -> optimal_velocity(h, p))
    gaps = reduce(vcat, (fill(Float64(g), n) for (n, g) in blocks))
    length(gaps) == p.n_cars || throw(DimensionMismatch("blocks must hold n_cars cars"))
    gaps .+= (p.road_length - sum(gaps)) / p.n_cars
    all(>(0), gaps) || throw(ArgumentError("headways must be positive"))
    return (positions = [0.0; cumsum(gaps[1:end-1])],
            speeds = [ov(g) for g in gaps])
end

end # module
