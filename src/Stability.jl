"""
Linear stability of uniform flow in the ring OVM, and its numerical check.

Uniform flow: every headway is b = L/N. A small disturbance proportional to
exp(i*k*j + lambda*t), k = 2pi*m/N (j = car index), satisfies
    lambda^2 + a*lambda - a*V'(b)*(exp(i*k) - 1) = 0.
Explicit Euler multiplies the same linear mode by (1 + dt*lambda) per step.

Functions take any parameter object with the fields of `OVMParams`.
"""
module Stability

export velocity_slope, mode_eigenvalues, mode_growth_rate, growth_rate,
       critical_response, mode_amplitudes, max_disturbance, fit_growth_rate,
       classify_outcome

"""dV/dh of the tanh optimal-velocity function."""
velocity_slope(h::Real, p) =
    p.max_speed / (2 * p.transition_width) *
    sech((h - p.critical_gap) / p.transition_width)^2

"""Both roots lambda of the dispersion relation for mode `m`."""
function mode_eigenvalues(p, m::Int)
    1 <= m < p.n_cars || throw(ArgumentError("mode must be in 1:n_cars-1"))
    a = p.response_rate
    slope = velocity_slope(p.road_length / p.n_cars, p)
    c = -a * slope * (cis(2pi * m / p.n_cars) - 1)
    root = sqrt(complex(a^2 - 4c))
    return ((-a + root) / 2, (-a - root) / 2)
end

"""
Growth rate [1/s] of mode `m`; positive means growing. With `dt = nothing`
it is for the differential equation, otherwise for explicit Euler with step dt.
"""
function mode_growth_rate(p, m::Int; dt = nothing)
    roots = mode_eigenvalues(p, m)
    dt === nothing && return maximum(real, roots)
    return maximum(l -> log(abs(1 + dt * l)) / dt, roots)
end

"""Largest growth rate over all disturbance modes, and that mode."""
function growth_rate(p; dt = nothing)
    modes = 1:(p.n_cars ÷ 2)           # m and N-m are complex conjugates
    mode = argmax(m -> mode_growth_rate(p, m; dt=dt), modes)
    return (rate = mode_growth_rate(p, mode; dt=dt), mode = mode)
end

"""
Response rate `a` at the stability boundary for this road length and car
number: uniform flow is unstable for smaller `a`.

Differential equation: a_c = V'(L/N) * (1 + cos(2pi/N)) (mode m = 1).
With `dt`, the Euler boundary is found by bisection.
"""
function critical_response(p; dt = nothing)
    exact = velocity_slope(p.road_length / p.n_cars, p) * (1 + cos(2pi / p.n_cars))
    dt === nothing && return exact
    rate(a) = growth_rate(with_response(p, a); dt=dt).rate
    lo, hi = exact / 4, 4 * exact
    (rate(lo) > 0 && rate(hi) < 0) ||
        throw(ArgumentError("Euler stability boundary is not bracketed"))
    for _ in 1:60
        mid = (lo + hi) / 2
        rate(mid) > 0 ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

with_response(p, a) = typeof(p)(road_length=p.road_length, n_cars=p.n_cars,
    response_rate=a, max_speed=p.max_speed, critical_gap=p.critical_gap,
    transition_width=p.transition_width, velocity_offset=p.velocity_offset)

"""
Amplitude [m] of Fourier mode `m` (in car index) of the headway disturbance,
one value per recorded frame.
"""
function mode_amplitudes(result, road_length::Real, m::Int)
    n = size(result.headways, 1)
    b = road_length / n
    return [abs(sum((result.headways[j, k] - b) * cis(-2pi * m * j / n)
                    for j in 1:n)) / n for k in eachindex(result.times)]
end

"""Largest headway disturbance `max_j |h_j - L/N|` [m] in each recorded frame."""
function max_disturbance(result, road_length::Real)
    b = road_length / size(result.headways, 1)
    return [maximum(h -> abs(h - b), view(result.headways, :, k))
            for k in eachindex(result.times)]
end

"""
Least-squares slope of log(amplitude), using frames with `t >= t_min` while
`amplitude >= floor` (above round-off) and `disturbance <= ceiling` (linear).
Returns `nothing` if fewer than `min_frames` remain.

`disturbance` must measure the WHOLE disturbance (see `max_disturbance`):
another mode that grows faster can make the fitted mode nonlinear while its
own amplitude is still small.
"""
function fit_growth_rate(times, amplitudes, disturbance; t_min::Real = 10.0,
        floor::Real = 1e-10, ceiling::Real = 1e-3, min_frames::Int = 20)
    cols = Int[]
    for k in eachindex(times)
        times[k] >= t_min || continue
        (amplitudes[k] >= floor && disturbance[k] <= ceiling) || break
        push!(cols, k)
    end
    length(cols) >= min_frames || return nothing
    t, y = times[cols], log.(amplitudes[cols])
    tm, ym = sum(t) / length(t), sum(y) / length(y)
    slope = sum((t .- tm) .* (y .- ym)) / sum(abs2, t .- tm)
    return (rate = slope, t_start = t[1], t_end = t[end])
end

"""
Outcome of a long run from the speed spread `max_j v_j - min_j v_j` per frame,
using the last two windows of length `window` [s]:
- `:jam`       spread stays above `jam_level` and its mean changes by < 5 %
- `:decayed`   spread stays below `calm_level` and is not increasing
- `:undecided` anything else (still evolving at the end of the run)
These are finite-time labels, not a proof of the t -> infinity behaviour.
"""
function classify_outcome(times, spread; window::Real = 100.0,
        jam_level::Real = 1.0, calm_level::Real = 0.05)
    t_end = last(times)
    t_end - first(times) >= 2window || throw(ArgumentError("run is too short"))
    late = spread[findall(t -> t > t_end - window, times)]
    early = spread[findall(t -> t_end - 2window < t <= t_end - window, times)]
    avg(v) = sum(v) / length(v)
    if minimum(late) > jam_level && abs(avg(late) - avg(early)) < 0.05 * avg(early)
        return :jam
    elseif maximum(late) < calm_level && maximum(late) <= maximum(early) + 1e-9
        return :decayed
    end
    return :undecided
end

end # module
