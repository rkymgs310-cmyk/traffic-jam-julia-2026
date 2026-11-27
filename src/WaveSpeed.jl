"""
Speed of a congestion wave on a ring, measured from simulation results.

`result` has the layout returned by `simulate_ovm`: `times`, and
cars x frames matrices `positions` (unwrapped) and `speeds`.
Positive speed means the driving direction; negative means backward.
"""
module WaveSpeed

export downward_crossings, follower_wave_speeds, summarize, fourier_wave_speed

function check_window(result, t0, t1)
    t0 < t1 || throw(ArgumentError("time window must satisfy t0 < t1"))
    (first(result.times) <= t0 + 1e-9 && last(result.times) >= t1 - 1e-9) ||
        throw(ArgumentError("time window is outside the simulated times"))
end

# ---- Method 1: pass the same slowdown from each car to the car behind it ----

"""
For each car, the events `(t, x)` where its speed falls through `threshold`
(entering a slow region), with `t0 <= t <= t1`. Time and unwrapped position
are linearly interpolated.

A fall counts only if the speed goes from at least `threshold + margin` to at
most `threshold - margin`. This rejects tiny wiggles around the threshold.
"""
function downward_crossings(result, threshold::Real, t0::Real, t1::Real;
                            margin::Real = 0.5)
    check_window(result, t0, t1)
    margin > 0 || throw(ArgumentError("margin must be positive"))
    t, v, x = result.times, result.speeds, result.positions
    events = [NamedTuple{(:t, :x),Tuple{Float64,Float64}}[] for _ in axes(v, 1)]
    for i in axes(v, 1)
        armed = false
        pending = nothing
        for k in eachindex(t)
            if v[i, k] >= threshold + margin
                armed, pending = true, nothing
                continue
            end
            armed || continue
            if v[i, k-1] >= threshold > v[i, k]
                s = (v[i, k-1] - threshold) / (v[i, k-1] - v[i, k])
                pending = (t = t[k-1] + s * (t[k] - t[k-1]),
                           x = x[i, k-1] + s * (x[i, k] - x[i, k-1]))
            end
            if v[i, k] <= threshold - margin && pending !== nothing
                t0 <= pending.t <= t1 && push!(events[i], pending)
                armed, pending = false, nothing
            end
        end
    end
    return events
end

"""
One speed sample per hand-over of a slowdown from car `i` to its follower
`i-1`: (follower position - leader position) / (time difference).

The follower of car 1 is the last car. In car 1's frame the last car is one
road length behind its stored position, so `road_length` is subtracted.

Assumes the slowdown moves from a car to the car behind it, and reaches the
follower before the leader meets the next slowdown. Other pairs are skipped.
"""
function follower_wave_speeds(events, road_length::Real)
    n = length(events)
    samples = Float64[]
    for i in 1:n
        f = i == 1 ? n : i - 1
        shift = i == 1 ? road_length : 0.0
        for (k, lead) in enumerate(events[i])
            j = findfirst(e -> e.t > lead.t, events[f])
            j === nothing && continue
            follow = events[f][j]
            k < length(events[i]) && follow.t >= events[i][k+1].t && continue
            push!(samples, (follow.x - shift - lead.x) / (follow.t - lead.t))
        end
    end
    return samples
end

"""`(n, mean, std, min, max)` of the samples, or `nothing` if fewer than two."""
function summarize(samples)
    n = length(samples)
    n >= 2 || return nothing
    m = sum(samples) / n
    return (n = n, mean = m, std = sqrt(sum(s -> (s - m)^2, samples) / (n - 1)),
            min = minimum(samples), max = maximum(samples))
end

# ---- Method 2: rotation of the car-density pattern (no threshold, no pairing) ----

"""
For the density Fourier mode `Z_m(t) = mean_j exp(i 2pi m x_j(t) / L)`,
a pattern moving rigidly at speed `c` has phase rate `2pi m c / L`.

The mode with the largest mean amplitude among `modes` is used and its phase
is fitted by least squares. `fit_rms` is the RMS phase misfit in radians.
Returns `nothing` if there is no density wave (amplitude below
`min_amplitude`). `modes` must stay below the number of cars.
"""
function fourier_wave_speed(result, road_length::Real, t0::Real, t1::Real;
                            modes = 1:6, min_amplitude::Real = 0.01)
    check_window(result, t0, t1)
    n_cars = size(result.positions, 1)
    all(m -> 1 <= m < n_cars, modes) ||
        throw(ArgumentError("modes must be between 1 and n_cars - 1"))
    cols = findall(t -> t0 - 1e-9 <= t <= t1 + 1e-9, result.times)
    length(cols) >= 3 || throw(ArgumentError("need at least three frames"))
    z(m, k) = sum(cis(2pi * m * result.positions[i, k] / road_length)
                  for i in 1:n_cars) / n_cars
    amplitude(m) = sum(k -> abs(z(m, k)), cols) / length(cols)
    mode = argmax(amplitude, modes)
    amp = amplitude(mode)
    amp >= min_amplitude || return nothing

    series = [z(mode, k) for k in cols]
    phase = zeros(length(cols))
    for k in 2:length(cols)
        step = angle(series[k] * conj(series[k-1]))
        abs(step) < pi / 2 ||
            throw(ArgumentError("frames are too far apart to follow the phase"))
        phase[k] = phase[k-1] + step
    end
    t = result.times[cols]
    tm, pm = sum(t) / length(t), sum(phase) / length(phase)
    slope = sum((t .- tm) .* (phase .- pm)) / sum(abs2, t .- tm)
    misfit = phase .- pm .- slope .* (t .- tm)
    return (speed = slope * road_length / (2pi * mode), mode = mode,
            amplitude = amp, fit_rms = sqrt(sum(abs2, misfit) / length(misfit)))
end

end # module
