module TrafficJamSimulation

export OVMParams, optimal_velocity, headways, simulate_ovm

"""
Parameters of a simplified optimal-velocity car-following model.

Distances are meters, time is seconds, and speed is meters per second.
These parameters are illustrative, NOT fitted to the Sugiyama et al. (2008) experiment.
"""
Base.@kwdef struct OVMParams
    road_length::Float64 = 230.0
    n_cars::Int = 22
    response_rate::Float64 = 3.0
    max_speed::Float64 = 16.7
    critical_gap::Float64 = 10.0
    transition_width::Float64 = 3.5
    # constant added to V(h); 0 keeps V(0) = 0. Used for fitted OV functions.
    velocity_offset::Float64 = 0.0
end

function validate(p::OVMParams)
    p.road_length > 0 || throw(ArgumentError("road_length must be positive"))
    p.n_cars >= 2 || throw(ArgumentError("n_cars must be at least 2"))
    p.response_rate > 0 || throw(ArgumentError("response_rate must be positive"))
    p.max_speed > 0 || throw(ArgumentError("max_speed must be positive"))
    p.critical_gap > 0 || throw(ArgumentError("critical_gap must be positive"))
    p.transition_width > 0 || throw(ArgumentError("transition_width must be positive"))
    isfinite(p.velocity_offset) || throw(ArgumentError("velocity_offset must be finite"))
    return nothing
end

"""
Desired speed V(h) for a positive headway h.

The continuous hyperbolic-tangent form is inspired by the optimal-velocity
model of Bando et al. (1995). Its numerical parameters are illustrative.
"""
function optimal_velocity(h::Real, p::OVMParams)
    h >= 0 || throw(ArgumentError("headway cannot be negative"))
    p.transition_width > 0 || throw(ArgumentError("transition_width must be positive"))
    return p.max_speed / 2 *
           (tanh((h - p.critical_gap) / p.transition_width) +
            tanh(p.critical_gap / p.transition_width)) + p.velocity_offset
end

"""
Periodic headways for cars sorted by unwrapped longitudinal position.

The final car sees the first car one road length ahead.
"""
function headways(x::AbstractVector{<:Real}, p::OVMParams)
    length(x) == p.n_cars || throw(DimensionMismatch("wrong number of cars"))
    h = Vector{Float64}(undef, p.n_cars)
    for i in 1:(p.n_cars - 1)
        h[i] = Float64(x[i + 1] - x[i])
    end
    h[end] = Float64(x[1] + p.road_length - x[end])
    return h
end

"""
Simulate dx_i/dt=v_i and dv_i/dt=a*(V(h_i)-v_i) on a ring.

An initial displacement seeds a small perturbation; perfectly uniform
traffic remains perfectly uniform in this deterministic model.
Alternatively, `initial_state = (positions = ..., speeds = ...)` gives any
starting state with unwrapped, ordered positions; `perturbation` is then ignored.

Euler steps use the entire previous state. Cars are assumed point-like;
crossing is rejected instead of silently changing the car order.
"""
function simulate_ovm(
    p::OVMParams = OVMParams();
    dt::Float64 = 0.02,
    t_final::Float64 = 60.0,
    perturbation::Float64 = 0.20,
    record_every::Int = 50,
    initial_state = nothing,
)
    validate(p)
    dt > 0 || throw(ArgumentError("dt must be positive"))
    t_final > 0 || throw(ArgumentError("t_final must be positive"))
    record_every >= 1 || throw(ArgumentError("record_every must be >= 1"))
    n_steps = round(Int, t_final / dt)
    isapprox(n_steps * dt, t_final; atol=1e-9, rtol=0) ||
        throw(ArgumentError("t_final must be a multiple of dt"))

    if initial_state === nothing
        spacing = p.road_length / p.n_cars
        abs(perturbation) < spacing / 2 ||
            throw(ArgumentError("initial displacement must be smaller than half the spacing"))
        x = [(i - 1) * spacing for i in 1:p.n_cars]
        x[1] += perturbation
        v = fill(optimal_velocity(spacing, p), p.n_cars)
    else
        # copies, so that the caller's vectors are never modified
        x = Vector{Float64}(collect(initial_state.positions))
        v = Vector{Float64}(collect(initial_state.speeds))
        length(x) == length(v) == p.n_cars ||
            throw(DimensionMismatch("initial_state needs one position and speed per car"))
        (all(isfinite, x) && all(isfinite, v) && all(>=(0), v)) ||
            throw(ArgumentError("initial positions and speeds must be finite, speeds >= 0"))
        minimum(headways(x, p)) > 0 ||
            throw(ArgumentError("initial positions must keep the car order on the ring"))
    end

    frames = collect(0:record_every:n_steps)
    frames[end] == n_steps || push!(frames, n_steps)
    n_frames = length(frames)
    positions = Matrix{Float64}(undef, p.n_cars, n_frames)
    speeds = Matrix{Float64}(undef, p.n_cars, n_frames)
    gaps = Matrix{Float64}(undef, p.n_cars, n_frames)
    positions[:, 1] = x
    speeds[:, 1] = v
    gaps[:, 1] = headways(x, p)

    next_x = similar(x)
    next_v = similar(v)
    frame_col = 1
    for step in 1:n_steps
        h = headways(x, p)
        minimum(h) > 0 || throw(ErrorException("car ordering lost"))
        for i in 1:p.n_cars
            next_x[i] = x[i] + dt * v[i]
            next_v[i] = v[i] + dt * p.response_rate * (optimal_velocity(h[i], p) - v[i])
        end
        x, next_x = next_x, x
        v, next_v = next_v, v

        if frame_col < n_frames && step == frames[frame_col + 1]
            h = headways(x, p)
            minimum(h) > 0 || throw(ErrorException("cars crossed: choose safer parameters"))
            frame_col += 1
            positions[:, frame_col] = x
            speeds[:, frame_col] = v
            gaps[:, frame_col] = h
        end
    end
    return (times = Float64.(frames) .* dt,
            positions = positions, speeds = speeds, headways = gaps)
end

end # module
