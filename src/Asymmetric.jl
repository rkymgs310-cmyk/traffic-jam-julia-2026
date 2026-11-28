"""
A one-parameter asymmetric optimal-velocity function (Richards curve):

    V(h) = vmax * (F(h) - F(0)),   F(h) = (1 + exp(-(h - hc)/b))^(-1/nu)

`nu = 1` with `b = w/2` is exactly the tanh function of `TrafficJamSimulation`.
For `nu != 1` the curve is no longer point-symmetric about its inflection.
V(0) = 0 and V increases monotonically for every `nu > 0`.
"""
module Asymmetric

export RichardsOV, richards, richards_slope, inflection_headway

Base.@kwdef struct RichardsOV
    max_speed::Float64 = 16.7
    centre::Float64 = 10.0
    scale::Float64 = 1.75
    nu::Float64 = 1.0
    function RichardsOV(max_speed, centre, scale, nu)
        (max_speed > 0 && centre > 0 && scale > 0 && nu > 0) ||
            throw(ArgumentError("all Richards parameters must be positive"))
        return new(max_speed, centre, scale, nu)
    end
end

base(h, r) = (1 + exp(-(h - r.centre) / r.scale))^(-1 / r.nu)

function richards(h::Real, r::RichardsOV)
    h >= 0 || throw(ArgumentError("headway cannot be negative"))
    return r.max_speed * (base(h, r) - base(0.0, r))
end

"""dV/dh."""
function richards_slope(h::Real, r::RichardsOV)
    e = exp(-(h - r.centre) / r.scale)
    return r.max_speed * e / (r.nu * r.scale) * (1 + e)^(-1 / r.nu - 1)
end

"""Headway with the steepest V (where V'' = 0): hc - b log(nu)."""
inflection_headway(r::RichardsOV) = r.centre - r.scale * log(r.nu)

end # module
