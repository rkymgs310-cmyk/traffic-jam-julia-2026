"""
Continuum versions of the optimal-velocity model in the car-number
(Lagrangian) coordinate n.

The car-following model is exactly
    h_t = D v,     v_t = a (V(h) - v),     D = exp(d/dn) - 1,
where D takes "value at the car ahead minus own value". A continuum model
replaces D by a differential operator. Here, from z/(exp(z) - 1) =
1 - z/2 + z^2/12 - ...,

    :pade1   D(z) = z / (1 - z/2)
    :pade2   D(z) = z / (1 - z/2 + z^2/12)
    :taylor2 D(z) = z + z^2/2
    :lattice D(z) = exp(z) - 1   (the car-following model itself)

Short waves: `:pade1` damps them. `:pade2` has a weak short-wave instability
when V' > a/2 (growth about (72 V'/k^2)(2V'/a - 1), vanishing as k grows).
`:taylor2` keeps a finite growth rate for arbitrarily short waves.

All are solved with the same Fourier method on a periodic grid in n.
"""
module Continuum

export symbol, fft!, ifft!, growth_rate_continuum, tail_rates_continuum,
       pade1_front, pade2_other_roots, simulate_continuum

const MODELS = (:lattice, :pade1, :pade2, :taylor2)

"""D(z) for complex or real `z`."""
function symbol(model::Symbol, z)
    model == :lattice && return exp(z) - 1
    model == :pade1 && return z / (1 - z / 2)
    model == :pade2 && return z / (1 - z / 2 + z^2 / 12)
    model == :taylor2 && return z + z^2 / 2
    throw(ArgumentError("unknown model $model, expected one of $MODELS"))
end

"""In-place radix-2 FFT; the length must be a power of two."""
function fft!(x::Vector{ComplexF64}; inverse::Bool=false)
    n = length(x)
    ispow2(n) || throw(ArgumentError("length must be a power of two"))
    j = 1
    for i in 1:(n-1)
        i < j && ((x[i], x[j]) = (x[j], x[i]))
        m = n >> 1
        while m >= 1 && j > m
            j -= m
            m >>= 1
        end
        j += m
    end
    len = 2
    while len <= n
        butterfly_pass!(x, len, inverse ? 1.0 : -1.0)
        len <<= 1
    end
    return x
end

# separate function: keeps `len` fixed inside, so everything is type-stable
function butterfly_pass!(x, len, direction)
    half = len >> 1
    step = cispi(direction * 2 / len)
    for start in 1:len:length(x)
        w = complex(1.0, 0.0)
        for k in 0:(half-1)
            # restart the recurrence regularly so that round-off cannot build up
            k % 32 == 0 && (w = cispi(direction * 2 * k / len))
            u = x[start+k]
            t = w * x[start+k+half]
            x[start+k] = u + t
            x[start+k+half] = u - t
            w *= step
        end
    end
    return x
end

function ifft!(x::Vector{ComplexF64})
    fft!(x; inverse=true)
    x ./= length(x)
    return x
end

"""Signed wave numbers [rad per car] of a grid with `m` points, spacing `dn`."""
wavenumbers(m, dn) = [2pi * (j <= m ÷ 2 ? j : j - m) / (m * dn) for j in 0:(m-1)]

"""Largest real part of lambda for a mode exp(i k n + lambda t) on slope dV."""
function growth_rate_continuum(model::Symbol, k::Real, a::Real, dV::Real)
    root = sqrt(complex(a^2 + 4a * dV * symbol(model, im * k)))
    return max(real((-a + root) / 2), real((-a - root) / 2))
end

"""
Real tail decay rates on a plateau of slope `dV` for a front moving with `s`
cars/s: roots `mu` of  s^2 mu^2 + a s mu - a dV D(mu) = 0  other than 0,
searched in `range` (poles of D are skipped).
"""
function tail_rates_continuum(model::Symbol, a, s, dV; range=(-12.0, 12.0))
    f(m) = (s^2 * m^2 + a * s * m - a * dV * symbol(model, m)) / m
    grid = [x for x in Base.range(range[1], range[2]; length=48001) if abs(x) > 1e-3]
    roots = Float64[]
    for i in 1:(length(grid)-1)
        lo, hi = grid[i], grid[i+1]
        flo = f(lo)
        (flo * f(hi) < 0) || continue
        for _ in 1:80
            mid = (lo + hi) / 2
            (f(mid) > 0) == (flo > 0) ? (lo = mid) : (hi = mid)
        end
        abs(f((lo + hi) / 2)) < 1e-6 && push!(roots, (lo + hi) / 2)   # not a pole
    end
    minus = filter(<(0), roots)
    plus = filter(>(0), roots)
    return (minus = isempty(minus) ? NaN : maximum(minus),
            plus = isempty(plus) ? NaN : minimum(plus))
end

"""
For `:pade2` the tail equation divided by `mu` is the cubic
    (s^2 mu + a s)(1 - mu/2 + mu^2/12) - a dV = 0.
Given one real root `r`, returns the other two (possibly complex) roots.
"""
function pade2_other_roots(a, s, dV, r)
    c3 = s^2 / 12
    c2 = a * s / 12 - s^2 / 2
    c1 = s^2 - a * s / 2
    b = c2 + c3 * r                  # deflate by (mu - r)
    c = c1 + b * r
    disc = sqrt(complex(b^2 - 4 * c3 * c))
    return ((-b + disc) / (2 * c3), (-b - disc) / (2 * c3))
end

"""
Exact front of the `:pade1` model for the point-symmetric tanh function:
speed `s = a/2` [cars/s] and plateaus `hc -+ u` with
`(a/2) u = (vmax/2) tanh(u/w)`. Returns `nothing` if only u = 0 solves it
(that is, if a >= vmax/w, where uniform flow is stable).
"""
function pade1_front(a, vmax, hc, w)
    a < vmax / w || return nothing
    f(u) = vmax / 2 * tanh(u / w) - a / 2 * u
    lo, hi = 1e-9, vmax / a + 1
    for _ in 1:200
        mid = (lo + hi) / 2
        f(mid) > 0 ? (lo = mid) : (hi = mid)
    end
    u = (lo + hi) / 2
    return (speed = a / 2, h_jam = hc - u, h_free = hc + u)
end

"""
RK4 in time, Fourier in n. `h0` and `v0` are samples with spacing `dn`.
`V` is the optimal velocity function. Returns `(h, v)` at `t_end`, calling
`observe(t, h, v)` every `every` steps.
"""
function simulate_continuum(observe, model::Symbol, V, a, h0, v0; dn, dt, t_end,
                            every::Int=typemax(Int))
    m = length(h0)
    length(v0) == m && ispow2(m) ||
        throw(ArgumentError("need equally long samples, length a power of two"))
    ks = wavenumbers(m, dn)
    D = ComplexF64[symbol(model, im * k) for k in ks]
    # the unpaired highest mode must give a real result
    D[m÷2+1] = real(D[m÷2+1])
    buffer = Vector{ComplexF64}(undef, m)
    function rhs!(dh, dv, h, v)
        buffer .= v
        fft!(buffer)
        buffer .*= D
        ifft!(buffer)
        @inbounds for i in 1:m
            dh[i] = real(buffer[i])
            dv[i] = a * (V(h[i]) - v[i])
        end
    end
    h, v = Vector{Float64}(h0), Vector{Float64}(v0)
    k = [similar(h) for _ in 1:8]
    hs, vs = similar(h), similar(v)
    steps = round(Int, t_end / dt)
    for step in 1:steps
        rhs!(k[1], k[2], h, v)
        @. hs = h + dt / 2 * k[1]; @. vs = v + dt / 2 * k[2]
        rhs!(k[3], k[4], hs, vs)
        @. hs = h + dt / 2 * k[3]; @. vs = v + dt / 2 * k[4]
        rhs!(k[5], k[6], hs, vs)
        @. hs = h + dt * k[5]; @. vs = v + dt * k[6]
        rhs!(k[7], k[8], hs, vs)
        @. h += dt / 6 * (k[1] + 2k[3] + 2k[5] + k[7])
        @. v += dt / 6 * (k[2] + 2k[4] + 2k[6] + k[8])
        (all(isfinite, h) && minimum(h) > 0) || error("solution broke down at t=$(step*dt)")
        step % every == 0 && observe(step * dt, h, v)
    end
    return (h = h, v = v)
end

end # module
