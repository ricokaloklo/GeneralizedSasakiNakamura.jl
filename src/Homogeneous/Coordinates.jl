module Coordinates
using ..Kerr: horizon_half_gap

export rstar_from_r, r_from_rstar

_is_exact_extremal_spin(a) = isreal(a) && isone(abs(real(a)))

function _tortoise_horizons(a)
    abs(a) <= 1 || throw(ArgumentError("a must be in the range [-1, 1]"))
    kappa = horizon_half_gap(a)
    return (1 + kappa, 1 - kappa, 2 * kappa)
end

function _rstar_from_horizon_distance(h::Real, rp::Real, rm::Real, gap::Real)
    h < 0 && throw(DomainError(h, "r-r_+ must be nonnegative"))
    iszero(h) && return oftype(h, -Inf)
    isinf(h) && return h

    logh = log(h)
    loghalf = logh - log(oftype(h, 2))
    iszero(gap) && return rp + h + 2 * (loghalf - inv(h))
    iszero(rm) && return rp + h + 2 * loghalf

    # Combine the horizon logarithms using r_+ - r_- = gap. For small
    # gap/h, divide log1p(gap/h) by gap/h before dividing by h.
    q = gap / h
    if q <= 1
        log1p_over_q = iszero(q) ? one(q) : log1p(q) / q
        return rp + h + 2 * loghalf - 2 * rm * (log1p_over_q / h)
    end
    logratio = isfinite(q) ? log1p(q) : log(h + gap) - logh
    return rp + h + 2 * loghalf - 2 * (rm / gap) * logratio
end

# Retain the two principal logarithms on a complex radial path.
function _rstar_from_horizon_distance(h, rp, rm, gap)
    iszero(gap) && return rp + h + 2 * (log(h) - inv(h)) - log(oftype(h, 4))
    return rp + h + (2 * rp / gap) * log(h / 2) - (2 * rm / gap) * log((h + gap) / 2)
end

function rstar_from_rp(a, h)
    spin, distance = promote(float(a), float(h))
    return _rstar_from_horizon_distance(distance, _tortoise_horizons(spin)...)
end

@doc raw"""
    rstar_from_r(a, r)

Convert a Boyer-Lindquist coordinate `r` to the corresponding tortoise coordinate `rstar`.
With $M = 1$ and $r_\pm = 1 \pm \sqrt{1 - a^2}$,
```math
r_* = r + \frac{2r_+}{r_+-r_-}\ln\frac{r-r_+}{2} - \frac{2r_-}{r_+-r_-}\ln\frac{r-r_-}{2}
```
for $|a| < 1$, and $r_* = r + 2\ln(r-1) - 2/(r-1) - \ln 4$ for $|a| = 1$.
It requires $|a| \le 1$ and $r \ge r_+$; at $r = r_+$ it returns `-Inf`.
"""
function rstar_from_r(a, r)
    spin, radius = promote(float(a), float(real(r)))
    rp, rm, gap = _tortoise_horizons(spin)
    h = (r isa Real ? radius : r) - rp
    return _rstar_from_horizon_distance(h, rp, rm, gap)
end

"""
    horizon_distance_from_rstar(a, rstar)

The distance h = r - r_+ from the outer horizon at the tortoise coordinate
`rstar` for |a| <= 1. Newton's method works in log(h) so h can be resolved
even when adding it to r_+ would round it away.
"""
function horizon_distance_from_rstar(a, rstar)
    spin, rs = promote(float(a), float(rstar))
    return _horizon_distance_from_rstar(spin, rs, _tortoise_horizons(spin)...)
end

function _horizon_distance_from_rstar(a, rs, rp, rm, gap)
    rs == -Inf && return zero(rs)
    rs == Inf && return rs
    two = oftype(rs, 2)
    logtwo = log(two)
    u = if rs > 0
        h = rs - two * (log(max(rs, two)) - logtwo) - rp
        h == rs && return h
        log(max(h, inv(two)))
    else
        # For h << gap, r* is affine in log(h/gap). Use the extremal
        # asymptotic seed for the other regime, including gap == 0.
        v = iszero(gap) ? zero(rs) :
            (rs - rp - two * (log(gap) - logtwo)) * (gap / (two * rp))
        v < -1 ? log(gap) + v : log(-two / min(rs, -one(rs)))
    end
    previous = oftype(rs, Inf)
    tolerance = eps(typeof(rs))
    for _ in 1:200
        h = exp(u)
        iszero(h) && return h
        r = rp + h
        residual = _rstar_from_horizon_distance(h, rp, rm, gap) - rs
        # Factor the inverse derivative to avoid forming r^2 at large r.
        step = (residual / r) * ((h + gap) / r) / (1 + (a / r)^2)
        next_u = u - clamp(step, oftype(rs, -10), oftype(rs, 10))
        next_u == u && break
        u = next_u
        (abs(step) <= 2 * tolerance ||
            (abs(step) >= previous && abs(step) <= 1000 * tolerance)) && break
        previous = abs(step)
    end
    return exp(u)
end

@doc raw"""
    r_from_rstar(a, rstar)

Convert a tortoise coordinate `rstar` to the corresponding Boyer-Lindquist coordinate `r` = r_+ + h, with h from
[`horizon_distance_from_rstar`](@ref) (Newton's method on log h, exact extremal spin included).

At `rstar = -Inf` the result is the outer horizon `r_+`, and at
`rstar = Inf` it is `Inf`.
"""
function r_from_rstar(a, rstar)
    spin, rs = promote(float(a), float(rstar))
    rp, rm, gap = _tortoise_horizons(spin)
    return rp + _horizon_distance_from_rstar(spin, rs, rp, rm, gap)
end

end
