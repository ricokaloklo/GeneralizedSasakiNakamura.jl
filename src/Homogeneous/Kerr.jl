module Kerr

export Delta, r_plus, r_minus, omega_horizon

function Delta(a, r)
    r^2 - 2*r + a^2
end

horizon_half_gap(a) = sqrt((1 - a) * (1 + a))

r_plus(a) = 1 + horizon_half_gap(a)
r_minus(a) = 1 - horizon_half_gap(a)

function omega_horizon(a)
    rp = r_plus(a)
    return a/(2*1*rp)
end

end
