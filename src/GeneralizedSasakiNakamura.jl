module GeneralizedSasakiNakamura

include("Errors.jl")
using .Errors: absorbable

include("Homogeneous/Kerr.jl")
include("Homogeneous/Coordinates.jl")
include("Homogeneous/AsymptoticExpansionCoefficients.jl")
include("Homogeneous/InitialConditions.jl")
include("Homogeneous/ConversionFactors.jl")
include("Homogeneous/Transformation.jl")
include("Homogeneous/Potentials.jl")
include("Homogeneous/Solutions.jl")
include("Homogeneous/ExtremalRadial.jl")
include("Homogeneous/ComplexFrequencies.jl")

using .Coordinates
export r_from_rstar, rstar_from_r # Useful to be exposed
using .Solutions

using SpinWeightedSpheroidalHarmonics
using OrdinaryDiffEq
import SciMLBase
using Logging, LoggingExtras
using KerrGeodesics
using PrecompileTools: @setup_workload, @compile_workload

export GSN_radial, Teukolsky_radial # Homogeneous solutions
export GSN_pointparticle_mode, Teukolsky_pointparticle_mode, Teukolsky_pointparticle_flux # Inhomogeneous solutions
export BoundaryCondition, NormalizationConvention, Mode, GSNRadialFunction, TeukolskyRadialFunction, YRadialFunction
export Y_radial, Y_rstar
export ISEM

# Default values
_DEFAULT_rsin = -50
_DEFAULT_rsout = 1000
_DEFAULT_horizon_expansion_order = 3
_DEFAULT_infinity_expansion_order = 6

_DEFAULT_horizon_expansion_order_for_cplx_freq = 25
_DEFAULT_infinity_expansion_order_for_cplx_freq = 25

# Horizon series order grows like 10 log10(1/(1 - |a|)) for near-extremal spins (50 at |a| >= 1).
# Returns (scale, order); the scale also pushes rsin inwards in the legacy ODE route.
function _adaptive_horizon_expansion_order(a, order::Int)
    spin = abs(float(real(a)))
    spin >= 1 && return (1.0, max(order, 50))
    scale = log10(inv(max(1 - spin, eps(Float64))))
    return scale, max(order, _DEFAULT_horizon_expansion_order, ceil(Int, 10 * max(scale, 0) - 1e-12))
end

# Outer boundary for the numerical integration: placed where omega * rstar reaches
# _INFINITY_BOUNDARY_PHASE, i.e. rsout = max(rsout_default, phase / |omega|), so the
# large-r asymptotic series is always evaluated well inside its region of validity
# (with omega * rsout below the series order the asymptotic series diverges).
# The returned order is a CAP: fansatz/dfansatz_dr truncate the series at its
# smallest term (optimal truncation of an asymptotic series), so a generous cap is
# harmless and the actual number of terms is chosen by the series itself.
const _INFINITY_BOUNDARY_PHASE = 30.0
const _MAX_infinity_expansion_order = 40
function _adaptive_infinity_expansion_order(omega, order::Int)
    freq = abs(omega)
    freq == 0 && return order
    # GSN_radial uses rsout = max(10 * scale * rsout, rsout) with the default rsout
    scale = _INFINITY_BOUNDARY_PHASE / (freq * 10 * _DEFAULT_rsout)
    return max(scale, 0.0), max(order, _DEFAULT_infinity_expansion_order, _MAX_infinity_expansion_order)
end

# IN for purely-ingoing at the horizon and UP for purely-outgoing at infinity
# OUT for purely-outgoing at the horizon and DOWN for purely-ingoing at infinity
@enum BoundaryCondition begin
    IN = 1
    UP = 2
    OUT = 3
    DOWN = 4
end
export IN, UP, OUT, DOWN # Use these to specify the BC

# Normalization convention, UNIT_GSN_TRANS means that the transmission amplitude for GSN functions is normalized to 1, vice versa
@enum NormalizationConvention begin
    UNIT_GSN_TRANS = 1
    UNIT_TEUKOLSKY_TRANS = 2
end
export UNIT_GSN_TRANS, UNIT_TEUKOLSKY_TRANS

struct Mode
    s::Int # spin weight
    l::Int # harmonic index
    m::Int # azimuthal index
    a # Kerr spin parameter
    omega::Union{Real, Complex} # frequency
    lambda # SWSH eigenvalue
end

# Implement pretty-printing for Mode type
# REPL
function Base.show(io::IO, ::MIME"text/plain", mode::Mode)
    print(io, "Mode(s = $(mode.s), l = $(mode.l), m = $(mode.m), a = $(mode.a), omega = $(mode.omega), lambda = $(mode.lambda))")
end

struct GSNRadialFunction{F}
    mode::Mode # Information about the mode
    boundary_condition::BoundaryCondition # The boundary condition that this radial function statisfies
    rsin # The numerical inner boundary where the GSN equation is numerically evolved
    rsout # The numerical outer boundary where the GSN equation is numerically evolved
    rsmp # The matching point in tortoise coordinate if used
    horizon_expansion_order::Union{Int, Missing} # The order of the asymptotic expansion at the horizon
    infinity_expansion_order::Union{Int, Missing} # The order of the asymptotic expansion at infinity
    transmission_amplitude # In GSN formalism
    incidence_amplitude # In GSN formalism
    reflection_amplitude # In GSN formalism
    numerical_GSN_solution # Store the numerical solution to the GSN equation in [rsin, rsout]
    numerical_Riccati_solution # Store the numerical solution to the GSN equation in the Riccati form if applicable
    GSN_solution::F # Store the *full* GSN solution where asymptotic solutions are smoothly attached
    normalization_convention::NormalizationConvention # The normalization convention used for the *stored* GSN solution
    method # The method used to solve the GSN equation
end

# Implement pretty-printing for GSNRadialFunction
# Mostly to suppress the printing of the numerical solution
function Base.show(io::IO, ::MIME"text/plain", gsn_func::GSNRadialFunction)
    println(io, "GSNRadialFunction(")
    print(io, "    mode = "); show(io, "text/plain", gsn_func.mode); println(io, ",")
    println(io, "    boundary_condition = $(gsn_func.boundary_condition),")
    println(io, "    rsin = $(gsn_func.rsin),")
    println(io, "    rsout = $(gsn_func.rsout),")
    println(io, "    rsmp = $(gsn_func.rsmp),")
    println(io, "    horizon_expansion_order = $(gsn_func.horizon_expansion_order),")
    println(io, "    infinity_expansion_order = $(gsn_func.infinity_expansion_order),")
    println(io, "    transmission_amplitude = $(gsn_func.transmission_amplitude),")
    println(io, "    incidence_amplitude = $(gsn_func.incidence_amplitude),")
    println(io, "    reflection_amplitude = $(gsn_func.reflection_amplitude),")
    println(io, "    normalization_convention = $(gsn_func.normalization_convention),")
    println(io, "    method = $(gsn_func.method)")
    print(io, ")")
end

function Base.show(io::IO, gsn_func::GSNRadialFunction)
    print(io, "GSNRadialFunction(mode = Mode(s = $(gsn_func.mode.s), l = $(gsn_func.mode.l), m = $(gsn_func.mode.m), a = $(gsn_func.mode.a), omega = $(gsn_func.mode.omega), lambda = $(gsn_func.mode.lambda)), boundary_condition = $(gsn_func.boundary_condition))")
end

function Base.show(io::IO, ::MIME"text/plain", gsn_funcs::Tuple{GSNRadialFunction, GSNRadialFunction})
    println(io, "(")
    show(io, "text/plain", gsn_funcs[1]); println(io, ",")
    show(io, "text/plain", gsn_funcs[2])
    print(io, ")")
end

struct TeukolskyRadialFunction{P,G,T}
    mode::Mode # Information about the mode
    boundary_condition::BoundaryCondition # The boundary condition that this radial function statisfies
    transmission_amplitude # In Teukolsky formalism
    incidence_amplitude # In Teukolsky formalism
    reflection_amplitude # In Teukolsky formalism
    P_solution::P # Store the full P solution if available
    GSN_solution::G # Store the full GSN solution if available
    Teukolsky_solution::T # Store the full Teukolsky solution
    normalization_convention::NormalizationConvention # The normalization convention used for the *stored* Teukolsky solution
end

# Implement pretty-printing for TeukolskyRadialFunction
# Mostly to suppress the printing of the numerical solution
function Base.show(io::IO, ::MIME"text/plain", teuk_func::TeukolskyRadialFunction)
    println(io, "TeukolskyRadialFunction(")
    print(io, "    mode = "); show(io, "text/plain", teuk_func.mode); println(io, ",")
    println(io, "    boundary_condition = $(teuk_func.boundary_condition),")
    println(io, "    transmission_amplitude = $(teuk_func.transmission_amplitude),")
    println(io, "    incidence_amplitude = $(teuk_func.incidence_amplitude),")
    println(io, "    reflection_amplitude = $(teuk_func.reflection_amplitude),")
    println(io, "    normalization_convention = $(teuk_func.normalization_convention)")
    print(io, ")")
end

function Base.show(io::IO, teuk_func::TeukolskyRadialFunction)
    print(io, "TeukolskyRadialFunction(mode = Mode(s = $(teuk_func.mode.s), l = $(teuk_func.mode.l), m = $(teuk_func.mode.m), a = $(teuk_func.mode.a), omega = $(teuk_func.mode.omega), lambda = $(teuk_func.mode.lambda)), boundary_condition = $(teuk_func.boundary_condition))")
end

function Base.show(io::IO, ::MIME"text/plain", teuk_funcs::Tuple{TeukolskyRadialFunction, TeukolskyRadialFunction})
    println(io, "(")
    show(io, "text/plain", teuk_funcs[1]); println(io, ",")
    show(io, "text/plain", teuk_funcs[2])
    print(io, ")")
end

include("ISEM/ISEM.jl")

const YRadialFunction = ISEM.YRadialFunction
const Y_radial = ISEM.Y_radial
const Y_rstar = ISEM.Y_rstar

_is_auto_method(method) = method == "auto"
_is_isem_method(method) = method == "ISEM"
_use_isem_method(method) = method == "auto" || _is_isem_method(method)
_is_static_frequency(omega) = iszero(omega)
# The superradiant threshold omega = m Omega_H with the window of ISEM's own test (2 r_+ omega against a m to 8 ulp of the
# larger), so that every method treats the same frequencies as threshold frequencies.
_is_horizon_superradiance_frequency(a, m, omega) = isreal(omega) && !iszero(omega) && abs(a) <= 1 &&
    ISEM.LocalSolutionAtZero.is_horizon_threshold((; a, m, omega=real(omega), kappa=sqrt((1 - a) * (1 + a))))

# Numerical boundaries for the exact-extremal solver. For real omega the inner start is where the
# asymptotic horizon expansion is used inside its region of use, h = r - 1 =
# min(0.15, |2 omega - m a| / max(32, |P_0|)) (ExtremalRadial.extremal_horizon_start); the former
# 0.05 |2 omega - m a|^0.7 with a fixed 49 terms left the state off by 1e-8 at |2 omega - m a| = 0.6 and by
# O(1) below 0.2. Small detuning starts at a very negative r*.
function _extremal_default_bounds(s, l, m, a, omega)
    if isreal(omega)
        lambda = _swsh_eigenvalue(s, l, m, a * omega)
        h = ExtremalRadial.extremal_horizon_start(s, m, a, omega, lambda)
        rsin = h > 0 ? Coordinates.rstar_from_r(a, 1 + h) : -400.0
        # bounds in the working type (BigFloat inputs stay in BigFloat)
        R = typeof(float(real(omega)))
        return (R(rsin), R(160))
    end
    damping = abs(imag(omega))
    damping == 0 && return (-80.0, 160.0)
    extent = clamp(12 / float(damping), 24.0, 80.0)
    return (-extent, extent)
end

function _warn_solve_failure(method, retcode)
    alternatives = method == "Riccati" ?
        "method=\"linear\" or method=\"ISEM\"" :
        "method=\"Riccati\" or method=\"ISEM\""
    @warn "The GSN solve using method=\"$(method)\" failed with retcode=$(retcode). Consider using $(alternatives) instead."
end

function _warn_complex_solve_failures(method, solutions)
    for solution in solutions
        if !SciMLBase.successful_retcode(solution)
            _warn_solve_failure(method, solution.retcode)
        end
    end
end

# The spheroidal eigenvalue from SpinWeightedSpheroidalHarmonics, in the precision of c.
_swsh_eigenvalue(s::Int, l::Int, m::Int, c) = spin_weighted_spheroidal_eigenvalue(s, l, m, c)

# Whether the mode parameters are binary64 (Float64 routes) or wider (arbitrary-precision ISEM).
_binary64_inputs(a, omega) =
    ISEM.Parameters._binary64_compatible(a) && ISEM.Parameters._binary64_compatible(omega)

# A `data_type` wider than binary64 (e.g. Complex{BigFloat}) with the ISEM methods promotes the
# mode parameters to its real type, so that the arbitrary-precision ISEM route is taken; a Float64
# value is then used exactly (0.4 is the binary double; pass BigFloat("0.4") for 4/10).
_is_binary64_data_type(::Type{T}) where {T} =
    real(T) <: Union{Float16,Float32,Float64,Integer,Rational}
function _promote_isem_inputs(data_type, method, a, omega)
    (_use_isem_method(method) && !_is_binary64_data_type(data_type)) || return a, omega
    R = real(data_type)
    return R(a), omega isa Complex ? Complex{R}(omega) : R(omega)
end

# ISEM takes the matching point xm in the compact coordinate, strictly inside (0, 1).
function _check_radial_options(method, xm)
    if (_is_auto_method(method) || _is_isem_method(method)) && xm !== nothing
        xm isa Real && 0 < xm < 1 || throw(ArgumentError(
            "ISEM uses xm in (0,1)."))
    end
    return nothing
end

const _LEGACY_FALLBACK_OMEGA_WARN = 1e-8

# Called when method="auto" falls back from ISEM to the ODE routes: below |omega| = 1e-8
# the inward integration loses the UP solution, so the result should not be trusted.
function _warn_low_frequency_fallback(omega)
    abs(omega) >= _LEGACY_FALLBACK_OMEGA_WARN && return nothing
    @debug "ISEM failed at |omega| = $(abs(omega)) < $(_LEGACY_FALLBACK_OMEGA_WARN); falling back to the legacy ODE routes, which are unreliable at such low frequency (the inward integration loses the UP solution). Treat this mode's result with suspicion." maxlog=10
    return nothing
end

function _combine_isem_down(Rin, Rup)
    Binc = Rin.incidence_amplitude
    Bref = Rin.reflection_amplitude
    Cinc = Rup.incidence_amplitude
    Cref = Rup.reflection_amplitude

    function teuk_func(coord)
        Rin_vals = Rin.Teukolsky_solution(coord)
        Rup_vals = Rup.Teukolsky_solution(coord)
        R = Binc^-1 * (Rin_vals[1] - Bref * Rup_vals[1])
        dR = Binc^-1 * (Rin_vals[2] - Bref * Rup_vals[2])
        d2R = Binc^-1 * (Rin_vals[3] - Bref * Rup_vals[3])
        err = max(Rin_vals[4], Rup_vals[4])
        return (R, dR, d2R, err)
    end

    return TeukolskyRadialFunction(
        Rin.mode, DOWN, one(Binc), Binc^-1 - Bref * Cref / Binc, -Bref * Cinc / Binc, missing, missing, teuk_func,
        UNIT_TEUKOLSKY_TRANS,
    )
end

function _combine_isem_out(Rin, Rup)
    Binc = Rin.incidence_amplitude
    Bref = Rin.reflection_amplitude
    Cinc = Rup.incidence_amplitude
    Cref = Rup.reflection_amplitude

    function teuk_func(coord)
        Rin_vals = Rin.Teukolsky_solution(coord)
        Rup_vals = Rup.Teukolsky_solution(coord)
        R = Cinc^-1 * (Rup_vals[1] - Cref * Rin_vals[1])
        dR = Cinc^-1 * (Rup_vals[2] - Cref * Rin_vals[2])
        d2R = Cinc^-1 * (Rup_vals[3] - Cref * Rin_vals[3])
        err = max(Rin_vals[4], Rup_vals[4])
        return (R, dR, d2R, err)
    end

    return TeukolskyRadialFunction(
        Rin.mode, OUT, one(Cinc), Cinc^-1 - Bref * Cref / Cinc, -Binc * Cref / Cinc, missing, missing, teuk_func,
        UNIT_TEUKOLSKY_TRANS,
    )
end

function _isem_branch(boundary_condition)
    boundary_condition == IN && return :IN
    boundary_condition == UP && return :UP
    error("method = \"ISEM\" constructs DOWN and OUT from IN and UP; this boundary condition is not supported here.")
end

function _isem_route(s, l, m, a, omega, boundary_condition; xm=nothing, N=nothing, tol=nothing, sfe=nothing, lfe=nothing)
    return ISEM.radial_route(
        s, l, m, a, omega, _isem_branch(boundary_condition); N=N, xm=xm, tol=tol,
        small_frequency_expansion=sfe === nothing ? :auto : sfe,
        large_frequency_expansion=lfe === nothing ? :auto : lfe,
    )
end

function _combine_gsn_down(Xin, Xup)
    Btrans = Xin.transmission_amplitude
    Binc = Xin.incidence_amplitude
    Bref = Xin.reflection_amplitude
    Ctrans = Xup.transmission_amplitude
    Cinc = Xup.incidence_amplitude
    Cref = Xup.reflection_amplitude

    function solution(rs)
        xin = Xin.GSN_solution(rs)
        xup = Xup.GSN_solution(rs)
        scale = inv(Binc)
        return (
            scale * (xin[1] - Bref / Ctrans * xup[1]), scale * (xin[2] - Bref / Ctrans * xup[2]), max(xin[3], xup[3]),
        )
    end

    return GSNRadialFunction(
        Xin.mode,
        DOWN,
        missing,
        missing,
        missing,
        max(Xin.horizon_expansion_order, Xup.horizon_expansion_order),
        max(Xin.infinity_expansion_order, Xup.infinity_expansion_order),
        one(Binc),
        Btrans / Binc - Bref * Cref / (Binc * Ctrans),
        -Bref * Cinc / (Binc * Ctrans),
        (fundamental_solutions = (Xin, Xup),),
        missing,
        solution,
        UNIT_GSN_TRANS,
        "ISEM",
    )
end

function _combine_gsn_out(Xin, Xup)
    Btrans = Xin.transmission_amplitude
    Binc = Xin.incidence_amplitude
    Bref = Xin.reflection_amplitude
    Ctrans = Xup.transmission_amplitude
    Cinc = Xup.incidence_amplitude
    Cref = Xup.reflection_amplitude

    function solution(rs)
        xin = Xin.GSN_solution(rs)
        xup = Xup.GSN_solution(rs)
        scale = inv(Cinc)
        return (
            scale * (xup[1] - Cref / Btrans * xin[1]), scale * (xup[2] - Cref / Btrans * xin[2]), max(xin[3], xup[3]),
        )
    end

    return GSNRadialFunction(
        Xin.mode,
        OUT,
        missing,
        missing,
        missing,
        max(Xin.horizon_expansion_order, Xup.horizon_expansion_order),
        max(Xin.infinity_expansion_order, Xup.infinity_expansion_order),
        one(Cinc),
        Ctrans / Cinc - Bref * Cref / (Btrans * Cinc),
        -Binc * Cref / (Btrans * Cinc),
        (fundamental_solutions = (Xin, Xup),),
        missing,
        solution,
        UNIT_GSN_TRANS,
        "ISEM",
    )
end

# Direct DOWN and OUT at real frequency: the target is marched from its own end (OUT from the horizon like IN, DOWN
# from infinity like UP) and expressed in the pair of the other end: one solve instead of IN and UP, and no
# cancellation between them. The route belongs to the IN (OUT) or UP (DOWN) side, so its incidence and reflection are
# the coefficients of (i_in, i_out) for OUT and of (h_out, h_in) for DOWN; OUT's incidence is the outgoing wave at
# infinity and DOWN's the ingoing wave at the horizon (the definitions of the IN + UP combination), hence the swap.
# Returns nothing where no direct route exists (small-frequency regime, the superradiant threshold, see also
# _direct_complex_gsn) or where its own amplitude error estimate exceeds the complex-path target.
function _direct_gsn_from_isem(s, l, m, a, omega, boundary_condition; xm, N, tol, sfe, lfe)
    !iszero(omega) && _binary64_inputs(a, omega) || return nothing
    isreal(omega) || return _direct_complex_gsn(s, l, m, a, omega, boundary_condition; xm, N, tol, sfe, lfe)
    # At the superradiant threshold the two horizon waves coincide: OUT and DOWN keep the IN + UP combination there.
    _is_horizon_superradiance_frequency(a, m, omega) && return nothing
    route = try
        ISEM.radial_route(s, l, m, a, real(omega), boundary_condition == OUT ? :OUT : :DOWN;
            N=N, xm=xm, tol=tol,
            small_frequency_expansion=sfe === nothing ? :auto : sfe,
            large_frequency_expansion=lfe === nothing ? :auto : lfe)
    catch err
        err isa ISEM.DirectBoundaryUnavailable || rethrow()
        return nothing
    end
    # Where one coefficient of the far pair is small next to the other (the reflection at high frequency), matching
    # leaves it wrong by about eps times the larger one; the IN + UP combination then takes the small IN and UP
    # reflections from the complex path (Matching, COMPLEX_PATH_LOSS_TARGET) and is the more accurate. Measured on
    # (s, l, m) = (-2, 2, +-2), a = 0 - 0.99: at omega = 0.3 and -0.7 both forms agree to 1e-12 and the route's own
    # estimate is below the target; at omega = 3 the direct reflection (|reflection| ~ 1e-14) was off by 100%.
    maximum(ISEM.Matching.amplitude_errors(route)) <= ISEM.Matching.COMPLEX_PATH_LOSS_TARGET || return nothing
    return _direct_from_side(ISEM.gsn_radial_function(route), boundary_condition)
end

# The GSN function of a direct OUT (DOWN) route of the IN (UP) side: the incidence and reflection of the far pair
# exchange places (see _direct_gsn_from_isem).
_direct_from_side(side, boundary_condition) = GSNRadialFunction(
    side.mode, boundary_condition, side.rsin, side.rsout, side.rsmp, side.horizon_expansion_order,
    side.infinity_expansion_order, side.transmission_amplitude, side.reflection_amplitude, side.incidence_amplitude,
    side.numerical_GSN_solution, side.numerical_Riccati_solution, side.GSN_solution, side.normalization_convention,
    side.method,
)

# Direct DOWN and OUT at complex frequency on the two-ray rational route (ISEM.ComplexRational): the target is
# propagated from its own end along its ray and matched to the pair of the other end, as at real frequency. Returns
# nothing where IN and UP would not take that route (the principal-MST axis, an explicit small- or large-frequency
# expansion), where the build fails, or where its own amplitude error estimate exceeds the complex-path target; the
# IN + UP combination (with the consensus retries and fallbacks of the IN and UP routes) is used there.
function _direct_complex_gsn(s, l, m, a, omega, boundary_condition; xm, N, tol, sfe, lfe)
    sfe in (nothing, false) && lfe in (nothing, false) || return nothing
    ISEM.ComplexFrequency._principal_small_frequency_expansion_axis(omega) && return nothing
    route = try
        ISEM.ComplexFrequency._complex_rational_route(s, l, m, a, omega, boundary_condition == OUT ? :OUT : :DOWN;
            N, xm, tol)
    catch err
        absorbable(err) || rethrow()
        return nothing
    end
    maximum(ISEM.ComplexFrequency.amplitude_errors(route)) <= ISEM.Matching.COMPLEX_PATH_LOSS_TARGET || return nothing
    return _direct_from_side(ISEM.gsn_radial_function(route), boundary_condition)
end

function _gsn_from_isem(s, l, m, a, omega, boundary_condition; xm=nothing, N=nothing, tol=nothing, sfe=nothing, lfe=nothing)
    if boundary_condition == DOWN || boundary_condition == OUT
        direct = _direct_gsn_from_isem(s, l, m, a, omega, boundary_condition;
            xm=xm, N=N, tol=tol, sfe=sfe, lfe=lfe)
        direct === nothing || return direct
        Xin = _gsn_from_isem(s, l, m, a, omega, IN;
            xm=xm, N=N, tol=tol, sfe=sfe, lfe=lfe)
        Xup = _gsn_from_isem(s, l, m, a, omega, UP;
            xm=xm, N=N, tol=tol, sfe=sfe, lfe=lfe)
        return boundary_condition == DOWN ?
            _combine_gsn_down(Xin, Xup) :
            _combine_gsn_out(Xin, Xup)
    end
    route = _isem_route(s, l, m, a, omega, boundary_condition; xm=xm, N=N, tol=tol, sfe=sfe, lfe=lfe)
    return ISEM.gsn_radial_function(route)
end

function _extremal_method_symbol(method)
    (_is_auto_method(method) || _is_isem_method(method)) &&
        return :gsn_isem
    method == "Riccati" && return :riccati
    method == "linear" && return :linear
    throw(ArgumentError(
        "exact-extremal Kerr supports method=\"auto\", \"ISEM\", " *
        "\"Riccati\", or \"linear\""))
end

function _extremal_method_label(method)
    symbol = _extremal_method_symbol(method)
    symbol === :gsn_isem && return "ISEM"
    symbol === :riccati && return "Riccati"
    return "linear"
end

# IN + UP combination at |a| = 1, used at complex frequency (OUT and DOWN are solved directly at real frequency).
function _combine_extremal_gsn(Xin, Xup, boundary_condition, method_label)
    Btrans = Xin.transmission_amplitude
    Binc = Xin.incidence_amplitude
    Bref = Xin.reflection_amplitude
    Ctrans = Xup.transmission_amplitude
    Cinc = Xup.incidence_amplitude
    Cref = Xup.reflection_amplitude

    if boundary_condition == DOWN
        solution = rs -> begin
            xin = Xin.GSN_solution(rs)
            xup = Xup.GSN_solution(rs)
            inv(Binc) .* (xin .- Bref / Ctrans .* xup)
        end
        return GSNRadialFunction(
            Xin.mode, DOWN, Xin.rsin, Xin.rsout, missing,
            Xin.horizon_expansion_order, Xin.infinity_expansion_order,
            one(Binc), Btrans / Binc - Bref * Cref / (Binc * Ctrans),
            -Bref * Cinc / (Binc * Ctrans),
            (fundamental_solutions=(Xin, Xup),), missing, solution,
            UNIT_GSN_TRANS, method_label)
    end

    solution = rs -> begin
        xin = Xin.GSN_solution(rs)
        xup = Xup.GSN_solution(rs)
        inv(Cinc) .* (xup .- Cref / Btrans .* xin)
    end
    return GSNRadialFunction(
        Xin.mode, OUT, Xin.rsin, Xin.rsout, missing,
        Xin.horizon_expansion_order, Xin.infinity_expansion_order,
        one(Cinc), Ctrans / Cinc - Bref * Cref / (Btrans * Cinc),
        -Binc * Cref / (Btrans * Cinc),
        (fundamental_solutions=(Xin, Xup),), missing, solution,
        UNIT_GSN_TRANS, method_label)
end

function _gsn_from_extremal(s, l, m, a, omega, boundary_condition,
        rsin, rsout; horizon_expansion_order, infinity_expansion_order,
        method, data_type, ODE_algorithm, tolerance, lambda=nothing)
    method_symbol = _extremal_method_symbol(method)
    method_label = _extremal_method_label(method)
    lambda_value = lambda === nothing ?
        _swsh_eigenvalue(s, l, m, a * omega) : lambda

    # OUT and DOWN are solved directly at real frequency; at complex frequency (strongly damped, amplitudes up to
    # 1e24 in the hbc grid) the two forms differ at O(1) and neither is checked, so the IN + UP combination is kept.
    if (boundary_condition == DOWN || boundary_condition == OUT) && !isreal(omega)
        Xin = _gsn_from_extremal(s, l, m, a, omega, IN, rsin, rsout; horizon_expansion_order, infinity_expansion_order,
            method, data_type, ODE_algorithm, tolerance, lambda=lambda_value)
        Xup = _gsn_from_extremal(s, l, m, a, omega, UP, rsin, rsout; horizon_expansion_order, infinity_expansion_order,
            method, data_type, ODE_algorithm, tolerance, lambda=lambda_value)
        return _combine_extremal_gsn(Xin, Xup, boundary_condition, method_label)
    end
    branch = boundary_condition == IN ? :IN : boundary_condition == UP ? :UP :
        boundary_condition == OUT ? :OUT : :DOWN
    solved = ExtremalRadial.solve_extremal_gsn(
        s, m, a, omega, lambda_value, branch, rsin, rsout;
        method=method_symbol,
        horizon_order=max(horizon_expansion_order, 64),
        infinity_order=max(infinity_expansion_order,
            isreal(omega) ? 12 : 18),
        series_order=36,
        data_type, ode_algorithm=ODE_algorithm, tolerance)
    mode = Mode(s, l, m, a, omega, lambda_value)
    return GSNRadialFunction(
        mode, boundary_condition, rsin, rsout, missing,
        max(horizon_expansion_order, 64),
        max(infinity_expansion_order, isreal(omega) ? 12 : 18),
        solved.transmission, solved.incidence, solved.reflection,
        solved.numerical, solved.riccati, solved.solution,
        UNIT_GSN_TRANS, method_label)
end

function _teukolsky_from_isem(s, l, m, a, omega, boundary_condition; xm=nothing, N=nothing, tol=nothing, sfe=nothing, lfe=nothing)
    if boundary_condition == DOWN || boundary_condition == OUT
        direct = _direct_gsn_from_isem(s, l, m, a, omega, boundary_condition;
            xm=xm, N=N, tol=tol, sfe=sfe, lfe=lfe)
        direct === nothing ||
            return _teukolsky_from_gsn(direct, s, m, a, omega, ComplexF64)
        Rin = _teukolsky_from_isem(s, l, m, a, omega, IN;
            xm=xm, N=N, tol=tol, sfe=sfe, lfe=lfe)
        Rup = _teukolsky_from_isem(s, l, m, a, omega, UP;
            xm=xm, N=N, tol=tol, sfe=sfe, lfe=lfe)
        return boundary_condition == DOWN ?
            _combine_isem_down(Rin, Rup) : _combine_isem_out(Rin, Rup)
    end
    route = _isem_route(s, l, m, a, omega, boundary_condition; xm=xm, N=N, tol=tol, sfe=sfe, lfe=lfe)
    return ISEM.teukolsky_radial_function(route)
end

@doc raw"""
    GSN_radial(s::Int, l::Int, m::Int, a, omega, boundary_condition, rsin, rsout; horizon_expansion_order::Int=3, infinity_expansion_order::Int=6, method="auto", data_type=ComplexF64, ODE_algorithm=AutoVern9(Rosenbrock23(autodiff=false)), tolerance=nothing, tol=nothing, rsmp=nothing, lambda=nothing, xm=nothing, N=nothing, sfe=nothing, lfe=nothing)

Compute the GSN function for a given mode (specified by `s` the spin weight, `l` the harmonic index, `m` the azimuthal index, `a` the Kerr spin parameter, and `omega` the frequency [which *can be complex*]) 
and boundary condition specified by `boundary_condition`, which can be either

- `IN` for purely-ingoing at the horizon,
- `UP` for purely-outgoing at infinity,
- `OUT` for purely-outgoing at the horizon,
- `DOWN` for purely-ingoing at infinity.

With ISEM the `OUT` and `DOWN` solutions are solved directly: the solution is marched from its own end (`OUT` from
the horizon, `DOWN` from infinity) and matched to the pair of the other end; at complex frequency this runs on the
two-ray rational route. The direct solution is used where its own amplitude error estimate is below `1e-10`. On the
negative imaginary axis, with an explicit `sfe` or `lfe` at complex frequency, in the small-frequency regime, at the
superradiant threshold, and where that estimate is larger (one of the two amplitudes too small next to the other, as
at high frequency), they are constructed by linearly combining the `IN` and `UP` solutions. Either way, a solution
evaluated deep in the region where it decays (`DOWN` at large `r*`, `OUT` near the horizon, at strong damping) has a
relative error that grows with the decay.

The solution method is determined by the keyword `method` (default: `"auto"`).
The default `"auto"` tries `ISEM` (iterative series expansion matching of the GSN equation) first. Only if ISEM fails and `xm` was not supplied does it fall back (with a debug log message) to the ODE methods, which integrate the GSN equation numerically (for real `omega` the Riccati form is tried first and the linear form second; for complex `omega` the order is reversed); with an explicit `xm`, the ISEM failure is reported instead.
Explicit `method="ISEM"` never falls back. `"Riccati"` and `"linear"` select the ODE methods directly for `IN` and `UP`.
For `OUT` and `DOWN` at real frequency and $|a| < 1$ these two methods also solve directly (`OUT` integrated outward from the horizon, `DOWN` inward from infinity); at complex frequency the `IN` and `UP` solutions that are combined are computed with `method="auto"` (ISEM first, the ODE methods only as its fallback), and a given `lambda` is not used for them.
At $|a| = 1$ every `method` uses the exact-extremal solver. Otherwise, at the superradiant threshold $\omega = ma/(2r_+)$, with $r_+ = 1 + \sqrt{1 - a^2}$ (to 8 ulp of $2r_+\omega$ against $ma$), the `UP` solution is always built with ISEM; its horizon amplitudes are then coefficients of the logarithmic horizon basis, while next to that window the plane-wave amplitudes grow like $1/p$.

`tol` (or its alias `tolerance`; `tol` takes precedence) is the tolerance of ISEM, and the absolute and relative tolerance of the ODE solver (default: `1e-12`) for the ODE methods.
`xm` is the ISEM matching point in the compact coordinate $x = (r - r_+)/(r - r_-)$ and must lie in (0, 1). Omit `xm` for automatic matching; an explicit `xm` can introduce a cancellation error in the incidence amplitude that the matching tolerance does not bound.
`N` sets the order of the ISEM series (in Float64 the default orders are already at round-off, so a larger `N` does not make the result more accurate), and `sfe` and `lfe` switch the small-frequency and the large-frequency expansions of ISEM on (`true`) or off (`false`); with `nothing`, ISEM chooses them automatically.
For `omega` with a nonzero imaginary part, `lfe = true` is not supported, and `sfe = true` is supported only for purely imaginary `omega` with $\operatorname{Im}\omega < 0$ and $|\omega| \le 0.1$; an unsupported choice makes ISEM fail with an error.
The ODE methods ignore `xm`, `N`, `sfe` and `lfe`.

`rsin` and `rsout` are the ends of the numerical integration in the *tortoise coordinate* $r_{*}$.
For $|a| < 1$ they are used, together with `rsmp`, `lambda`, the expansion orders, `data_type` and `ODE_algorithm`, only by the ODE methods; ISEM ignores all of them.
An ISEM solution stores `rsin = rsout = missing`. For `IN` and `UP`, its `rsmp` is the tortoise coordinate of the ISEM matching point, or `missing` when a complex-frequency solution has no matching point at real $r > r_+$; for `OUT` and `DOWN`, its `rsmp` is `missing`.
At $|a| = 1$ the exact-extremal solver uses, with every `method`, `rsin` and `rsout` as given, `lambda`, and the expansion orders raised to at least 48 at the horizon and to at least 12 (real `omega`) or 18 (complex `omega`) at infinity.
It uses `data_type` and `ODE_algorithm` only with `"linear"` or `"Riccati"`, and it ignores `rsmp`, `xm`, `N`, `sfe` and `lfe`.
Inputs wider than binary64 (e.g. `BigFloat` `a` and `omega`) are solved by ISEM at that precision; the ODE methods are not used for them (see the tuple form).
The ODE solver is `ODE_algorithm` (an OrdinaryDiffEq.jl algorithm; default: `AutoVern9(Rosenbrock23(autodiff=false))`), working in the number type `data_type` (default: `ComplexF64`; e.g. `Complex{BigFloat}` for complex arbitrary precision numbers).
A precomputed spin-weighted spheroidal eigenvalue can be passed as `lambda`; by default it is computed from `s`, `l`, `m` and `a*omega`.

For $|a| < 1$, the ODE methods adjust the values they are given. With $f =\log_{10}(1/(1-|a|))$, `rsin` becomes $\min(r_{\rm in}, f\, r_{\rm in})$, so a negative `rsin` is multiplied by $f$ for $|a| > 0.9$;
`rsout` becomes $\max(r_{\rm out}, 0.03\, r_{\rm out}/|\omega|)$, which is $30/|\omega|$ for `rsout = 1000` and $|\omega| < 0.03$;
`horizon_expansion_order` is raised to at least $\max(3, \lceil 10 f \rceil)$; and `infinity_expansion_order` is raised to at least 40.
When `"auto"` falls back to the ODE methods, the adjustment of `rsin` and `rsout` is applied twice: `rsin` becomes $\min(r_{\rm in}, f^2 r_{\rm in})$ and `rsout` becomes $\max(r_{\rm out}, (0.03/|\omega|)^2 r_{\rm out})$, which is $0.9/|\omega|^2$ for `rsout = 1000` and $|\omega| < 0.03$.
For `OUT` and `DOWN`, an `IN` or `UP` solution computed with the ODE methods has this adjustment applied three times.
For `IN` and `UP`, the returned `GSNRadialFunction` stores the values used in its `rsin`, `rsout`, `horizon_expansion_order` and `infinity_expansion_order` fields.
For `OUT` and `DOWN` with `"linear"` or `"Riccati"`, or when `"auto"` falls back, these fields hold the values after one adjustment and the `method` field holds the requested `method`, whichever method computed the combined `IN` and `UP` solutions.
The numerical solution is accurate only in `[rsin, rsout]`; beyond these ends, the full solution is continued with the asymptotic series at the horizon (to order `horizon_expansion_order`) and at infinity.
The series at infinity is asymptotic: `infinity_expansion_order` caps its number of terms, and the sum stops at its smallest term.

For the ODE methods (`"linear"`, `"Riccati"`) and complex `omega`, the GSN function is solved along a rotated path on the complex plane of $r_*$, 
where the path consists of two broken line segments parametrized by a real variable/a new coordinate $\rho$, and `rsin`, `rsout` are the ends of $\rho$.
The angle with which the path is rotated is determined by the frequency $\omega$, the Kerr spin parameter $a$ and the azimuthal index $m$, 
such that the GSN function still behaves like a plane wave near the horizon and spatial infinity. 
At $\rho = 0$, the path intersects with the real axis at $r_{*} = r_{*}^{\rm{mp}}$ (`rsmp`, default to be nothing, which means it will be determined automatically).
Both the numerical and semi-analytical GSN solutions are evaluated as functions of $\rho$ instead of the now-complex $r_{*}$.
ISEM evaluates complex-frequency solutions at real $r_{*}$.

When `omega = 0`, the exact GSN function expressed using Gauss hypergeometric functions is returned (for `IN` and `UP`) instead of being solved numerically, and only `s`, `l`, `m`, `a`, `omega` and `boundary_condition` are used.
Small nonzero frequencies keep their finite-frequency boundary conditions.

Return a `GSNRadialFunction` object which contains all the information about the GSN solution.
"""
function GSN_radial(
    s::Int, l::Int, m::Int, a, omega, boundary_condition, rsin, rsout;
    horizon_expansion_order::Int=_DEFAULT_horizon_expansion_order, infinity_expansion_order::Int=_DEFAULT_infinity_expansion_order,
    method="auto", data_type=Solutions._DEFAULTDATATYPE,  ODE_algorithm=Solutions._DEFAULTSOLVER, tolerance=nothing, tol=nothing, rsmp=nothing,
    xm=nothing, sfe=nothing, lfe=nothing, N=nothing, lambda=nothing
)
    _check_radial_options(method, xm)
    requested_tolerance = tol === nothing ? tolerance : tol
    legacy_fallback = false
    if _is_auto_method(method) && !_is_static_frequency(omega) &&
            !ExtremalRadial.is_exact_extremal_spin(a)
        try
            return _gsn_from_isem(
                s, l, m, a, omega, boundary_condition;
                xm=xm, N=N, tol=requested_tolerance, sfe=sfe, lfe=lfe)
        catch err
            _absorb_auto_isem_failure(err, s, l, m, a, omega, boundary_condition, xm)
            legacy_fallback = true
        end
    end
    # Compile the legacy solver only when it is actually requested or needed.
    result = Base.inferencebarrier(_gsn_radial_legacy)(
        s, l, m, a, omega, boundary_condition, rsin, rsout;
        horizon_expansion_order, infinity_expansion_order, method, data_type,
        ODE_algorithm, tolerance, tol, rsmp, xm, sfe, lfe,
        N, lambda)
    return legacy_fallback ? _mark_legacy_fallback(result) : result
end

function _mark_legacy_fallback(result)
    all(isfinite, (result.transmission_amplitude, result.incidence_amplitude,
        result.reflection_amplitude)) ||
        error("uncertified legacy fallback produced nonfinite radial amplitudes")
    return ISEM._with_fields(result, (numerical_GSN_solution=
        ISEM.Certification.LegacyFallbackSolution(result.numerical_GSN_solution),
        GSN_solution=ISEM.Certification.LegacyFallbackSolution(result.GSN_solution)))
end

# An ISEM failure under method="auto" falls back to the legacy route unless it is a programming error, a junction
# `xm` was requested (the legacy route cannot honor it) or the inputs are arbitrary precision (the ODE routes are
# binary64): then the ISEM failure is reported.
function _absorb_auto_isem_failure(err, s, l, m, a, omega, boundary_condition, xm)
    absorbable(err) && xm === nothing && _binary64_inputs(a, omega) || rethrow(err)
    _warn_low_frequency_fallback(omega)
    @debug "ISEM failed under method=\"auto\"; falling back to the uncertified legacy automatic radial route." s l m a omega boundary_condition failure=sprint(showerror, err) maxlog=1
    return nothing
end

function _gsn_radial_legacy(
    s::Int, l::Int, m::Int, a, omega, boundary_condition, rsin, rsout;
    horizon_expansion_order::Int=_DEFAULT_horizon_expansion_order,
    infinity_expansion_order::Int=_DEFAULT_infinity_expansion_order,
    method="auto", data_type=Solutions._DEFAULTDATATYPE,
    ODE_algorithm=Solutions._DEFAULTSOLVER, tolerance=nothing, tol=nothing, rsmp=nothing,
    xm=nothing, sfe=nothing, lfe=nothing,
    N=nothing, lambda=nothing
)
    requested_tolerance = tol === nothing ? tolerance : tol
    tolerance = requested_tolerance === nothing ?
        Solutions._DEFAULTTOLERANCE : requested_tolerance
    if _is_static_frequency(omega)
        return GSN_radial(s, l, m, a, zero(omega), boundary_condition)
    elseif ExtremalRadial.is_exact_extremal_spin(a)
        return _gsn_from_extremal(
            s, l, m, a, omega, boundary_condition, rsin, rsout;
            horizon_expansion_order, infinity_expansion_order,
            method, data_type, ODE_algorithm, tolerance, lambda)
    elseif _is_isem_method(method) ||
            (_is_horizon_superradiance_frequency(a, m, omega) && boundary_condition == UP)
        # The ODE routes have no outgoing solution at the superradiant threshold; ISEM does.
        return _gsn_from_isem(s, l, m, a, omega, boundary_condition;
            xm=xm, N=N, tol=requested_tolerance, sfe=sfe, lfe=lfe)
    else
        sawwarn = Ref(false)
        logger = EarlyFilteredLogger(
            (log)->(log.level == Logging.Warn && (sawwarn[] = true); log.level ≥ Logging.Error),
            current_logger())
        lambda = lambda === nothing ? _swsh_eigenvalue(s, l, m, a * omega) :
            lambda
        mode = Mode(s, l, m, a, omega, lambda)
        horizon_scale, horizon_expansion_order = _adaptive_horizon_expansion_order(a, horizon_expansion_order)
        infinity_scale, infinity_expansion_order = _adaptive_infinity_expansion_order(omega, infinity_expansion_order)
        rsin = min(horizon_scale * rsin, rsin)
        rsout = max(10 * infinity_scale * rsout, rsout)
        if boundary_condition == IN
            # Solve for Xin
            if isa(omega, Real)
                if method == "auto"
                    # For real frequencies, we first try the Riccati form
                    sol = with_logger(logger) do
                        GSN_radial(s, l, m, a, omega, boundary_condition, rsin, rsout; horizon_expansion_order=horizon_expansion_order, infinity_expansion_order=infinity_expansion_order, method="Riccati", data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=rsmp)
                    end

                    if sawwarn[]
                        return GSN_radial(s, l, m, a, omega, boundary_condition, rsin, rsout; horizon_expansion_order=horizon_expansion_order, infinity_expansion_order=infinity_expansion_order, method="linear", data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=rsmp)
                    else 
                        return sol
                    end
                end

                if method == "Riccati"
                    Phiinsoln = Solutions.solve_Phiin(s, m, a, omega, lambda, rsin, rsout; initialconditions_order=horizon_expansion_order, dtype=data_type, odealgo=ODE_algorithm, abstol=tolerance, reltol=tolerance)
                    if !SciMLBase.successful_retcode(Phiinsoln)
                        _warn_solve_failure(method, Phiinsoln.retcode)
                    end
                    Xinsoln = Solutions.Xsoln_from_Phisoln(Phiinsoln)
                elseif method == "linear"
                    Phiinsoln = nothing
                    Xinsoln = Solutions.solve_Xin(s, m, a, omega, lambda, rsin, rsout; initialconditions_order=horizon_expansion_order, dtype=data_type, odealgo=ODE_algorithm, abstol=tolerance, reltol=tolerance)
                    if !SciMLBase.successful_retcode(Xinsoln)
                        _warn_solve_failure(method, Xinsoln.retcode)
                    end
                else
                    error("Method must be 'Riccati', 'linear', or 'ISEM'")
                end

                # Extract the incidence and reflection amplitudes (NOTE: transmisson amplitude is *always* 1)
                Bref_SN, Binc_SN = Solutions.BrefBinc_SN_from_Xin(s, m, a, omega, lambda, Xinsoln, rsout; order=infinity_expansion_order)

                # Construct the full, 'semi-analytical' GSN solution
                semianalytical_Xinsoln(rs) = Solutions.semianalytical_Xin(s, m, a, omega, lambda, Xinsoln, rsin, rsout, horizon_expansion_order, infinity_expansion_order, rs)

                return GSNRadialFunction(
                    mode,
                    IN,
                    rsin,
                    rsout,
                    rsmp,
                    horizon_expansion_order,
                    infinity_expansion_order,
                    data_type(1),
                    Binc_SN,
                    Bref_SN,
                    Xinsoln,
                    Phiinsoln,
                    semianalytical_Xinsoln,
                    UNIT_GSN_TRANS,
                    method
                )
            else
                if method == "auto"
                    # For complex frequencies, we first try the linear form
                    sol = with_logger(logger) do
                        GSN_radial(s, l, m, a, omega, boundary_condition, rsin, rsout; horizon_expansion_order=horizon_expansion_order, infinity_expansion_order=infinity_expansion_order, method="linear", data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=rsmp)
                    end
                    if sawwarn[]
                        return GSN_radial(s, l, m, a, omega, boundary_condition, rsin, rsout; horizon_expansion_order=horizon_expansion_order, infinity_expansion_order=infinity_expansion_order, method="Riccati", data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=rsmp)
                    else 
                        return sol
                    end
                end

                p = omega - m*Kerr.omega_horizon(a)

                # First solve for r in terms of rho,
                # the distance along the rotated path on the complex plane
                rho_min = rsin
                rho_max = rsout

                if isnothing(rsmp)
                    r_from_rho, rsmp = ComplexFrequencies.solve_r_from_rho(
                        s, m, a, omega, lambda,
                        -angle(p), -angle(omega),
                        rho_min, rho_max; sign_pos=ComplexFrequencies.determine_sign(omega), sign_neg=ComplexFrequencies.determine_sign(p)
                    )
                    if isnan(rsmp)
                        rsmp = 0 # Optimization has failed actually
                    end
                else
                    r_from_rho = ComplexFrequencies.solve_r_from_rho(
                        a, -angle(p), -angle(omega),
                        rsmp, rho_min, rho_max; sign_pos=ComplexFrequencies.determine_sign(omega), sign_neg=ComplexFrequencies.determine_sign(p)
                    )
                end

                if method == "Riccati"
                    Phiinsoln, Phiinsoln_pos, Phiinsoln_neg = ComplexFrequencies.solve_Phiin(
                        s, m, a, -angle(omega), -angle(p),
                        omega, lambda, r_from_rho,
                        rsmp, rho_min, rho_max;
                        initialconditions_order=horizon_expansion_order, dtype=data_type,
                        odealgo=ODE_algorithm, abstol=tolerance, reltol=tolerance
                    )
                    _warn_complex_solve_failures(
                        method, (Phiinsoln_pos, Phiinsoln_neg))
                    Xinsoln = Solutions.Xsoln_from_Phisoln(Phiinsoln)
                elseif method == "linear"
                    Phiinsoln = nothing
                    Xinsoln, Xinsoln_pos, Xinsoln_neg = ComplexFrequencies.solve_Xin(
                        s, m, a, -angle(omega), -angle(p),
                        omega, lambda, r_from_rho,
                        rsmp, rho_min, rho_max;
                        initialconditions_order=horizon_expansion_order, dtype=data_type,
                        odealgo=ODE_algorithm, abstol=tolerance, reltol=tolerance
                    )
                    _warn_complex_solve_failures(
                        method, (Xinsoln_pos, Xinsoln_neg))
                else
                    error("Method must be 'Riccati', 'linear', or 'ISEM'")
                end

                # Extract the incidence and reflection amplitudes (NOTE: transmisson amplitude is *always* 1)
                Bref_SN, Binc_SN = ComplexFrequencies.BrefBinc_SN_from_Xin(
                    s, m, a, -angle(omega), omega, lambda, Xinsoln, r_from_rho, rsmp, rho_max; order=infinity_expansion_order
                )

                # Construct the full, 'semi-analytical' GSN solution *in rho*
                semianalytical_Xinsoln_rho(rho) = ComplexFrequencies.semianalytical_Xin(s, m, a, -angle(omega), -angle(p), omega, lambda, Xinsoln, r_from_rho, rsmp, rho_min, rho_max, horizon_expansion_order, infinity_expansion_order, rho)

                return GSNRadialFunction(
                    mode,
                    IN,
                    rsin,
                    rsout,
                    rsmp,
                    horizon_expansion_order,
                    infinity_expansion_order,
                    data_type(1),
                    Binc_SN,
                    Bref_SN,
                    Xinsoln,
                    Phiinsoln,
                    semianalytical_Xinsoln_rho,
                    UNIT_GSN_TRANS,
                    method
                )
            end
        elseif boundary_condition == UP
            # Solve for Xup
            if isa(omega, Real)
                if method == "auto"
                    # For real frequencies, we first try the Riccati form
                    sol = with_logger(logger) do
                        GSN_radial(s, l, m, a, omega, boundary_condition, rsin, rsout; horizon_expansion_order=horizon_expansion_order, infinity_expansion_order=infinity_expansion_order, method="Riccati", data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=rsmp)
                    end
                    if sawwarn[]
                        return GSN_radial(s, l, m, a, omega, boundary_condition, rsin, rsout; horizon_expansion_order=horizon_expansion_order, infinity_expansion_order=infinity_expansion_order, method="linear", data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=rsmp)
                    else 
                        return sol
                    end
                end

                if method == "Riccati"
                    # Actually solve for Phiup first
                    Phiupsoln = Solutions.solve_Phiup(s, m, a, omega, lambda, rsin, rsout; initialconditions_order=infinity_expansion_order, dtype=data_type, odealgo=ODE_algorithm, abstol=tolerance, reltol=tolerance)
                    if !SciMLBase.successful_retcode(Phiupsoln)
                        _warn_solve_failure(method, Phiupsoln.retcode)
                    end
                    Xupsoln = Solutions.Xsoln_from_Phisoln(Phiupsoln)
                elseif method == "linear"
                    Phiupsoln = nothing
                    Xupsoln = Solutions.solve_Xup(s, m, a, omega, lambda, rsin, rsout; initialconditions_order=infinity_expansion_order, dtype=data_type, odealgo=ODE_algorithm, abstol=tolerance, reltol=tolerance)
                    if !SciMLBase.successful_retcode(Xupsoln)
                        _warn_solve_failure(method, Xupsoln.retcode)
                    end
                else
                    error("Method must be 'Riccati', 'linear', or 'ISEM'")
                end

                # Extract the incidence and reflection amplitudes (NOTE: transmisson amplitude is *always* 1)
                Cref_SN, Cinc_SN = Solutions.CrefCinc_SN_from_Xup(s, m, a, omega, lambda, Xupsoln, rsin; order=horizon_expansion_order)

                # Construct the full, 'semi-analytical' GSN solution
                semianalytical_Xupsoln(rs) = Solutions.semianalytical_Xup(s, m, a, omega, lambda, Xupsoln, rsin, rsout, horizon_expansion_order, infinity_expansion_order, rs)

                return GSNRadialFunction(
                    mode,
                    UP,
                    rsin,
                    rsout,
                    rsmp,
                    horizon_expansion_order,
                    infinity_expansion_order,
                    data_type(1),
                    Cinc_SN,
                    Cref_SN,
                    Xupsoln,
                    Phiupsoln,
                    semianalytical_Xupsoln,
                    UNIT_GSN_TRANS,
                    method
                )
            else
                if method == "auto"
                    # For complex frequencies, we first try the linear form
                    sol = with_logger(logger) do
                        GSN_radial(s, l, m, a, omega, boundary_condition, rsin, rsout; horizon_expansion_order=horizon_expansion_order, infinity_expansion_order=infinity_expansion_order, method="linear", data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=rsmp)
                    end
                    if sawwarn[]
                        return GSN_radial(s, l, m, a, omega, boundary_condition, rsin, rsout; horizon_expansion_order=horizon_expansion_order, infinity_expansion_order=infinity_expansion_order, method="Riccati", data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=rsmp)
                    else 
                        return sol
                    end
                end

                p = omega - m*Kerr.omega_horizon(a)

                # First solve for r in terms of rho,
                # the distance along the rotated path on the complex plane
                rho_min = rsin
                rho_max = rsout

                if isnothing(rsmp)
                    r_from_rho, rsmp = ComplexFrequencies.solve_r_from_rho(
                        s, m, a, omega, lambda,
                        -angle(p), -angle(omega),
                        rho_min, rho_max; sign_pos=ComplexFrequencies.determine_sign(omega), sign_neg=ComplexFrequencies.determine_sign(p)
                    )
                    if isnan(rsmp)
                        rsmp = 0 # Optimization has failed actually
                    end
                else
                    r_from_rho = ComplexFrequencies.solve_r_from_rho(
                        a, -angle(p), -angle(omega),
                        rsmp, rho_min, rho_max; sign_pos=ComplexFrequencies.determine_sign(omega), sign_neg=ComplexFrequencies.determine_sign(p)
                    )
                end

                if method == "Riccati"
                    Phiupsoln, Phiupsoln_pos, Phiupsoln_neg = ComplexFrequencies.solve_Phiup(
                        s, m, a, -angle(omega), -angle(p),
                        omega, lambda, r_from_rho,
                        rsmp, rho_min, rho_max;
                        initialconditions_order=infinity_expansion_order, dtype=data_type,
                        odealgo=ODE_algorithm, abstol=tolerance, reltol=tolerance
                    )
                    _warn_complex_solve_failures(
                        method, (Phiupsoln_pos, Phiupsoln_neg))
                    Xupsoln = Solutions.Xsoln_from_Phisoln(Phiupsoln)
                elseif method == "linear"
                    Phiupsoln = nothing
                    Xupsoln, Xupsoln_pos, Xupsoln_neg = ComplexFrequencies.solve_Xup(
                        s, m, a, -angle(omega), -angle(p),
                        omega, lambda, r_from_rho,
                        rsmp, rho_min, rho_max;
                        initialconditions_order=infinity_expansion_order, dtype=data_type,
                        odealgo=ODE_algorithm, abstol=tolerance, reltol=tolerance
                    )
                    _warn_complex_solve_failures(
                        method, (Xupsoln_pos, Xupsoln_neg))
                else
                    error("Method must be 'Riccati', 'linear', or 'ISEM'")
                end

                # Extract the incidence and reflection amplitudes (NOTE: transmisson amplitude is *always* 1)
                Cref_SN, Cinc_SN = ComplexFrequencies.CrefCinc_SN_from_Xup(
                    s, m, a, -angle(p), omega, lambda, Xupsoln, r_from_rho, rsmp, rho_min; order=horizon_expansion_order
                )

                # Construct the full, 'semi-analytical' GSN solution *in rho*
                semianalytical_Xupsoln_rho(rho) = ComplexFrequencies.semianalytical_Xup(s, m, a, -angle(omega), -angle(p), omega, lambda, Xupsoln, r_from_rho, rsmp, rho_min, rho_max, horizon_expansion_order, infinity_expansion_order, rho)

                return GSNRadialFunction(
                    mode,
                    UP,
                    rsin,
                    rsout,
                    rsmp,
                    horizon_expansion_order,
                    infinity_expansion_order,
                    data_type(1),
                    Cinc_SN,
                    Cref_SN,
                    Xupsoln,
                    Phiupsoln,
                    semianalytical_Xupsoln_rho,
                    UNIT_GSN_TRANS,
                    method
                )
            end
        elseif (boundary_condition == DOWN || boundary_condition == OUT) && isa(omega, Real)
            # Solved directly: OUT from the horizon outward, DOWN from infinity inward (Solutions.solve_down_out).
            riccati = method == "Riccati"
            incidence, reflection, solution, Xsoln, Phisoln = Solutions.solve_down_out(
                s, m, a, omega, lambda, boundary_condition == OUT ? :OUT : :DOWN, rsin, rsout,
                horizon_expansion_order, infinity_expansion_order;
                riccati=riccati, dtype=data_type, odealgo=ODE_algorithm, reltol=tolerance, abstol=tolerance)
            numerical = riccati ? Phisoln : Xsoln
            SciMLBase.successful_retcode(numerical) || _warn_solve_failure(riccati ? "Riccati" : "linear", numerical.retcode)
            return GSNRadialFunction(
                mode,
                boundary_condition,
                rsin,
                rsout,
                rsmp,
                horizon_expansion_order,
                infinity_expansion_order,
                data_type(1),
                incidence,
                reflection,
                Xsoln,
                riccati ? Phisoln : missing,
                solution,
                UNIT_GSN_TRANS,
                method
            )
        elseif boundary_condition == DOWN
            # Construct Xdown from Xin and Xup, instead of solving the ODE numerically with the boundary condition

            # Solve for Xin *and* Xup first
            Xin = GSN_radial(s, l, m, a, omega, IN, rsin, rsout, horizon_expansion_order=horizon_expansion_order, infinity_expansion_order=infinity_expansion_order, data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=rsmp)
            Xup = GSN_radial(s, l, m, a, omega, UP, rsin, rsout, horizon_expansion_order=horizon_expansion_order, infinity_expansion_order=infinity_expansion_order, data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=rsmp)

            # Xdown is a linear combination of Xin and Xup with the following coefficients
            Btrans = Xin.transmission_amplitude # Should really be just 1
            Binc = Xin.incidence_amplitude
            Bref = Xin.reflection_amplitude
            Ctrans = Xup.transmission_amplitude # Should really be just 1
            Cinc = Xup.incidence_amplitude
            Cref = Xup.reflection_amplitude

            _full_Xdown_solution(rs) = Binc^-1 .* (Xin.GSN_solution(rs) .- Bref/Ctrans .* Xup.GSN_solution(rs))

            # These solutions are "normalized" in the sense that Xdown -> exp(-i*omega*rs) near infinity
            # NOTE The definition of the "incidence" and "reflection" amplitudes follow 2101.04592, Eq. (93)
            return GSNRadialFunction(
                Xin.mode,
                DOWN,
                rsin,
                rsout,
                rsmp,
                horizon_expansion_order,
                infinity_expansion_order,
                data_type(1),
                Btrans/Binc - (Bref*Cref)/(Binc*Ctrans),
                (-Bref*Cinc)/(Binc*Ctrans),
                missing,
                missing,
                _full_Xdown_solution,
                UNIT_GSN_TRANS,
                method
            )
        elseif boundary_condition == OUT
            # Construct Xout from Xin and Xup, instead of solving the ODE numerically with the boundary condition

            # Solve for Xin *and* Xup first
            Xin = GSN_radial(s, l, m, a, omega, IN, rsin, rsout, horizon_expansion_order=horizon_expansion_order, infinity_expansion_order=infinity_expansion_order, data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=rsmp)
            Xup = GSN_radial(s, l, m, a, omega, UP, rsin, rsout, horizon_expansion_order=horizon_expansion_order, infinity_expansion_order=infinity_expansion_order, data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=rsmp)

            # Xout is a linear combination of Xin and Xup with the following coefficients
            Btrans = Xin.transmission_amplitude # Should really be just 1
            Binc = Xin.incidence_amplitude
            Bref = Xin.reflection_amplitude
            Ctrans = Xup.transmission_amplitude # Should really be just 1
            Cinc = Xup.incidence_amplitude
            Cref = Xup.reflection_amplitude

            _full_Xout_solution(rs) = Cinc^-1 .* (Xup.GSN_solution(rs) .- Cref/Btrans .* Xin.GSN_solution(rs))

            # These solutions are "normalized" in the sense that Xout -> exp(i*p*rs) near the horizon
            # NOTE The definition of the "incidence" and "reflection" amplitudes follow 2101.04592, Eq. (93)
            return GSNRadialFunction(
                Xin.mode,
                OUT,
                rsin,
                rsout,
                rsmp,
                horizon_expansion_order,
                infinity_expansion_order,
                data_type(1),
                Ctrans/Cinc - (Bref*Cref)/(Btrans*Cinc),
                (-Binc*Cref)/(Btrans*Cinc),
                missing,
                missing,
                _full_Xout_solution,
                UNIT_GSN_TRANS,
                method
            )
        else
            error("Boundary condition must be IN or UP")
        end
    end
end

@doc raw"""
    GSN_radial(s::Int, l::Int, m::Int, a, omega, boundary_condition; method="auto", tol=nothing, tolerance=nothing, xm=nothing, N=nothing, sfe=nothing, lfe=nothing)

Compute the GSN function for the mode `(s, l, m, a, omega)` with boundary condition `IN`, `UP`, `OUT` or `DOWN`.
The keywords have the meanings given for the method with explicit `rsin, rsout`. The ODE methods integrate over
`rsin = -50`, `rsout = 1000`, adjusted as described there; at $|a| = 1$ the exact-extremal solver chooses its own bounds.
Negative `a` is handled through the `(m, a) -> (-m, -a)` symmetry, and `omega = 0` returns
the exact static `IN` or `UP` solution.

Return a `GSNRadialFunction`.
"""
function GSN_radial(
    s::Int, l::Int, m::Int, a, omega, boundary_condition;
    method="auto", tolerance=nothing, tol=nothing,
    xm=nothing, sfe=nothing, lfe=nothing, N=nothing
)
    _check_radial_options(method, xm)
    if a < zero(a)
        positive = GSN_radial(
            s, l, -m, -a, omega, boundary_condition;
            method, tolerance, tol, xm, sfe, lfe, N)
        return ISEM._spin_reflect_gsn_radial_function(positive, m, a)
    end
    requested_tolerance = tol === nothing ? tolerance : tol
    if !_is_static_frequency(omega)
        rsin, rsout = ExtremalRadial.is_exact_extremal_spin(a) ?
            _extremal_default_bounds(s, l, m, a, omega) : (_DEFAULT_rsin, _DEFAULT_rsout)
        return GSN_radial(s, l, m, a, omega, boundary_condition, rsin, rsout;
            method=method, tolerance=requested_tolerance, xm=xm, sfe=sfe, lfe=lfe, N=N)
    else
        omega0 = zero(omega)
        teuk_func = Teukolsky_radial(s, l, m, a, omega0, boundary_condition)
        GSN_solution = Solutions.Sasaki_Nakamura_function_from_Teukolsky_radial_function(s, m, a, omega0, teuk_func.mode.lambda, teuk_func.Teukolsky_solution)

        return GSNRadialFunction(
                teuk_func.mode,
                boundary_condition,
                missing,
                missing,
                missing,
                missing,
                missing,
                missing,
                missing,
                missing,
                missing,
                missing,
                GSN_solution,
                UNIT_TEUKOLSKY_TRANS,
                "static"
            )
    end
end

@doc raw"""
    GSN_radial(s::Int, l::Int, m::Int, a, omega; data_type=ComplexF64, ODE_algorithm=AutoVern9(Rosenbrock23(autodiff=false)), tolerance=nothing, tol=nothing, method="auto", xm=nothing, N=nothing, sfe=nothing, lfe=nothing)

Compute the GSN function for a given mode (specified by `s` the spin weight, `l` the harmonic index, `m` the azimuthal index, `a` the Kerr spin parameter, and `omega` the frequency)
with the purely-ingoing boundary condition at the horizon (`IN`) and the purely-outgoing boundary condition at infinity (`UP`).
The keywords have the meanings given for the method with explicit `rsin, rsout`.

With the default `method="auto"`, each solution is computed as by the method with a boundary condition: `ISEM` first, and `rsin = -50`, `rsout = 1000` if it falls back to the ODE methods.
With `method="linear"` or `"Riccati"` and $|a| < 1$, _real_ frequencies use `rsin = -50`, `rsout = 1000` and the default expansion orders (3 at the horizon, 6 at infinity);
_complex_ frequencies use $\rho$ from `-5000` to `5000`, widened in steps of `5000` up to `50000` until the crossing point `rsmp` is found, and expansion orders `25`.
In both cases the ODE methods then adjust these values as described for the method with explicit `rsin, rsout`.
At $|a| = 1$ every `method` uses the exact-extremal solver with its own bounds.
`data_type` and `ODE_algorithm` take effect only with `method="linear"` or `"Riccati"`, also at $|a| = 1$,
except that a `data_type` wider than binary64 (e.g. `Complex{BigFloat}`) with `method="auto"` or `"ISEM"` promotes `a` and `omega` to its real type.

Arbitrary precision: when `a`, `omega` (or `data_type`) are wider than binary64, e.g. `BigFloat("0.4")` and `BigFloat("0.5")` under `setprecision(BigFloat, 256)`,
ISEM solves the mode in that type (series orders, seed radii and tolerances follow the precision; the infinity side uses the MST series for complex `omega`),
with no fallback to the ODE methods. A binary64 value among the inputs is used exactly (`0.4` is the binary double; `BigFloat("0.4")` is 4/10),
and the separation constant is taken from `SpinWeightedSpheroidalHarmonics` at that precision.

Return the tuple `(Xin, Xup)` of `GSNRadialFunction`s.
"""
function GSN_radial(s::Int, l::Int, m::Int, a, omega; data_type=Solutions._DEFAULTDATATYPE, ODE_algorithm=Solutions._DEFAULTSOLVER, tolerance=nothing, tol=nothing, method="auto", xm=nothing, sfe=nothing, lfe=nothing, N=nothing)
    _check_radial_options(method, xm)
    a, omega = _promote_isem_inputs(data_type, method, a, omega)
    if a < zero(a)
        positive = GSN_radial(
            s, l, -m, -a, omega;
            data_type, ODE_algorithm, tolerance, tol, method, xm,
            sfe, lfe, N)
        return map(f -> ISEM._spin_reflect_gsn_radial_function(f, m, a),
            positive)
    end
    requested_tolerance = tol === nothing ? tolerance : tol
    tolerance = requested_tolerance === nothing ?
        Solutions._DEFAULTTOLERANCE : requested_tolerance
    if _is_static_frequency(omega)
        omega0 = zero(omega)
        Xin = GSN_radial(s, l, m, a, omega0, IN)
        Xup = GSN_radial(s, l, m, a, omega0, UP)
    elseif ExtremalRadial.is_exact_extremal_spin(a)
        rsin, rsout = _extremal_default_bounds(s, l, m, a, omega)
        Xin = GSN_radial(s, l, m, a, omega, IN, rsin, rsout;
            method, data_type, ODE_algorithm, tolerance)
        Xup = GSN_radial(s, l, m, a, omega, UP, rsin, rsout;
            method, data_type, ODE_algorithm, tolerance)
    elseif _is_horizon_superradiance_frequency(a, m, omega) || _is_auto_method(method)
        Xin = GSN_radial(s, l, m, a, omega, IN;
            method=method, tolerance=requested_tolerance, xm=xm,
            sfe=sfe, lfe=lfe, N=N)
        Xup = GSN_radial(s, l, m, a, omega, UP;
            method=method, tolerance=requested_tolerance, xm=xm,
            sfe=sfe, lfe=lfe, N=N)
    elseif _is_isem_method(method)
        Xin = _gsn_from_isem(s, l, m, a, omega, IN;
            xm=xm, N=N, tol=requested_tolerance, sfe=sfe, lfe=lfe)
        Xup = _gsn_from_isem(s, l, m, a, omega, UP;
            xm=xm, N=N, tol=requested_tolerance, sfe=sfe, lfe=lfe)
    elseif isa(omega, Real)
        # Solve for Xin and Xup using the default settings
        Xin = GSN_radial(s, l, m, a, omega, IN, _DEFAULT_rsin, _DEFAULT_rsout,
            horizon_expansion_order=_DEFAULT_horizon_expansion_order,
            infinity_expansion_order=_DEFAULT_infinity_expansion_order,
            data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=nothing, method=method
        )
        Xup = GSN_radial(s, l, m, a, omega, UP, _DEFAULT_rsin, _DEFAULT_rsout,
            horizon_expansion_order=_DEFAULT_horizon_expansion_order,
            infinity_expansion_order=_DEFAULT_infinity_expansion_order,
            data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=nothing, method=method
        )

        # For real frequencies, bump up the expansion order until the solution is "sane"
        # The maximum expansion order to use
        _MAX_horizon_expansion_order = 50
        _MAX_infinity_expansion_order = 50
        # Step size when increasing the expansion order
        _STEP_horizon_expansion_order = 5
        _STEP_infinity_expansion_order = 5
        while(!Solutions.check_XinXup_sanity(Xin, Xup))
            new_horizon_expansion_order = Xin.horizon_expansion_order + _STEP_horizon_expansion_order
            new_infinity_expansion_order = Xup.infinity_expansion_order + _STEP_infinity_expansion_order

            if new_horizon_expansion_order > _MAX_horizon_expansion_order || new_infinity_expansion_order > _MAX_infinity_expansion_order
                @warn "Failed to solve the equation within a reasonable range of expansion orders. Consider widening the integration domain."
                break
            end

            # Re-solve Xin and Xup using the updated settings
            Xin = GSN_radial(s, l, m, a, omega, IN, _DEFAULT_rsin, _DEFAULT_rsout,
                horizon_expansion_order=new_horizon_expansion_order,
                infinity_expansion_order=new_infinity_expansion_order,
                data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=nothing, method=method
            )
            Xup = GSN_radial(s, l, m, a, omega, UP, _DEFAULT_rsin, _DEFAULT_rsout,
                horizon_expansion_order=new_horizon_expansion_order,
                infinity_expansion_order=new_infinity_expansion_order,
                data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=nothing, method=method
            )
        end
    else
        # Use a different strategy for complex frequencies, widen the integration domain until the solution is "sane"
        _MIN_absrho = 5000
        _MAX_absrho = 50000
        _STEP_absrho = 5000

        rhoin = -_MIN_absrho
        rhoout = _MIN_absrho

        p = omega - m*Kerr.omega_horizon(a)
        lambda = _swsh_eigenvalue(s, l, m, a * omega)
        _, rsmp = ComplexFrequencies.solve_r_from_rho(
            s, m, a, omega, lambda,
            -angle(p), -angle(omega),
            rhoin, rhoout; sign_pos=ComplexFrequencies.determine_sign(omega), sign_neg=ComplexFrequencies.determine_sign(p)
        )

        while(isnan(rsmp))
            rhoin -= _STEP_absrho
            rhoout += _STEP_absrho

            if rhoout >= _MAX_absrho
                # Auto determination of rsmp has failed
                rsmp = 0
                continue
            end

            _, rsmp = ComplexFrequencies.solve_r_from_rho(
                s, m, a, omega, lambda,
                -angle(p), -angle(omega),
                rhoin, rhoout; sign_pos=ComplexFrequencies.determine_sign(omega), sign_neg=ComplexFrequencies.determine_sign(p)
            )
        end
        # Solve Xin and Xup using the updated settings
        Xin = GSN_radial(s, l, m, a, omega, IN, rhoin, rhoout,
            horizon_expansion_order=_DEFAULT_horizon_expansion_order_for_cplx_freq,
            infinity_expansion_order=_DEFAULT_infinity_expansion_order_for_cplx_freq,
            data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=rsmp, method=method
        )
        Xup = GSN_radial(s, l, m, a, omega, UP, rhoin, rhoout,
            horizon_expansion_order=_DEFAULT_horizon_expansion_order_for_cplx_freq,
            infinity_expansion_order=_DEFAULT_infinity_expansion_order_for_cplx_freq,
            data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=rsmp, method=method
        )
    end

    return (Xin, Xup)
end

# The power of multiple dispatch
(gsn_func::GSNRadialFunction)(rs) = gsn_func.GSN_solution(rs)[1] # Only return X(rs), discarding the first derivative


@doc raw"""
    Teukolsky_radial(s::Int, l::Int, m::Int, a, omega, boundary_condition, rsin, rsout; horizon_expansion_order::Int=3, infinity_expansion_order::Int=6, method="auto", data_type=ComplexF64, ODE_algorithm=AutoVern9(Rosenbrock23(autodiff=false)), tolerance=nothing, tol=nothing, rsmp=nothing, xm=nothing, N=nothing, sfe=nothing, lfe=nothing)

Compute the Teukolsky function for a given mode (specified by `s` the spin weight, `l` the harmonic index, `m` the azimuthal index, `a` the Kerr spin parameter, and `omega` the frequency [which *can be complex*]) 
and boundary condition specified by `boundary_condition`, which can be either

- `IN` for purely-ingoing at the horizon,
- `UP` for purely-outgoing at infinity,
- `OUT` for purely-outgoing at the horizon,
- `DOWN` for purely-ingoing at infinity.

With ISEM the `OUT` and `DOWN` solutions are solved directly: the solution is marched from its own end (`OUT` from
the horizon, `DOWN` from infinity) and matched to the pair of the other end; at complex frequency this runs on the
two-ray rational route. The direct solution is used where its own amplitude error estimate is below `1e-10`. On the
negative imaginary axis, with an explicit `sfe` or `lfe` at complex frequency, in the small-frequency regime, at the
superradiant threshold, and where that estimate is larger (one of the two amplitudes too small next to the other, as
at high frequency), they are constructed by linearly combining the `IN` and `UP` solutions. Either way, a solution
evaluated deep in the region where it decays (`DOWN` at large `r*`, `OUT` near the horizon, at strong damping) has a
relative error that grows with the decay.

The full GSN solution is converted to the corresponding Teukolsky solution $(R(r), dR/dr)$ and 
the incidence, reflection and transmission amplitude are converted from the GSN formalism to the Teukolsky formalism 
with the normalization convention that the transmission amplitude is normalized to 1 (i.e. `normalization_convention=UNIT_TEUKOLSKY_TRANS`).
When `method` is `"auto"`, the homogeneous Teukolsky solution tries
`ISEM` first and falls back to the ODE methods only if
ISEM fails and `xm` was not supplied. Explicit `method="ISEM"` is strict.
For $|a| < 1$ and nonzero `omega`, ISEM (under `"auto"` or `"ISEM"`, and `UP` at the superradiant threshold) builds the Teukolsky solution directly,
and `Teukolsky_solution(r)` then returns `(R, dR/dr, d2R/dr2, err)` instead of `[R, dR/dr]`.
The arguments and keywords have the meanings given for `GSN_radial` with explicit `rsin, rsout`.

When `omega = 0`, the exact Teukolsky function expressed using Gauss hypergeometric functions is returned (for `IN` and `UP`) instead of using the GSN formalism,
and only `s`, `l`, `m`, `a`, `omega` and `boundary_condition` are used.

For the ODE methods (`"linear"`, `"Riccati"`) and complex `omega`, the Teukolsky function is evaluated as a function of $r$,
where the value at the corresponding location $\rho = r_{*}(r) \in \mathbb{R}$ along the rotated integration path on the complex plane is returned.
ISEM evaluates complex-frequency solutions at real $r$.
"""
function Teukolsky_radial(
    s::Int, l::Int, m::Int, a, omega, boundary_condition, rsin, rsout;
    horizon_expansion_order::Int=_DEFAULT_horizon_expansion_order, infinity_expansion_order::Int=_DEFAULT_infinity_expansion_order,
    method="auto", data_type=Solutions._DEFAULTDATATYPE,  ODE_algorithm=Solutions._DEFAULTSOLVER, tolerance=nothing, tol=nothing, rsmp=nothing,
    xm=nothing, sfe=nothing, lfe=nothing, N=nothing
)
    _check_radial_options(method, xm)
    requested_tolerance = tol === nothing ? tolerance : tol
    tolerance = requested_tolerance === nothing ?
        Solutions._DEFAULTTOLERANCE : requested_tolerance
    if _is_static_frequency(omega)
        return Teukolsky_radial(s, l, m, a, zero(omega), boundary_condition; method="static")
    elseif ExtremalRadial.is_exact_extremal_spin(a)
        # Continue below through the common GSN-to-Teukolsky conversion.
        nothing
    elseif _is_isem_method(method) ||
            (_is_horizon_superradiance_frequency(a, m, omega) && boundary_condition == UP)
        return _teukolsky_from_isem(s, l, m, a, omega, boundary_condition; xm=xm, N=N, tol=requested_tolerance, sfe=sfe, lfe=lfe)
    elseif _is_auto_method(method)
        try
            return _teukolsky_from_isem(s, l, m, a, omega, boundary_condition; xm=xm, N=N, tol=requested_tolerance, sfe=sfe, lfe=lfe)
        catch err
            _absorb_auto_isem_failure(err, s, l, m, a, omega, boundary_condition, xm)
        end
        gsn_func = _mark_legacy_fallback(Base.inferencebarrier(_gsn_radial_legacy)(
            s, l, m, a, omega, boundary_condition, rsin, rsout; horizon_expansion_order, infinity_expansion_order,
            method, data_type, ODE_algorithm, tol=requested_tolerance, rsmp))
        return _teukolsky_from_gsn(gsn_func, s, m, a, omega, data_type)
    end

    gsn_func = GSN_radial(s, l, m, a, omega, boundary_condition, rsin, rsout;
        horizon_expansion_order, infinity_expansion_order, method, data_type,
        ODE_algorithm, tolerance=requested_tolerance, rsmp, xm, sfe, lfe, N)

    return _teukolsky_from_gsn(gsn_func, s, m, a, omega, data_type)
end

function _teukolsky_from_gsn(gsn_func, s, m, a, omega, data_type)

    # Convert asymptotic amplitudes from GSN to Teukolsky formalism
    if gsn_func.boundary_condition == IN
        transmission_amplitude_conv_factor = ConversionFactors.Btrans(s, m, a, omega, gsn_func.mode.lambda)
        incidence_amplitude = ConversionFactors.Binc(s, m, a, omega, gsn_func.mode.lambda) * gsn_func.incidence_amplitude / transmission_amplitude_conv_factor
        reflection_amplitude = ConversionFactors.Bref(s, m, a, omega, gsn_func.mode.lambda) * gsn_func.reflection_amplitude / transmission_amplitude_conv_factor
    elseif gsn_func.boundary_condition == UP
        transmission_amplitude_conv_factor = ConversionFactors.Ctrans(s, m, a, omega, gsn_func.mode.lambda)
        incidence_amplitude = ConversionFactors.Cinc(s, m, a, omega, gsn_func.mode.lambda) * gsn_func.incidence_amplitude / transmission_amplitude_conv_factor
        reflection_amplitude = ConversionFactors.Cref(s, m, a, omega, gsn_func.mode.lambda) * gsn_func.reflection_amplitude / transmission_amplitude_conv_factor
    elseif gsn_func.boundary_condition == DOWN
        # The "transmission amplitude" transforms like Binc
        transmission_amplitude_conv_factor = ConversionFactors.Binc(s, m, a, omega, gsn_func.mode.lambda)
        # The "incidence amplitude" transforms like Btrans
        incidence_amplitude = ConversionFactors.Btrans(s, m, a, omega, gsn_func.mode.lambda) * gsn_func.incidence_amplitude / transmission_amplitude_conv_factor
        # The "reflection amplitude" transforms like Cinc
        reflection_amplitude = ConversionFactors.Cinc(s, m, a, omega, gsn_func.mode.lambda) * gsn_func.reflection_amplitude / transmission_amplitude_conv_factor
    elseif gsn_func.boundary_condition == OUT
        # The "tranmission amplitude" transforms like Cinc
        transmission_amplitude_conv_factor = ConversionFactors.Cinc(s, m, a, omega, gsn_func.mode.lambda)
        # The "incidence amplitude" transforms like Bref
        incidence_amplitude = ConversionFactors.Bref(s, m, a, omega, gsn_func.mode.lambda) * gsn_func.incidence_amplitude / transmission_amplitude_conv_factor
        # The "reflection amplitude" transformslike Binc
        reflection_amplitude = ConversionFactors.Binc(s, m, a, omega, gsn_func.mode.lambda) * gsn_func.reflection_amplitude / transmission_amplitude_conv_factor
    else
        error("Does not understand the boundary condition applied to the solution")
    end

    converted_solution = Solutions.Teukolsky_radial_function_from_Sasaki_Nakamura_function(
        gsn_func.mode.s, gsn_func.mode.m, gsn_func.mode.a, gsn_func.mode.omega, gsn_func.mode.lambda,
        gsn_func.GSN_solution)
    teuk_func = r -> converted_solution(r)/transmission_amplitude_conv_factor

    return TeukolskyRadialFunction(
        gsn_func.mode,
        gsn_func.boundary_condition,
        data_type(1),
        incidence_amplitude,
        reflection_amplitude,
        missing,
        gsn_func,
        teuk_func,
        UNIT_TEUKOLSKY_TRANS
    )
end

@doc raw"""
    Teukolsky_radial(s::Int, l::Int, m::Int, a, omega, boundary_condition; method="auto", tol=nothing, xm=nothing, N=nothing, sfe=nothing, lfe=nothing)

Compute the Teukolsky function for the mode `(s, l, m, a, omega)` with boundary condition `IN`, `UP`, `OUT` or `DOWN`.
The keywords have the meanings given for `GSN_radial` with explicit `rsin, rsout`. The ODE methods integrate over
`rsin = -50`, `rsout = 1000`, adjusted as described there; at $|a| = 1$ the exact-extremal solver chooses its own bounds.
Negative `a` is handled through the `(m, a) -> (-m, -a)` symmetry, and `omega = 0` returns
the exact static `IN` or `UP` solution.

Return a `TeukolskyRadialFunction`.
"""
function Teukolsky_radial(
    s::Int, l::Int, m::Int, a, omega, boundary_condition; method="auto", xm=nothing, sfe=nothing, lfe=nothing, N=nothing, tol=nothing
)
    _check_radial_options(method, xm)
    if a < zero(a)
        positive = Teukolsky_radial(
            s, l, -m, -a, omega, boundary_condition;
            method, xm, sfe, lfe, N, tol)
        return ISEM._spin_reflect_teukolsky_radial_function(positive, m, a)
    end
    if ExtremalRadial.is_exact_extremal_spin(a) && !_is_static_frequency(omega)
        rsin, rsout = _extremal_default_bounds(s, l, m, a, omega)
        return Teukolsky_radial(
            s, l, m, a, omega, boundary_condition, rsin, rsout;
            method, tolerance=tol === nothing ? Solutions._DEFAULTTOLERANCE : tol)
    elseif !_is_static_frequency(omega) && (_is_isem_method(method) ||
            (_is_horizon_superradiance_frequency(a, m, omega) && boundary_condition == UP))
        return _teukolsky_from_isem(s, l, m, a, omega, boundary_condition; xm=xm, N=N, tol=tol, sfe=sfe, lfe=lfe)
    elseif !_is_static_frequency(omega)
        return Teukolsky_radial(s, l, m, a, omega, boundary_condition,
            _DEFAULT_rsin, _DEFAULT_rsout;
            method, xm, sfe, lfe, N, tol)
    else
        lambda = spin_weighted_spherical_eigenvalue(s, l, m)
        mode = Mode(s, l, m, a, zero(omega), lambda)
        if boundary_condition == IN
            teuk_func = Solutions.solve_static_Rin(s, l, m, a)
        elseif boundary_condition == UP
            teuk_func = Solutions.solve_static_Rup(s, l, m, a)
        else
            error("Does not understand the boundary condition applied to the solution")
        end

        return TeukolskyRadialFunction(
            mode,
            boundary_condition,
            1,
            missing,
            missing,
            missing,
            missing,
            teuk_func,
            UNIT_TEUKOLSKY_TRANS
        )
    end
end

@doc raw"""
    Teukolsky_radial(s::Int, l::Int, m::Int, a, omega; data_type=ComplexF64, ODE_algorithm=AutoVern9(Rosenbrock23(autodiff=false)), tolerance=nothing, tol=nothing, method="auto", xm=nothing, N=nothing, sfe=nothing, lfe=nothing)

Compute the Teukolsky function for a given mode (specified by `s` the spin weight, `l` the harmonic index, `m` the azimuthal index, `a` the Kerr spin parameter, and `omega` the frequency)
with the purely-ingoing boundary condition at the horizon (`IN`) and the purely-outgoing boundary condition at infinity (`UP`).
When `method` is `"auto"`, this overload tries `ISEM` first and falls back to the ODE methods only if ISEM fails and `xm` was not supplied. Explicit `method="ISEM"` is strict.
The keywords are those of the tuple form of `GSN_radial`; `data_type` and `ODE_algorithm` take effect only with `method="linear"` or `"Riccati"`,
except that a wider `data_type` with the ISEM methods promotes the inputs as described there. Arbitrary-precision inputs (e.g. `BigFloat`) are solved by ISEM in their type.
With these two methods, for nonzero `omega` away from the superradiant threshold, `Rin` and `Rup` are computed again from the `rsin`, `rsout`, `rsmp` and expansion orders stored in the `Xin` and `Xup` of that form.
For $|a| < 1$ the ODE methods then adjust `rsin` and `rsout` once more, so for $|a| > 0.9$ or $|\omega| < 0.03$ the integration domain of `Rin` and `Rup` is wider than that of `Xin` and `Xup`.

Return the tuple `(Rin, Rup)` of `TeukolskyRadialFunction`s.
"""
function Teukolsky_radial(s::Int, l::Int, m::Int, a, omega; data_type=Solutions._DEFAULTDATATYPE, ODE_algorithm=Solutions._DEFAULTSOLVER, tolerance=nothing, tol=nothing, method="auto", xm=nothing, sfe=nothing, lfe=nothing, N=nothing)
    _check_radial_options(method, xm)
    a, omega = _promote_isem_inputs(data_type, method, a, omega)
    if a < zero(a)
        positive = Teukolsky_radial(
            s, l, -m, -a, omega;
            data_type, ODE_algorithm, tolerance, tol, method, xm,
            sfe, lfe, N)
        return map(
            f -> ISEM._spin_reflect_teukolsky_radial_function(f, m, a),
            positive)
    end
    requested_tolerance = tol === nothing ? tolerance : tol
    tolerance = requested_tolerance === nothing ?
        Solutions._DEFAULTTOLERANCE : requested_tolerance
    if _is_static_frequency(omega) || _is_horizon_superradiance_frequency(a, m, omega) || _use_isem_method(method)
        Rin = Teukolsky_radial(s, l, m, a, omega, IN; method=method, xm=xm, sfe=sfe, lfe=lfe, N=N, tol=requested_tolerance)
        Rup = Teukolsky_radial(s, l, m, a, omega, UP; method=method, xm=xm, sfe=sfe, lfe=lfe, N=N, tol=requested_tolerance)
        return (Rin, Rup)
    end

    # NOTE This is not the most efficient implementation but ensures self-consistency
    Xin, Xup = GSN_radial(s, l, m, a, omega; data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, method=method)
    Rin = Teukolsky_radial(s, l, m, a, omega, IN, Xin.rsin, Xin.rsout;
        horizon_expansion_order=Xin.horizon_expansion_order,
        infinity_expansion_order=Xin.infinity_expansion_order,
        data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=Xin.rsmp, method=method)
    Rup = Teukolsky_radial(s, l, m, a, omega, UP, Xup.rsin, Xup.rsout;
        horizon_expansion_order=Xup.horizon_expansion_order,
        infinity_expansion_order=Xup.infinity_expansion_order,
        data_type=data_type, ODE_algorithm=ODE_algorithm, tolerance=tolerance, rsmp=Xup.rsmp, method=method)
    return (Rin, Rup)
end

# The power of multiple dispatch
_teukolsky_radial_value(sol, r) = sol(r)[1]
_teukolsky_radial_value(sol::ISEM.RadialFunctions.TeukolskySolution, r) =
    sol.radial_value(r)

function (teuk_func::TeukolskyRadialFunction)(r)
    sol = teuk_func.Teukolsky_solution
    if sol isa ISEM.RadialFunctions.TeukolskySolution
        return sol.radial_value(r)
    end
    return _teukolsky_radial_value(sol, r)
end


include("Inhomogeneous/GridSampling.jl")
include("Inhomogeneous/ConvolutionIntegrals.jl")
include("Inhomogeneous/ModeSummation.jl")
include("Inhomogeneous/ArbitraryPrecisionModes.jl")


struct PointParticleMode
    s::Int # spin weight
    l::Int # harmonic index
    m::Int # azimuthal index
    n::Int # radial index
    k::Int # polar index
    a # Kerr spin parameter
    omega::Union{Real, Complex, Nothing} # absent harmonics have no evaluated frequency
    lambda # SWSH eigenvalue
end

function Base.show(io::IO, ::MIME"text/plain", mode::PointParticleMode)
    print(io, "Mode(s = $(mode.s), l = $(mode.l), m = $(mode.m), n = $(mode.n), k = $(mode.k), a = $(mode.a), omega = $(mode.omega), lambda = $(mode.lambda))")
end

struct GSNPointParticleMode
    mode::PointParticleMode # Information about the mode, where the frequency will be computed from orbital parameters
    amplitude # In GSN formalism
    energy_flux # Identical in both formalisms
    angular_momentum_flux # Identical in both formalisms
    Carter_const_flux # Identical in both formalisms
    trajectory
    Y_solution # The Y solution used to compute the fluxes
    SWSH # The spin-weighted spheroidal harmonics used to compute the fluxes
    method # Method used in computing the convolution integral
end

struct TeukolskyPointParticleMode
    mode::PointParticleMode # Information about the mode, where the frequency will be computed from orbital parameters
    amplitude # In Teukolsky formalism
    energy_flux # Identical in both formalisms
    angular_momentum_flux # Identical in both formalisms
    Carter_const_flux # Identical in both formalisms
    trajectory
    Y_solution # The Y solution used to compute the fluxes
    SWSH # The spin-weighted spheroidal harmonics used to compute the fluxes
    method # Method used in computing the convolution integral
end

struct TeukolskyPointParticleFlux
    a
    p
    e
    x
    orbit_type::Symbol
    infinity_energy_flux
    infinity_angular_momentum_flux
    infinity_carter_constant_flux
    horizon_energy_flux
    horizon_angular_momentum_flux
    horizon_carter_constant_flux
    total_modes::Int
    tolerance
    truncation_floor
    reached::NamedTuple
    cost
    result
end

function _flux_last_shell_energy(result, key::Symbol)
    shell_list = _flux_get(result, key)
    if shell_list === nothing || isempty(shell_list)
        return nothing
    end
    return shell_list[end]
end

function _flux_reached_print_value(flux::TeukolskyPointParticleFlux, key::Symbol, value)
    value !== nothing && return value
    nmax = _flux_get(flux.result, :n_max)
    nmax === nothing && return value

    shell_key = if key == :n_reached_inf
        :infinity_energy_flux_list
    elseif key == :n_reached_hor
        :horizon_energy_flux_list
    else
        return value
    end

    last_shell_energy = _flux_last_shell_energy(flux.result, shell_key)
    if last_shell_energy === nothing
        return "$nmax (hit nmax = $nmax)"
    end
    return "$nmax (hit nmax = $nmax; last shell energy = $last_shell_energy)"
end

function _flux_hit_nmax_relative_energy(flux::TeukolskyPointParticleFlux, reached_key::Symbol, shell_key::Symbol, total_energy)
    haskey(flux.reached, reached_key) || return nothing
    flux.reached[reached_key] === nothing || return nothing
    nmax = _flux_get(flux.result, :n_max)
    nmax === nothing && return nothing

    last_shell_energy = _flux_last_shell_energy(flux.result, shell_key)
    last_shell_energy === nothing && return nothing
    denom = max(abs(total_energy), eps(Float64))
    return abs(last_shell_energy) / denom
end

function _flux_tolerance_print_value(flux::TeukolskyPointParticleFlux)
    nmax = _flux_get(flux.result, :n_max)
    nmax === nothing && return flux.tolerance

    parts = String[]
    rel_inf = _flux_hit_nmax_relative_energy(
        flux, :n_reached_inf, :infinity_energy_flux_list, flux.infinity_energy_flux,
    )
    rel_hor = _flux_hit_nmax_relative_energy(flux, :n_reached_hor, :horizon_energy_flux_list, flux.horizon_energy_flux)

    rel_inf !== nothing && push!(parts, "infinity: $rel_inf")
    rel_hor !== nothing && push!(parts, "horizon: $rel_hor")
    isempty(parts) && return flux.tolerance

    suggested_nmax = max(nmax + 1, ceil(Int, 1.6 * nmax))
    ratios = join(parts, "; ")
    return "$(flux.tolerance) (hit nmax; last-shell relative energy = $ratios; increase nmax manually, e.g. nmax = $suggested_nmax)"
end

_flux_truncation_floor_print_value(flux::TeukolskyPointParticleFlux) = flux.truncation_floor

function Base.show(io::IO, ::MIME"text/plain", teuk_mode::TeukolskyPointParticleMode)
    s = teuk_mode.mode.s
    
    if s == -2
        suffix = "_inf" 
    elseif s == 2
        suffix = "_hor" 
    else
        error("Invalid spin weight s = $s. Teukolsky formalism requires s ∈ {-2, 2}.")
    end

    # Print structured output with frame-specific suffixes
    println(io, "TeukolskyPointParticleMode(")
    print(io, "    mode = "); show(io, "text/plain", teuk_mode.mode); println(io, ",")
    println(io, "    amplitude$suffix = $(teuk_mode.amplitude),")
    println(io, "    energy_flux$suffix = $(teuk_mode.energy_flux),")
    println(io, "    angular_momentum_flux$suffix = $(teuk_mode.angular_momentum_flux),")
    println(io, "    Carter_const_flux$suffix = $(teuk_mode.Carter_const_flux),")
    println(io, "    method = $(teuk_mode.method),")
    print(io, ")")
end

function Base.show(io::IO, ::MIME"text/plain", gsn_mode::GSNPointParticleMode)
    s = gsn_mode.mode.s
    
    if s == -2
        suffix = "_inf" 
    elseif s == 2
        suffix = "_hor" 
    else
        error("Invalid spin weight s = $s. GSN formalism requires s ∈ {-2, 2}.")
    end

    println(io, "GSNPointParticleMode(")
    print(io, "    mode = "); show(io, "text/plain", gsn_mode.mode); println(io, ",")
    println(io, "    amplitude$suffix = $(gsn_mode.amplitude),")
    println(io, "    energy_flux$suffix = $(gsn_mode.energy_flux),")
    println(io, "    angular_momentum_flux$suffix = $(gsn_mode.angular_momentum_flux),")
    println(io, "    Carter_const_flux$suffix = $(gsn_mode.Carter_const_flux),")
    println(io, "    method = $(gsn_mode.method),")
    print(io, ")")
end

function Base.show(io::IO, ::MIME"text/plain", flux::TeukolskyPointParticleFlux)
    println(io, "TeukolskyPointParticleFlux(")
    println(io, "    orbital_parameters(a = $(flux.a), p = $(flux.p), e = $(flux.e), x = $(flux.x)),")
    println(io, "    orbit_type = $(flux.orbit_type),")
    println(io, "    infinity_energy_flux = $(flux.infinity_energy_flux),")
    println(io, "    infinity_angular_momentum_flux = $(flux.infinity_angular_momentum_flux),")
    println(io, "    infinity_carter_constant_flux = $(flux.infinity_carter_constant_flux),")
    println(io, "    horizon_energy_flux = $(flux.horizon_energy_flux),")
    println(io, "    horizon_angular_momentum_flux = $(flux.horizon_angular_momentum_flux),")
    println(io, "    horizon_carter_constant_flux = $(flux.horizon_carter_constant_flux),")
    println(io, "    total_modes = $(flux.total_modes),")
    if haskey(flux.reached, :n_reached_inf) && haskey(flux.reached, :n_reached_hor)
        inf_reached = _flux_reached_print_value(flux, :n_reached_inf, flux.reached[:n_reached_inf])
        hor_reached = _flux_reached_print_value(flux, :n_reached_hor, flux.reached[:n_reached_hor])
        println(io, "    n_reached = (infinity = $inf_reached, horizon = $hor_reached),")
        haskey(flux.reached, :nmax_hit) && println(io, "    lmax_hit = $(flux.reached[:lmax_hit]), kmax_hit = $(flux.reached[:kmax_hit]), nmax_hit = $(flux.reached[:nmax_hit]),")
        if haskey(flux.reached, :convolution_integral)
            println(io, "    convolution_integral = $(flux.reached[:convolution_integral]),")
        end
    elseif haskey(flux.reached, :k_reached_inf) && haskey(flux.reached, :l_reached_inf)
        println(io, "    l_reached = (infinity = $(flux.reached[:l_reached_inf]), horizon = $(flux.reached[:l_reached_hor])),")
        println(io, "    k_reached = (infinity = $(flux.reached[:k_reached_inf]), horizon = $(flux.reached[:k_reached_hor])),")
        println(io, "    lmax_hit = $(flux.reached[:lmax_hit]),")
        println(io, "    kmax_hit = $(flux.reached[:kmax_hit]),")
        haskey(flux.reached, :near_static_zero) && println(io, "    near_static_zero = $(flux.reached[:near_static_zero]),")
        if haskey(flux.reached, :convolution_integral)
            println(io, "    convolution_integral = $(flux.reached[:convolution_integral]),")
        end
    elseif haskey(flux.reached, :l_reached_inf) && haskey(flux.reached, :l_reached_hor)
        println(io, "    l_reached = (infinity = $(flux.reached[:l_reached_inf]), horizon = $(flux.reached[:l_reached_hor])),")
        if haskey(flux.reached, :convolution_integral)
            println(io, "    convolution_integral = $(flux.reached[:convolution_integral]),")
        end
    else
        for key in keys(flux.reached)
            key in (:caps, :failed_modes) && continue
            println(io, "    $key = $(_flux_reached_print_value(flux, key, flux.reached[key])),")
        end
    end
    if haskey(flux.reached, :failed_modes) && (flux.reached[:failed_modes].infinity > 0 || flux.reached[:failed_modes].horizon > 0)
        println(io, "    failed_modes = $(flux.reached[:failed_modes]),")
    end
    if haskey(flux.reached, :caps)
        caps = flux.reached[:caps]
        nmax_text = caps.nmax === nothing ? "" : ", nmax = $(caps.nmax)$(caps.nmax_auto ? " (auto)" : "")"
        println(io, "    caps = (lmax = $(caps.lmax)$(caps.lmax_auto ? " (auto)" : ""), kmax = $(caps.kmax)$(caps.kmax_auto ? " (auto)" : "")$(nmax_text), raises = $(caps.raises)),")
    end
    # Extrapolated tails added to the sums (energy flux), shown only when one was added.
    for (label, key_inf, key_hor) in (("n_tail", :n_tail_infinity, :n_tail_horizon), ("l_tail", :l_tail_infinity, :l_tail_horizon))
        tail_inf = _flux_get(flux.result, key_inf)
        tail_hor = _flux_get(flux.result, key_hor)
        (tail_inf === nothing || tail_hor === nothing) && continue
        (iszero(tail_inf.energy) && iszero(tail_hor.energy)) && continue
        println(io, "    $(label) = (infinity = $(tail_inf.energy + 0.0), horizon = $(tail_hor.energy + 0.0)),")
    end
    println(io, "    tolerance = $(_flux_tolerance_print_value(flux)),")
    println(io, "    truncation_floor = $(_flux_truncation_floor_print_value(flux)),")
    println(io, "    cost = $(flux.cost) seconds,")
    print(io, ")")
end

_flux_get(result, key::Symbol, default=nothing) = hasproperty(result, key) ? getproperty(result, key) : default

# Nearly polar orbits, |x| < SMALL_POLAR_X (x = 0 exactly included), pass within ~|x| of the poles, where the polar
# azimuth turns by pi over a phase interval of width ~|x| and Lz / sin^2(theta) concentrates into a spike of finite
# area. The polar trapezoid cannot resolve that width: at (a, p) = (0, 25), where the flux does not depend on x,
# |x| = 1e-5 is off by 4e-8, 1e-6 by 1e-5 and 1e-8 by a factor 6, and x = 0 (where the spike was dropped) by 2e-5,
# with kmax hits and NaN modes at large p. The fluxes are smooth in x through 0, so these orbits are interpolated
# linearly between x = -SMALL_POLAR_X and +SMALL_POLAR_X, both resolved; the interpolation error is O(SMALL_POLAR_X^2)
# (1.5e-9 relative at (0.9, 8)). The two runs give one result (_small_x_merge): fluxes and tails interpolated, counts
# and cost summed, shells reached the deeper of the two (`nothing`, not converged, if either), flags of either run;
# reached gains small_x_interpolation.
const SMALL_POLAR_X = 1e-4
_small_polar_x(e, x) = abs(x) < SMALL_POLAR_X

function _interpolate_flux_totals(plus, minus, weight_plus)
    mix(key) = weight_plus * getproperty(plus, key) + (1 - weight_plus) * getproperty(minus, key)
    return (
        infinity_energy_flux = mix(:infinity_energy_flux),
        infinity_angular_momentum_flux = mix(:infinity_angular_momentum_flux),
        infinity_carter_constant_flux = mix(:infinity_carter_constant_flux),
        horizon_energy_flux = mix(:horizon_energy_flux),
        horizon_angular_momentum_flux = mix(:horizon_angular_momentum_flux),
        horizon_carter_constant_flux = mix(:horizon_carter_constant_flux),
    )
end

function _polar_bracket_sensitivity(run, x, δ, totals)
    weight_plus = (δ + x) / (2δ)
    plus = run(δ, false)
    minus = plus === nothing ? nothing : run(-δ, false)
    available = plus !== nothing && minus !== nothing
    difference = available ? map(-, _interpolate_flux_totals(plus, minus, weight_plus), totals) : nothing
    return (
        x_minus = -δ, x_plus = δ, weight_plus = weight_plus,
        status = available ? :computed : :unsupported_orbit,
        difference = difference,
        reached = (minus = _flux_get(minus, :reached), plus = _flux_get(plus, :reached)),
        total_modes = _flux_get(minus, :total_modes, 0) + _flux_get(plus, :total_modes, 0),
        cost = _flux_get(minus, :cost, 0.0) + _flux_get(plus, :cost, 0.0),
    )
end

function _small_x_flux(run, a, p, e, x; check_polar_bracket::Bool = false)
    δ = SMALL_POLAR_X
    plus = run(δ, true)
    minus = run(-δ, false)
    (plus === nothing || minus === nothing) && return nothing
    w = (δ + x) / (2δ)
    totals = _interpolate_flux_totals(plus, minus, w)
    interpolation = (x_minus = -δ, x_plus = δ, weight_plus = w, shells_x = δ)
    if check_polar_bracket
        interpolation = merge(interpolation, (bracket_sensitivity = _polar_bracket_sensitivity(run, x, 2δ, totals),))
    end
    return TeukolskyPointParticleFlux(
        a, p, e, x, plus.orbit_type,
        values(totals)...,
        plus.total_modes + minus.total_modes, plus.tolerance, _small_x_merge(w, plus.truncation_floor, minus.truncation_floor),
        merge(_small_x_merge(w, plus.reached, minus.reached), (small_x_interpolation = interpolation,)),
        plus.cost + minus.cost, _small_x_merge(w, plus.result, minus.result))
end

# One value of the two small-x runs (weight w on the x = +SMALL_POLAR_X run), by the name of its field (inherited by
# the entries of a NamedTuple): counts (a name with "modes" or "near_static") summed; a shell reached (a name ending in
# "reached") the larger, or nothing (not converged) if either is; other integers (caps, grids) the larger; flags or-ed;
# floating-point values (fluxes, tails, floors) interpolated; anything else from the x = +SMALL_POLAR_X run.
function _small_x_merge(w, plus::NamedTuple, minus::NamedTuple, name::String = "")
    keys(plus) == keys(minus) || return plus
    inherit(k) = isempty(name) || endswith(String(k), "reached") ? String(k) : name
    return NamedTuple{keys(plus)}(Tuple(_small_x_merge(w, plus[k], minus[k], inherit(k)) for k in keys(plus)))
end
function _small_x_merge(w, plus, minus, name::String = "")
    reached = endswith(name, "reached")
    reached && (plus === nothing || minus === nothing) && return nothing
    plus isa Bool && minus isa Bool && return plus | minus
    if plus isa Integer && minus isa Integer
        return occursin("modes", name) || occursin("near_static", name) ? plus + minus : max(plus, minus)
    end
    plus isa AbstractFloat && minus isa AbstractFloat && return w * plus + (1 - w) * minus
    return plus
end

# Orbit family with KerrGeodesics' own tolerance (1e-12 on e and on |x| - 1), the classification every route uses.
_teukolsky_flux_orbit_type(e, x) = kerr_geo_orbit_shape(e, x)

function _flux_tail_levin_branch_strategy(label::AbstractString, enabled, start_n)
    if enabled === true
        if start_n === nothing
            return "$label: ISEM adaptive trapezoidal for all computed n; tail ISEM adaptive Levin enabled but not triggered"
        end
        return "$label: ISEM adaptive trapezoidal; tail ISEM adaptive Levin from n = $start_n on"
    end
    return "$label: ISEM adaptive trapezoidal for all n; tail ISEM adaptive Levin inactive"
end

function _flux_tail_levin_strategy(enabled, start_n)
    if enabled === true
        if start_n === nothing
            return "ISEM adaptive trapezoidal for all computed n; tail ISEM adaptive Levin enabled but not triggered"
        end
        return "ISEM adaptive trapezoidal; tail ISEM adaptive Levin from n = $start_n on"
    end
    return "ISEM adaptive trapezoidal for all n; tail ISEM adaptive Levin inactive"
end

function _flux_tail_levin_same(result)
    return _flux_get(result, :tail_levin_infinity_enabled) == _flux_get(result, :tail_levin_horizon_enabled) &&
        _flux_get(result, :tail_levin_start_inf) == _flux_get(result, :tail_levin_start_hor)
end

function _teukolsky_flux_convolution_integral_strategy(result, orbit_type::Symbol)
    if orbit_type == :circular
        return "no convolution integral is needed"
    elseif orbit_type == :inclined
        return "ISEM adaptive trapezoidal for all modes"
    end
    if _flux_tail_levin_same(result)
        return _flux_tail_levin_strategy(
            _flux_get(result, :tail_levin_infinity_enabled), _flux_get(result, :tail_levin_start_inf),
        )
    end
    inf = _flux_tail_levin_branch_strategy(
        "infinity",
        _flux_get(result, :tail_levin_infinity_enabled),
        _flux_get(result, :tail_levin_start_inf),
    )
    hor = _flux_tail_levin_branch_strategy(
        "horizon",
        _flux_get(result, :tail_levin_horizon_enabled),
        _flux_get(result, :tail_levin_start_hor),
    )
    return "$inf; $hor"
end

function _teukolsky_flux_convolution_integral_info(result, orbit_type::Symbol)
    strategy = _teukolsky_flux_convolution_integral_strategy(result, orbit_type)
    if orbit_type == :circular || orbit_type == :inclined
        return (strategy = strategy,)
    end
    if _flux_tail_levin_same(result)
        return (
            strategy = strategy, tail_levin_nmin = _flux_get(result, :tail_levin_nmin),
            tail_levin_local_n = _flux_get(result, :tail_levin_local_n),
            tail_levin_max_depth = _flux_get(result, :tail_levin_max_depth),
        )
    end
    return (
        strategy = strategy,
        infinity = (
            tail_levin_enabled = _flux_get(result, :tail_levin_infinity_enabled),
            tail_levin_start_n = _flux_get(result, :tail_levin_start_inf),
        ),
        horizon = (
            tail_levin_enabled = _flux_get(result, :tail_levin_horizon_enabled),
            tail_levin_start_n = _flux_get(result, :tail_levin_start_hor),
        ),
        tail_levin_nmin = _flux_get(result, :tail_levin_nmin),
        tail_levin_local_n = _flux_get(result, :tail_levin_local_n),
        tail_levin_max_depth = _flux_get(result, :tail_levin_max_depth),
    )
end

_teukolsky_flux_caps(result) = (
    lmax = _flux_get(result, :lmax_used), kmax = _flux_get(result, :kmax_used), nmax = _flux_get(result, :nmax_used),
    lmax_auto = _flux_get(result, :lmax_auto, false), kmax_auto = _flux_get(result, :kmax_auto, false),
    nmax_auto = _flux_get(result, :nmax_auto, false), estimate = _flux_get(result, :cap_estimate),
    n_estimate = _flux_get(result, :nmax_estimate), raises = _flux_get(result, :cap_raises, 0),
)

function _teukolsky_flux_reached(result, orbit_type::Symbol)
    reached = _teukolsky_flux_reached_walks(result, orbit_type)
    failed = (infinity = _flux_get(result, :failed_modes_inf, 0), horizon = _flux_get(result, :failed_modes_hor, 0))
    return merge(reached, (failed_modes = failed, caps = _teukolsky_flux_caps(result)))
end

function _teukolsky_flux_reached_walks(result, orbit_type::Symbol)
    if orbit_type == :circular
        return (
            l_reached = _flux_get(result, :l_reached), l_reached_inf = _flux_get(result, :l_reached_inf),
            l_reached_hor = _flux_get(result, :l_reached_hor),
            convolution_integral = _teukolsky_flux_convolution_integral_info(result, orbit_type),
        )
    elseif orbit_type == :inclined
        return (
            l_reached_inf = _flux_get(result, :l_reached_inf), l_reached_hor = _flux_get(result, :l_reached_hor),
            k_reached_inf = _flux_get(result, :k_reached_inf), k_reached_hor = _flux_get(result, :k_reached_hor),
            lmax_hit = _flux_get(result, :lmax_hit_inf, false) || _flux_get(result, :lmax_hit_hor, false),
            kmax_hit = _flux_get(result, :kmax_hit_inf, false) || _flux_get(result, :kmax_hit_hor, false),
            near_static_zero = (infinity = _flux_get(result, :near_static_zero_inf, 0), horizon = _flux_get(result, :near_static_zero_hor, 0)),
            convolution_integral = _teukolsky_flux_convolution_integral_info(result, orbit_type),
        )
    else
        return (
            n_reached_inf = _flux_get(result, :n_reached_inf), n_reached_hor = _flux_get(result, :n_reached_hor),
            lmax_hit = _flux_get(result, :lmax_hit_inf, false) || _flux_get(result, :lmax_hit_hor, false),
            kmax_hit = _flux_get(result, :kmax_hit_inf, false) || _flux_get(result, :kmax_hit_hor, false),
            nmax_hit = _flux_get(result, :nmax_hit_inf, false) || _flux_get(result, :nmax_hit_hor, false),
            near_static_zero = (infinity = _flux_get(result, :near_static_zero_inf, 0), horizon = _flux_get(result, :near_static_zero_hor, 0)),
            convolution_integral = _teukolsky_flux_convolution_integral_info(result, orbit_type),
        )
    end
end


# x = -0.0 is the same polar orbit as x = +0.0; normalize it so that the retrograde branches are not taken.
_pointparticle_float(a, p, e, x) = (Float64(a), Float64(p), Float64(e), iszero(x) ? 0.0 : Float64(x))

# Whether an orbit is given in a floating-point type wider than binary64 (BigFloat, Double64, ...).
function _arbitrary_precision_orbit(a, p, e, x)
    T = promote_type(typeof.((a, p, e, x))...)
    return T <: AbstractFloat && T !== Float64 && T !== Float32 && T !== Float16 && precision(T) > 53
end

"""
    with_pointparticle_submission(f, a, p, e, x; Nmax=2^14, Kmax=2^12, stop_requested=nothing)

Create a submission for the orbit `(a, p, e, x)` and the sampling-grid caps `Nmax`, `Kmax`, call `f(submission)`
and return its result. Mode and flux calls inside `f` that pass `submission=submission` share one read-only
trajectory and sampling geometry, while every mode keeps its own private cache. `f` must wait for every task it
starts that uses the submission (for example `fetch` them) before it returns; the submission is released when `f`
returns or throws, and returned results remain valid. `stop_requested` is an optional zero-argument callback;
when it returns `true` the submission is cancelled (see `cancel_pointparticle_submission!`).
"""
function with_pointparticle_submission(f::Function,a,p,e,x;Nmax::Int=2^14,Kmax::Int=2^12,stop_requested=nothing)
    # The point-particle routes run in Float64; any real input (e.g. an integer or BigFloat 0) is converted.
    a, p, e, x = _pointparticle_float(a, p, e, x)
    ModeSummation.with_public_submission(f,a,p,e,x;Nmax,Kmax,stop_requested)
end
export with_pointparticle_submission

"""
    cancel_pointparticle_submission!(submission; reason="cooperative cancellation")

Cancel `submission`: modes already running finish normally, and every later mode or flux call that passes it throws
`PublicSubmissionCancelled` with `reason` (a running flux summation stops at its next mode). Return `nothing`.
"""
function cancel_pointparticle_submission!(scope;reason="cooperative cancellation")
    ModeSummation.request_submission_cancel!(scope;reason)
end
export cancel_pointparticle_submission!

@doc raw"""
    Teukolsky_pointparticle_flux(a, p, e, x; tol=1e-8, lmax=:auto, nmax=:auto, kmax=:auto, check_polar_bracket=false)

Compute total point-particle fluxes by automatically selecting the mode-summation strategy from the orbit type.
Total point-particle fluxes require a subextremal spin (`abs(a) < 1`).
`tol` is the stopping threshold of the sums, not a guaranteed error bound: a walk over l, m, k or n stops once
`minimum_consecutive` successive modes or shells are below `tol` times the current shell or branch total, and each
mode is refined to a matching accuracy. The flux error is therefore typically a few `tol`; measured against
independent references it reached 1..5 `tol` for orbits very close to the separatrix or the ISSO and for very large
`p`. Where the shells beyond a stop fall off geometrically, their tail is extrapolated and added (the n tail of
eccentric and generic orbits with e >= 0.7, the l tail of circular equatorial orbits); the added amounts are reported
in the result (`n_tail_infinity`, `n_tail_horizon`, `l_tail_infinity`, `l_tail_horizon`).
`lmax=:auto` and `kmax=:auto` estimate the caps before summing: the energy fluxes of the (l, m = l) modes,
l = 2..10, of the equatorial circular orbit at the same spin and radius p/(1+e) (prograde for x >= 0) give the
l falloff, and the cap is the l where the extrapolated tail drops below `tol` times the probe total, plus 3,
clamped to 30..150; `kmax` takes the same value. If a sum still reaches an automatic cap with modes above the
cutoff, the cap is raised by half (at most 150) and the sum repeated, at most twice; the repeated sum evaluates
its modes again, since no per-mode results are kept between modes. An integer keeps that cap fixed. `nmax=:auto` (eccentric and generic orbits) takes
`0.75 (lmax + log(1/tol)) w_p / Omega_r`, clamped to 100..20000, with `w_p` the azimuthal rate at periapsis
`p/(1+e)` and `Omega_r` the radial frequency, and is raised the same way when the n sum reaches it. The caps used
are reported in `reached.caps`.
For eccentric and generic orbits, `tail_levin=nothing` computes every mode with adaptive trapezoidal sampling,
except a mode with `n >= levin_nmin` whose radial phase needs a trapezoidal grid larger than `Nmax`, which switches
to adaptive Levin; `true` forces adaptive Levin from `levin_nmin`, and `false` keeps adaptive trapezoidal sampling. `levin_local_n` controls the local adaptive-Levin
interval count when that path is selected.
`minimum_consecutive` is the number of consecutive shells below the tolerance
required to stop a summation; the default `nothing` uses 5 for circular
equatorial orbits and 2 otherwise.
For generic orbits, `generic_beta=1e-4` raises the per-mode cutoff of the
n != 0 shells to at least `generic_beta * tol * abs(branch_total)`, and
`generic_deep=1e-5` lets an outward l walk stop as soon as one mode is at most
that fraction of its cutoff. Peak-search walks use the plain shell cutoff and
confirmation count, without the tail budget or the deep stop. Setting either
value to zero disables that rule.
The generic l walks of k != 0 branches start at the expected l peak, an m
shell that is still growing does not count towards the stop, and the positive-m
walk only stops more than 5 past the m with the largest shell.
Pass `submission` (see `with_pointparticle_submission`) to reuse the orbit's
sampling geometry across calls.
`mode_parallelism` (default 1, serial) > 1 computes the l walks of an eccentric, inclined or generic sum ahead on the
Julia threads of the process (all of them: start Julia with `--threads` equal to the parallelism wanted): the l walks
of a shell depend on the shell's parameters only, so each is computed as a whole on its own task, the walks of a shell
planned from the reach of the previous shell, and the two boundaries run concurrently; the summation takes the walks
in its serial order and applies the stopping rules, sums and record in that order, so the result equals the serial
one (the n = 0 shell of eccentric and generic orbits and the k = 0 shell of inclined ones, whose cutoffs follow their
running sums, stay serial). Circular equatorial orbits run serially.
`progress = true` prints one line per finished shell. The result's `result.infinity_shells` and `result.horizon_shells`
hold every shell's energy, angular-momentum and Carter-constant fluxes: n shells for eccentric and generic orbits,
k shells (index `k`) for inclined ones.
Nearly polar orbits with `abs(x) < 1e-4` (including `x = 0`) are interpolated linearly between
`x = -1e-4` and `x = 1e-4`, which costs two summations; `reached.small_x_interpolation` records it.
Each endpoint builds its own orbital geometry and honors cancellation of the supplied `submission`.
The shell arrays come from the endpoint `reached.small_x_interpolation.shells_x`.
For these orbits, `check_polar_bracket=true` also computes fluxes at `x = ±2e-4` and stores the signed
differences (wider minus original bracket) and additional diagnostics in `reached.small_x_interpolation.bracket_sensitivity`.
The returned totals still use `x = ±1e-4`. Bracket sensitivity can also reflect mode-summation error.

Return a `TeukolskyPointParticleFlux` with the total energy, angular-momentum and
Carter-constant fluxes at infinity and at the horizon, or `nothing` (with a
warning) when `(a, p, e, x)` is neither a stable bound orbit nor a marginally
stable (critical) bound circular orbit, as classified by KerrGeodesics.
"""
function Teukolsky_pointparticle_flux(a, p, e, x; submission=nothing, tol = 1e-8, lmax = :auto, nmax = :auto, kmax = :auto, minimum_consecutive = nothing, N = 64, N0 = N, K = 16, K0 = K, Nmax = (submission === nothing ? 2^14 : submission.Nmax), Kmax = (submission === nothing ? 2^12 : submission.Kmax), sample_tol = 1e-3, record::Bool = false, record_path = nothing, truncation_floor = 1e-16, mode_abs_floor = truncation_floor, threaded_sampling = false, neg_branch_scale = 0.1, generic_beta = ModeSummation.DEFAULT_GENERIC_BETA, generic_deep = ModeSummation.DEFAULT_GENERIC_DEEP, tail_levin = nothing, tail_levin_infinity = nothing, tail_levin_horizon = nothing, levin_nmin = 50, levin_mode_abs_floor = mode_abs_floor, levin_local_n::Int = ConvolutionIntegrals.DEFAULT_ADAPTIVE_LEVIN_LOCAL_N, levin_max_depth::Int = 8, mode_parallelism::Int = 1, check_polar_bracket::Bool = false, progress::Bool = false, info::Bool = false, stop_requested=nothing)
    # The point-particle routes run in Float64; any real input (e.g. an integer or BigFloat 0) is converted.
    a, p, e, x = _pointparticle_float(a, p, e, x)
    ConvolutionIntegrals._require_subextremal_pointparticle_spin(a)
    if !kerr_geo_orbit_supported(a, p, e, x)
        @warn "The specified parameters do not correspond to a bound orbit." a p e x
        return nothing
    end
    if _small_polar_x(e, x)
        # |x| < SMALL_POLAR_X: interpolate linearly between x = -SMALL_POLAR_X and +SMALL_POLAR_X (see _small_x_flux).
        endpoint_stop_requested = stop_requested
        if submission !== nothing
            scope, _ = ModeSummation.ensure_public_submission(submission, a, p, e, x; Nmax, Kmax, stop_requested)
            # Each endpoint owns its geometry. The callback propagates the parent cancellation and its reason.
            endpoint_stop_requested = () -> ModeSummation.with_submission_operation(Returns(false), scope)
        end
        return _small_x_flux(a, p, e, x; check_polar_bracket) do xs, rec
            submission === nothing || endpoint_stop_requested()
            Teukolsky_pointparticle_flux(a, p, e, xs; submission = nothing, tol, lmax, nmax, kmax, minimum_consecutive, N, N0, K, K0,
                Nmax, Kmax, sample_tol, record = rec && record, record_path, truncation_floor, mode_abs_floor,
                threaded_sampling, neg_branch_scale, generic_beta, generic_deep, tail_levin, tail_levin_infinity, tail_levin_horizon,
                levin_nmin, levin_mode_abs_floor, levin_local_n, levin_max_depth, mode_parallelism, progress, info,
                stop_requested = endpoint_stop_requested)
        end
    end

    orbit_type = _teukolsky_flux_orbit_type(e, x)
    options = ModeSummation.flux_options(; tol, lmax, kmax, nmax, minimum_consecutive, N0, K0, Nmax, Kmax, sample_tol,
        record, record_path, mode_abs_floor, levin_mode_abs_floor, threaded_sampling, neg_branch_scale,
        beta = generic_beta, deep = generic_deep, tail_levin = something(tail_levin, :auto), tail_levin_infinity,
        tail_levin_horizon, levin_nmin, levin_local_n, levin_max_depth, mode_parallelism, progress)
    mode_parallelism > 1 && orbit_type == :circular &&
        @warn "mode_parallelism > 1 does not apply to circular equatorial orbits; this one runs serially." maxlog = 1
    mode_parallelism > Threads.nthreads() &&
        @warn "mode_parallelism = $(mode_parallelism) exceeds the $(Threads.nthreads()) Julia threads; start Julia with --threads=$(mode_parallelism)." maxlog = 1
    t0 = time()
    # `info` is accepted for compatibility and has no effect
    result = orbit_type == :circular ? ModeSummation.circular_mode_summation(a, p; x, submission, stop_requested, options) :
        orbit_type == :eccentric ? ModeSummation.eccentric_mode_summation(a, p, e; x, submission, stop_requested, options) :
        orbit_type == :inclined ? ModeSummation.inclined_mode_summation(a, p, x; submission, stop_requested, options) :
        ModeSummation.generic_mode_summation(a, p, e, x; submission, stop_requested, options)
    cost = time() - t0

    return TeukolskyPointParticleFlux(
        a,
        p,
        e,
        x,
        orbit_type,
        result.infinity_energy_flux,
        result.infinity_angular_momentum_flux,
        result.infinity_carter_constant_flux,
        result.horizon_energy_flux,
        result.horizon_angular_momentum_flux,
        result.horizon_carter_constant_flux,
        result.total_modes,
        _flux_get(result, :tolerance, tol),
        (
            infinity = _flux_get(result, :infinity_truncation_floor, mode_abs_floor),
            horizon = _flux_get(result, :horizon_truncation_floor, mode_abs_floor),
        ),
        _teukolsky_flux_reached(result, orbit_type),
        cost,
        result,
    )
end

# Orbit family of the mode cache for a single-mode call, as the convolution routes classify it.
_pointparticle_cache_family(method, e, x, fallback::Symbol) = kerr_geo_orbit_shape(e, x)

# For ISEM methods with 0 < |e| <= 1e-12 the convolution routes build their own
# e = 0 orbit, so they must not share the submission geometry built for the raw e.
_pointparticle_share_geometry(method, e) =
    !(method in ("auto", "isem_trapezoidal", "isem_levin") &&
        !isequal(e, 0.0) && isapprox(e, 0.0; atol = 1e-12))

@doc raw"""
    Teukolsky_pointparticle_mode(s::Int, l::Int, m::Int, n::Int, k::Int, a, p, e, x; method="auto", N=-1, K=-1, Nmax=2^12, Kmax=2^9, tol=nothing, sample_tol=1e-3, max_flux=1.0, truncation_floor=1e-16, threaded_sampling=false, levin_max_depth=8, submission=nothing, stop_requested=nothing)

Compute the amplitude of the inhomogeneous Teukolsky solution _at infinity_ (for `s = -2`) and _at the horizon_ (for `s = +2`) due to a point particle on a generic timelike bound orbit around a Kerr black hole,
with a spin parameter of `a`, for a given mode (specified by `s` the spin weight, `l` the harmonic index, `m` the azimuthal index, `n` the radial index and `k` the polar index).
The orbit is specified by `p` the semi-latus rectum, `e` the eccentricity and `x` the inclination parameter ($x \equiv \cos \theta_{\mathrm{inc}}$).

It also computes the energy, angular momentum and Carter constant fluxes at infinity (for `s = -2`) or into the horizon (for `s = +2`). These fluxes are formalism-independent.
Radiative modes require a subextremal spin (`abs(a) < 1`). Modes at zero frequency at infinity or at the
superradiant threshold at the horizon return zero amplitude and fluxes, including with arbitrary-precision inputs.

The numerical method to compute the convolution integral is specified by `method` (default: `auto`).
Use `method = "isem_trapezoidal"` for the ISEM trapezoidal path and `method = "isem_levin"` for the ISEM Levin path.
Both ISEM convolution paths use `ISEM` for their homogeneous radial input.
`N` and `K` are the starting sizes of the radial and polar sampling grids (uniform grids for the trapezoidal paths, Chebyshev nodes for the Levin paths);
`N, K ≤ 0` select the defaults, `N = 256` and `K = 64` (`K = 32` for the Levin paths). `N`, `K`, `Nmax` and `Kmax` must be powers of 2.
`tol = nothing` means `1e-8` for a binary64 orbit and the arbitrary-precision route's own default for a wider one.
The arbitrary-precision route uses interior polar nodes at `x = 0`. The sign of zero selects the one-sided
orbital frequency and Carter average. For the same mode on both sides, use `k_minus = k_plus + 2m`.
The ISEM trapezoidal path doubles the grid, up to `Nmax` and `Kmax`, until the relative change of the energy flux between successive grids is at most `min(sample_tol, 3*sqrt(tol))`,
or the flux falls below `truncation_floor`. `max_flux` is the flux scale of this test: a mode whose energy flux exceeds it must converge more tightly
(the total-flux summation passes an estimate of the total flux). `threaded_sampling = true` samples the radial function and the harmonic over the grid with multiple threads.
For adaptive ISEM Levin, `levin_max_depth` controls the maximum bisection depth; `Nmax` and `Kmax` are the grid caps of the ISEM trapezoidal path and of the non-adaptive ISEM Levin path.
Pass `submission` (see `with_pointparticle_submission`, which also describes `stop_requested`) to reuse the orbit's sampling geometry across calls; `Nmax` and `Kmax` then default to, and must equal, the submission's.

For arbitrary-precision orbits, including `BigFloat` and `Double64`, the solver always uses adaptive
trapezoidal quadrature. The `method` keyword is ignored and its value is never validated. The
`stop_requested` callback is never called, so it cannot cancel the computation. These limitations
also apply to `GSN_pointparticle_mode`.

Return a `TeukolskyPointParticleMode` holding the mode information, the Teukolsky amplitude, the three fluxes,
the trajectory, the Y solution, the spin-weighted spheroidal harmonic and the method settings used.
"""
function Teukolsky_pointparticle_mode(s::Int, l::Int, m::Int, n::Int, k::Int, a, p, e, x; method="auto", submission=nothing, N::Int=-1, K::Int=-1, Nmax::Int = (submission === nothing ? 2^12 : submission.Nmax), Kmax::Int = (submission === nothing ? 2^9 : submission.Kmax), tol = nothing, sample_tol::Float64 = 1e-3, max_flux = 1.0, truncation_floor::Float64 = 1e-16, mode_abs_floor::Float64 = truncation_floor, threaded_sampling::Bool = false, levin_max_depth::Int = 8, stop_requested=nothing)
    # A non-binary64 floating-point orbit (BigFloat, Double64) takes the arbitrary-precision route
    # (ArbitraryPrecisionModes); the binary64 routes take any other real input converted to Float64.
    if _arbitrary_precision_orbit(a, p, e, x)
        # A submission holds binary64 geometry and caches; an equal BigFloat orbit would match it.
        submission === nothing || throw(ArgumentError("Teukolsky_pointparticle_mode: an arbitrary-precision orbit " *
            "cannot use a submission (its geometry and caches are binary64)."))
        T = promote_type(typeof.((a, p, e, x))...)
        r = ArbitraryPrecisionModes.arbitrary_precision_pointparticle_mode(s, l, m, n, k, T(a), T(p), T(e), T(x);
            tol = tol)
        return TeukolskyPointParticleMode(PointParticleMode(s, l, m, n, k, T(a), r.omega, r.lambda), r.amplitude,
            r.energy_flux, r.angular_momentum_flux, r.carter_constant_flux, r.orbit, r.Y_solution, r.SWSH,
            (method = "arbitrary_precision_trapezoidal", radial_method = "ISEM arbitrary precision", N = r.N, K = r.K,
                change = r.change, roundoff = r.roundoff))
    end
    a, p, e, x = _pointparticle_float(a, p, e, x)
    tol = something(tol, 1e-8)
    method = lowercase(String(method))
    if method == "auto"
        method = "isem_trapezoidal"
    end

    if method == "isem_trapezoidal"
        N = N <= 0 ? 256 : N
        K = K <= 0 ? 64 : K
    elseif method == "isem_levin"
        N = N <= 0 ? 256 : N
        K = K <= 0 ? 32 : K
    else
        throw(ArgumentError("unsupported method \"$method\": the supported methods are \"auto\", " *
            "\"isem_trapezoidal\" and \"isem_levin\" (the ODE-based \"trapezoidal\" and \"levin\" were removed in 0.10)"))
    end

    scope, owned = ModeSummation.ensure_public_submission(submission, a, p, e, x;
        Nmax=Nmax, Kmax=Kmax, stop_requested=stop_requested)
    return ModeSummation._with_public_scope(scope, owned) do
      output = nothing
      Y_mode = nothing
      try
        output = ModeSummation.with_submission_operation(scope) do
          cache_family = _pointparticle_cache_family(method, e, x, scope.family)
          share_geometry = _pointparticle_share_geometry(method, e)
          ModeSummation.with_submission_mode(scope; mode=(s,l,m,n,k), family=cache_family, share_geometry=share_geometry) do cache
        if method == "isem_trapezoidal"
            output = ConvolutionIntegrals.convolution_integral_trapezoidal_isem(a, p, e, x, s, l, m, n, k; N=N, K=K, Nmax=Nmax, Kmax=Kmax, tol=tol, sample_tol=sample_tol, max_flux=max_flux, mode_abs_floor=mode_abs_floor, threaded_sampling=threaded_sampling, cache=cache, trajectory=ModeSummation.submission_orbit!(scope))
        elseif method == "isem_levin"
            output = ConvolutionIntegrals.convolution_integral_levin_isem(a, p, e, x, s, l, m, n, k; N=N, K=K, Nmax=Nmax, Kmax=Kmax, tol=tol, sample_tol=sample_tol, max_flux=max_flux, mode_abs_floor=mode_abs_floor, threaded_sampling=threaded_sampling, adaptive_max_depth=levin_max_depth, cache=cache, trajectory=ModeSummation.submission_orbit!(scope))
        end
            output
          end
        end

    Y_mode = _pointparticle_output_mode(output["YSolution"], s, l, m, a, output["omega"])
    return TeukolskyPointParticleMode(
            PointParticleMode(s, l, m, n, k, a, output["omega"], Y_mode.lambda),
            output["Amplitude"],
            output["EnergyFlux"],
            output["AngularMomentumFlux"],
            output["CarterConstantFlux"],
            output["Trajectory"],
            output["YSolution"],
            output["SWSH"],
            (method=method, radial_method="ISEM",
                radial_sfe=output["omega"] === nothing ? nothing :
                    ConvolutionIntegrals._inhomogeneous_small_frequency_expansion_control(l, a, output["omega"]), N=N, K=K,
                truncation_floor=mode_abs_floor)
        )
      finally
        # Inner do-block assignments can box this partial result. Release only
        # these local references on return/error; rich API objects stay intact.
        output = nothing
        Y_mode = nothing
      end
    end
end

function _pointparticle_output_mode(Y_solution, s, l, m, a, omega)
    if hasproperty(Y_solution, :mode)
        return Y_solution.mode
    elseif Y_solution isa AbstractDict
        if haskey(Y_solution, :mode)
            return Y_solution[:mode]
        elseif haskey(Y_solution, "mode")
            return Y_solution["mode"]
        elseif haskey(Y_solution, :params)
            return Y_solution[:params]
        elseif haskey(Y_solution, "params")
            return Y_solution["params"]
        end
    elseif Y_solution === nothing
        lambda = omega === nothing ? missing :
            _swsh_eigenvalue(s, l, m, a * omega)
        return (s = s, l = l, m = m, a = a, omega = omega, lambda = lambda)
    end
    error("Could not extract mode from YSolution output.")
end

@doc raw"""
    GSN_pointparticle_mode(s::Int, l::Int, m::Int, n::Int, k::Int, a, p, e, x; method="auto", N=-1, K=-1, Nmax=2^12, Kmax=2^9, tol=nothing, sample_tol=1e-3, max_flux=1.0, truncation_floor=1e-16, threaded_sampling=false, levin_max_depth=8, submission=nothing, stop_requested=nothing)

Compute the amplitude of the inhomogeneous GSN solution _at infinity_ (for `s = -2`) and _at the horizon_ (for `s = +2`) due to a point particle on a generic timelike bound orbit around a Kerr black hole,
with a spin parameter of `a`, for a given mode (specified by `s` the spin weight, `l` the harmonic index, `m` the azimuthal index, `n` the radial index and `k` the polar index).
The orbit is specified by `p` the semi-latus rectum, `e` the eccentricity and `x` the inclination parameter ($x \equiv \cos \theta_{\mathrm{inc}}$).

It also computes the energy, angular momentum and Carter constant fluxes at infinity (for `s = -2`) or into the horizon (for `s = +2`). These fluxes are formalism-independent.

The numerical method to compute the convolution integral is specified by `method` (default: `auto`).
Use `method = "isem_trapezoidal"` for the ISEM trapezoidal path and `method = "isem_levin"` for the ISEM Levin path.
Both ISEM convolution paths use `ISEM` for their homogeneous radial input.
`N` and `K` are the starting sizes of the radial and polar sampling grids (uniform grids for the trapezoidal paths, Chebyshev nodes for the Levin paths);
`N, K ≤ 0` select the defaults. `N`, `K`, `Nmax` and `Kmax` must be powers of 2.
The other keywords are those of `Teukolsky_pointparticle_mode`.

Return a `GSNPointParticleMode`, whose amplitude is the Teukolsky amplitude divided by the GSN-to-Teukolsky
transmission conversion factor (`Btrans` for `s = +2`, `Ctrans` for `s = -2`).
"""
function GSN_pointparticle_mode(s::Int, l::Int, m::Int, n::Int, k::Int, a, p, e, x; method="auto", submission=nothing, N::Int=-1, K::Int=-1, Nmax::Int = (submission === nothing ? 2^12 : submission.Nmax), Kmax::Int = (submission === nothing ? 2^9 : submission.Kmax), tol = nothing, sample_tol::Float64 = 1e-3, max_flux = 1.0, truncation_floor::Float64 = 1e-16, mode_abs_floor::Float64 = truncation_floor, threaded_sampling::Bool = false, levin_max_depth::Int = 8, stop_requested=nothing)
    Teukolsky_mode = Teukolsky_pointparticle_mode(s, l, m, n, k, a, p, e, x; method=method, N=N, K=K, Nmax=Nmax, Kmax=Kmax, tol=tol, sample_tol=sample_tol, max_flux=max_flux, truncation_floor=truncation_floor, mode_abs_floor=mode_abs_floor, threaded_sampling=threaded_sampling, levin_max_depth=levin_max_depth, submission=submission, stop_requested=stop_requested)
    mode = Teukolsky_mode.mode
    if iszero(Teukolsky_mode.amplitude)
        T_to_SN = one(Teukolsky_mode.amplitude)
    elseif s == 2
        T_to_SN = ConversionFactors.Btrans(s, m, mode.a, mode.omega, mode.lambda)
    elseif s == -2
        T_to_SN = ConversionFactors.Ctrans(s, m, mode.a, mode.omega, mode.lambda)
    end
    return GSNPointParticleMode(
        mode,
        Teukolsky_mode.amplitude / T_to_SN,
        Teukolsky_mode.energy_flux,
        Teukolsky_mode.angular_momentum_flux,
        Teukolsky_mode.Carter_const_flux,
        Teukolsky_mode.trajectory,
        Teukolsky_mode.Y_solution,
        Teukolsky_mode.SWSH,
        Teukolsky_mode.method
    )
end

include("QNM/QNM.jl")
using .QNM
export QNMMode, QNMBranch, QNMResult,
    QNMExtremal,
    QNMPairResult
export ordinary, mirror, Ordinary, Mirror
export LeaverResult, ISEMValidationResult, ExcitationFactorResult
export qnm_frequency, qnm_sequence, validate_qnm_with_isem
export qnm_excitation_factor, qnm, qnm_pair
export angular_A_to_lambda, lambda_to_angular_A

# Precompile the common calls: Y_radial IN and UP at an ordinary point, at a low (MST) frequency and at a negative
# frequency, Y_solution, Teukolsky_radial, GSN_radial and a detailed qnm.
@setup_workload begin
    @compile_workload begin
        for (s, bc) in ((-2, IN), (2, UP)), omega in (0.5, 0.01, -0.5)
            Y_radial(s, 2, 2, 0.7, omega, bc).Y_solution(6.0)
        end
        Teukolsky_radial(-2, 2, 2, 0.7, 0.5, IN)(6.0)
        GSN_radial(-2, 2, 2, 0.7, 0.5, IN)(6.0)
        # A detailed QNM: frequency, radial observables and excitation factor.
        qnm(0.68, -2, 2, 2, 0)
    end
end

end
