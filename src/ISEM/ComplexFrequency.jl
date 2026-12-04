module ComplexFrequency
using ...Errors: absorbable
using ...GeneralizedSasakiNakamura: IN, UP, Mode, GSNRadialFunction, TeukolskyRadialFunction, UNIT_GSN_TRANS, UNIT_TEUKOLSKY_TRANS

using Logging: NullLogger, with_logger
import Logging
using StaticArrays: SVector
using ...Coordinates: r_from_rstar, rstar_from_r
using ...ConversionFactors
using ...Solutions: Teukolsky_radial_function_from_Sasaki_Nakamura_function_conversion_matrix
import ..Parameters: _with
using ..Parameters:
    GSNParameters,
    _binary64_compatible,
    _require_binary64_input,
    gsn_parameters,
    gsn_controls
import ..ArbitraryPrecisionRoute
using ..ArbitraryPrecisionRoute: HorizonContinuation, arbitrary_precision_route
using ..CoefficientTables: gsn_coefficients
using ..ComplexRational:
    ComplexRationalEvaluator,
    _compact_r,
    _compact_x,
    _horizon_anchor!,
    _horizon_resonance_data,
    _horizon_resonant_order,
    complex_rational_build,
    complex_rational_state_r,
    complex_rational_states_r,
    complex_up_horizon_in_candidate,
    complex_up_initial_match_candidates,
    complex_offpole_match_plateau_candidate
import ..Matching:
    ConjugatedRoute,
    amplitude_errors,
    radial_route,
    match_route,
    route_state,
    route_patch_count
import ..ManoSuzukiTakasugiInfinity:
    mano_suzuki_takasugi_physical_amplitudes,
    mano_suzuki_takasugi_physical_plan,
    mano_suzuki_takasugi_physical_state,
    negative_imaginary_axis_strength_fast
import ..RadialFunctions:
    _teukolsky_horizon_components,
    TeukolskyTwoWave,
    TWO_WAVE_RADII,
    _damped_two_wave_components,
    TeukolskyRadialEvaluator,
    TeukolskySolution,
    _teukolsky_converter,
    dx_drstar,
    gsn_radial_function,
    teukolsky_radial_function,
    route_teukolsky_solution,
    y_branch_supported,
    y_radial_function,
    route_y_solution
using ..RadialFunctions.NearHorizonTeukolsky:
    TeukolskyInwardChain, teukolsky_taylor_chain_inward, teukolsky_taylor_state
using ..ComplexPathAmplitudes: _infinity_in_coefficients, _infinity_out_coefficients, _infinity_in_component

export ComplexParameters, ComplexControls
export ComplexContour, ComplexRoutePlan, ComplexRoute
export ComplexManoSuzukiTakasugiEvaluator
export complex_parameters, complex_controls
export complex_contour_parameters
export complex_route
export complex_gsn_solution_rstar, complex_gsn_radial_function

# Mode data of a complex-frequency route, (s, l, m, a, omega, lambda), with the derived
# kappa = sqrt(1 - a^2), rplus, rminus, omega_horizon = a / (2 rplus), epsilon = 2 omega,
# tau = (epsilon - m a) / kappa, p = omega - m omega_horizon and the unit phase
# z = omega / |omega|; built by `complex_parameters`.
struct ComplexParameters
    s::Int
    l::Int
    m::Int
    a::Float64
    omega::ComplexF64
    lambda::ComplexF64
    kappa::Float64
    rplus::Float64
    rminus::Float64
    omega_horizon::Float64
    epsilon::ComplexF64
    tau::ComplexF64
    p::ComplexF64
    z::ComplexF64
end

# Optional overrides of a complex-frequency route (`nothing` leaves the choice to the
# backend); built by `complex_controls`.
struct ComplexControls
    xm::Union{Nothing,Float64}
    rhom::Union{Nothing,Float64}
    N::Union{Nothing,Int}
    tolerance::Union{Nothing,Float64}
    small_frequency_expansion::Union{Nothing,Bool}
    large_frequency_expansion::Union{Nothing,Bool}
end

# Straight-ray contour x = dxdrho * rho of the P-equation backend, with both ray
# directions equal to dxdrho; built by `complex_contour_parameters`.
struct ComplexContour
    omega::ComplexF64
    p::ComplexF64
    z::ComplexF64
    dxdrho::ComplexF64
    infinity_direction::ComplexF64
    horizon_direction::ComplexF64
    rho_match::Float64
    ray_angle::Float64
end

# Summary of a built route: contour, matching record, resolved controls, amplitudes
# (GSN and Teukolsky normalization with the conversion factors) and total patch count.
struct ComplexRoutePlan{C,M,K,A}
    contour::C
    matching::M
    controls::K
    amplitudes::A
    patch_count::Int
end

# Real-axis state evaluators, callable as rstar -> (X, dX/drstar, error) or on a vector
# of rstar: from the P-equation solution through the P-to-GSN coefficients
# (ComplexStateEvaluator), from a real-axis GSN match (ComplexSmallFrequencyExpansionEvaluator) and from the
# physical MST plan (ComplexManoSuzukiTakasugiEvaluator).
struct ComplexStateEvaluator{P,F,C,T}
    params::P
    p_solution::F
    coefficients::C
    scale::T
end

struct ComplexSmallFrequencyExpansionEvaluator{R,P}
    route::R
    params::P
end

struct ComplexManoSuzukiTakasugiEvaluator{P,M}
    params::P
    plan::M
end

struct InwardInfinityWave
    primary::TeukolskyInwardChain
    confirmation::TeukolskyInwardChain
    error::Float64
end

struct ComplexTwoWaveEvaluator{E,W}
    inner::E
    waves::W
    amplitude_errors::Tuple{Float64,Float64}
    rstar_min::Float64
    r_min::Float64
    inward::Ref{Union{Nothing,Missing,InwardInfinityWave}}
    inward_lock::ReentrantLock
end

const UP_HORIZON_PRECISION = 160

struct UPHorizonContinuation
    params::GSNParameters{BigFloat,Complex{BigFloat}}
    primary::NTuple{2,HorizonContinuation{BigFloat,Complex{BigFloat}}}
    confirmation::NTuple{2,HorizonContinuation{BigFloat,Complex{BigFloat}}}
end

struct ComplexUPHorizonEvaluator{E}
    inner::E
    r_max::Float64
    continuation::Ref{Union{Nothing,Missing,UPHorizonContinuation}}
    continuation_lock::ReentrantLock
end

# A complex-frequency solution: mode parameters, requested controls, state
# evaluator on the real axis, backend metadata, route plan, and the GSN and
# Teukolsky amplitudes in unit-GSN-transmission normalization.
struct ComplexRoute{P,C,F,E,M,Q,T}
    branch::Symbol
    params::P
    controls::C
    p_solution::F
    state_evaluator::E
    metadata::M
    plan::Q
    transmission::T
    incidence::T
    reflection::T
    teukolsky_transmission::T
    teukolsky_incidence::T
    teukolsky_reflection::T
end

# `route` (or a plan) with the given fields replaced (the other fields shared).
_with(route::ComplexRoute; kwargs...) =
    ComplexRoute((haskey(kwargs, f) ? kwargs[f] : getfield(route, f) for f in fieldnames(ComplexRoute))...)
_with(plan::ComplexRoutePlan; kwargs...) =
    ComplexRoutePlan((haskey(kwargs, f) ? kwargs[f] : getfield(plan, f) for f in fieldnames(ComplexRoutePlan))...)

_finite_complex(value) = isfinite(real(value)) && isfinite(imag(value))
_optional_float(value) = value === nothing ? nothing : Float64(value)
_optional_int(value) = value === nothing ? nothing : Int(value)
_optional_bool(value) = value === nothing ? nothing : Bool(value)

const _RATIONAL_STEP_LIMIT_ERROR =
    "two-ray coordinate path exceeded step limit."
const _RATIONAL_ORDINARY_Q0_ERROR =
    "noninvertible q0 in ISEM GSN ordinary P/Q recurrence"
const _RATIONAL_PATCH_LIMIT_ERROR =
    "complex rational patch limit reached"
const _RATIONAL_INFINITY_STEP_ERROR =
    "infinity path propagation failed:"
const _RATIONAL_INFINITY_CERTIFICATE_ERROR =
    "no certified two-ray infinity path;"
const _P_ROUTE_NAN_AMPLITUDE_ERROR =
    "P-equation route returned NaN Teukolsky amplitudes"

# Symbol naming the rational build failure that allows the P-equation
# fallback, or `nothing` for any other error.
@inline function _rational_build_fallback_trigger(error)
    error isa ErrorException || return nothing
    error.msg == _RATIONAL_STEP_LIMIT_ERROR &&
        return :two_ray_coordinate_step_limit
    occursin(_RATIONAL_ORDINARY_Q0_ERROR, error.msg) &&
        return :ordinary_q0_degeneracy
    occursin(_RATIONAL_PATCH_LIMIT_ERROR, error.msg) &&
        return :complex_rational_patch_limit
    startswith(error.msg, _RATIONAL_INFINITY_STEP_ERROR) &&
        return :infinity_path_step_failure
    startswith(error.msg, _RATIONAL_INFINITY_CERTIFICATE_ERROR) &&
        return :infinity_path_certificate_failure
    return nothing
end

"""
    complex_controls(; xm, rhom, N, tol, small_frequency_expansion, large_frequency_expansion)

Optional controls for `complex_route`; `nothing` leaves a control to
the backend. Requires `N >= 10` and positive `rhom` and `tol` when given.
"""
function complex_controls(;
    xm=nothing,
    rhom=nothing,
    N=nothing,
    tol=nothing,
    small_frequency_expansion=nothing,
    large_frequency_expansion=nothing,
)
    controls = ComplexControls(
        _optional_float(xm), _optional_float(rhom), _optional_int(N), _optional_float(tol),
        _optional_bool(small_frequency_expansion), _optional_bool(large_frequency_expansion),
    )
    controls.N !== nothing && controls.N < 10 &&
        throw(ArgumentError("complex-frequency expansion order N must be at least 10."))
    controls.rhom !== nothing && controls.rhom <= 0 &&
        throw(ArgumentError("complex-frequency contour matching radius rhom must be positive."))
    controls.tolerance !== nothing && controls.tolerance <= 0 &&
        throw(ArgumentError("complex-frequency tolerance must be positive."))
    return controls
end

function _validate_mode(s::Int, l::Int, m::Int, a, omega)
    s in -2:2 || throw(DomainError(s, "ISEM complex GSN supports s = -2,-1,0,1,2."))
    l >= max(abs(s), abs(m)) ||
        throw(DomainError((s, l, m), "Require l >= max(abs(s), abs(m))."))
    _require_binary64_input("a", a)
    isreal(a) || throw(ArgumentError("Kerr spin a must be real."))
    af = Float64(real(a))
    isfinite(af) && abs(af) < 1 ||
        throw(DomainError(a, "The ISEM complex backend requires finite abs(a) < 1."))
    _require_binary64_input("omega", omega)
    omegac = ComplexF64(omega)
    _finite_complex(omegac) || throw(ArgumentError("omega must be finite."))
    iszero(omegac) && throw(DomainError(omega, "omega = 0 is excluded from the complex-frequency route."))
    iszero(imag(omegac)) &&
        throw(ArgumentError("complex_route requires nonzero imag(omega); use the real-frequency route otherwise."))
    return af, omegac
end

"""
    complex_parameters(s, l, m, a, omega, lambda)

Validated mode parameters and derived Kerr quantities (horizons, horizon
frequency, `p = omega - m*Omega_H`) for a complex-frequency route.
"""
function complex_parameters(s::Int, l::Int, m::Int, a, omega, lambda)
    af, omegac = _validate_mode(s, l, m, a, omega)
    _require_binary64_input("lambda", lambda)
    lambdac = ComplexF64(lambda)
    _finite_complex(lambdac) || throw(ArgumentError("lambda must be finite."))
    kappa = sqrt((1 - af) * (1 + af))
    rplus = 1 + kappa
    rminus = 1 - kappa
    omega_horizon = af / (2 * rplus)
    epsilon = 2 * omegac
    tau = (epsilon - m * af) / kappa
    p = omegac - m * omega_horizon
    z = omegac / abs(omegac)
    return ComplexParameters(s, l, m, af, omegac, lambdac, kappa, rplus, rminus, omega_horizon, epsilon, tau, p, z)
end

"""
    complex_contour_parameters(params; rho_match=1.0)

Straight complex contour x = dxdrho*rho used by the P-equation backend, with
`dxdrho = -conj(omega)/|omega|` and matching radius `rho_match`.
"""
function complex_contour_parameters(params::ComplexParameters; rho_match=1.0)
    rho = Float64(rho_match)
    isfinite(rho) && rho > 0 ||
        throw(ArgumentError("complex contour matching radius must be finite and positive."))
    dxdrho = -inv(params.z)
    return ComplexContour(params.omega, params.p, params.z, dxdrho, dxdrho, dxdrho, rho, angle(dxdrho))
end

function _isem_module()
    return parentmodule(@__MODULE__)
end


function _matching_transformation_module()
    return getfield(_isem_module(), :TeukolskyTransformation)
end

function _normalize_branch(branch)
    branch === :IN && return :IN
    branch === :UP && return :UP
    branch == IN && return :IN
    branch == UP && return :UP
    throw(ArgumentError("ISEM complex route supports only IN and UP."))
end

function _boundary_condition(branch::Symbol)
    return branch === :IN ? IN : branch === :UP ? UP : throw(ArgumentError("branch must be :IN or :UP"))
end

_metadata_value(metadata, name::Symbol, default) =
    metadata !== missing && hasproperty(metadata, name) ? getproperty(metadata, name) : default

function _resolved_controls(metadata, requested::ComplexControls)
    return (
        xm = _metadata_value(metadata, :control_xm, requested.xm), rhom = _metadata_value(metadata, :rhom,
        _metadata_value(metadata, :control_rhom, requested.rhom)),
        N = _metadata_value(metadata, :control_N, requested.N),
        tolerance = _metadata_value(metadata, :control_tol, requested.tolerance),
        small_frequency_expansion = _metadata_value(metadata, :control_small_frequency_expansion, requested.small_frequency_expansion),
        large_frequency_expansion = _metadata_value(metadata, :control_large_frequency_expansion, requested.large_frequency_expansion),
        rescue_source = _metadata_value(metadata, :control_rescue_source, missing),
    )
end

function _patch_count(metadata)
    names = (:horizon_in_patch_count, :horizon_out_patch_count, :infinity_in_patch_count, :infinity_out_patch_count,)
    return sum(Int(_metadata_value(metadata, name, 0)) for name in names)
end

function _amplitude_factors(params::ComplexParameters, branch::Symbol)
    p = params
    if branch == :IN
        return (
            transmission = ConversionFactors.Btrans(p.s, p.m, p.a, p.omega, p.lambda),
            incidence = ConversionFactors.Binc(p.s, p.m, p.a, p.omega, p.lambda),
            reflection = ConversionFactors.Bref(p.s, p.m, p.a, p.omega, p.lambda),
        )
    end
    return (
        transmission = ConversionFactors.Ctrans(p.s, p.m, p.a, p.omega, p.lambda),
        incidence = ConversionFactors.Cinc(p.s, p.m, p.a, p.omega, p.lambda),
        reflection = ConversionFactors.Cref(p.s, p.m, p.a, p.omega, p.lambda),
    )
end

function _p_to_gsn_coefficients(params::ComplexParameters)
    p = params
    matrix_function = r -> Teukolsky_radial_function_from_Sasaki_Nakamura_function_conversion_matrix(
        p.s, p.m, p.a, p.omega, p.lambda, r,
    )
    tt = _matching_transformation_module()
    return getfield(tt, :P_to_GSN_coefficients_from_matrix)(matrix_function, p.s, p.m, p.a, p.omega, p.lambda)
end

function _state_at_r(evaluator::ComplexStateEvaluator, r::Real)
    p = evaluator.params
    rf = Float64(r)
    isfinite(rf) && rf > p.rplus ||
        throw(DomainError(r, "real-axis ISEM complex evaluation requires r > r_plus."))
    x = (p.rplus - rf) / (2 * p.kappa)
    P, Px, _, error = evaluator.p_solution(x)
    A0, A1, B0, B1 = evaluator.coefficients(rf)
    X = evaluator.scale * (A0 * P + A1 * Px)
    dXdrstar = evaluator.scale * (B0 * P + B1 * Px)
    return (X=ComplexF64(X), dXdrstar=ComplexF64(dXdrstar), error=Float64(error))
end

function _state_at_r(evaluator::ComplexRationalEvaluator, r::Real)
    return complex_rational_state_r(evaluator, r)
end

function _state_at_r(evaluator::ComplexSmallFrequencyExpansionEvaluator, r::Real)
    p = evaluator.params
    rf = Float64(r)
    isfinite(rf) && rf > p.rplus ||
        throw(DomainError(
            r, "real-axis ISEM complex evaluation requires r > r_plus."))
    x = (rf - p.rplus) / (rf - p.rminus)
    state = route_state(evaluator.route, x)
    dxdrstar = p.kappa * (x - 1.0)^2 * x /
        (p.kappa + (x - 1.0)^2 + 2 * p.kappa^2 * x -
         p.kappa * x^2)
    return (X=ComplexF64(state.X), dXdrstar=ComplexF64(state.dXdx * dxdrstar), error=0.0,)
end

function _state_at_r(evaluator::ComplexManoSuzukiTakasugiEvaluator, r::Real)
    p = evaluator.params
    rf = Float64(r)
    isfinite(rf) && rf > p.rplus ||
        throw(DomainError(
            r, "real-axis ISEM complex evaluation requires r > r_plus."))
    x = (rf - p.rplus) / (rf - p.rminus)
    state = mano_suzuki_takasugi_physical_state(evaluator.plan, x)
    dxdrstar = p.kappa * (x - 1.0)^2 * x /
        (p.kappa + (x - 1.0)^2 + 2 * p.kappa^2 * x -
         p.kappa * x^2)
    return (X=ComplexF64(state.X), dXdrstar=ComplexF64(state.dXdx * dxdrstar), error=Float64(state.estimated_relerr),)
end

function (evaluator::ComplexStateEvaluator)(rstar::Real)
    r = r_from_rstar(evaluator.params.a, Float64(rstar))
    state = _state_at_r(evaluator, r)
    return state.X, state.dXdrstar, state.error
end

function (evaluator::ComplexSmallFrequencyExpansionEvaluator)(rstar::Real)
    r = r_from_rstar(evaluator.params.a, Float64(rstar))
    state = _state_at_r(evaluator, r)
    return state.X, state.dXdrstar, state.error
end

function (evaluator::ComplexManoSuzukiTakasugiEvaluator)(rstar::Real)
    r = r_from_rstar(evaluator.params.a, Float64(rstar))
    state = _state_at_r(evaluator, r)
    return state.X, state.dXdrstar, state.error
end

function _state_vectors(evaluator, rstars::AbstractVector{<:Real})
    states = map(evaluator, rstars)
    return (getindex.(states, 1), getindex.(states, 2), getindex.(states, 3),)
end

(evaluator::ComplexStateEvaluator)(rstars::AbstractVector{<:Real}) = _state_vectors(evaluator, rstars)

(evaluator::ComplexSmallFrequencyExpansionEvaluator)(rstars::AbstractVector{<:Real}) = _state_vectors(evaluator, rstars)

(evaluator::ComplexManoSuzukiTakasugiEvaluator)(rstars::AbstractVector{<:Real}) = _state_vectors(evaluator, rstars)

# The controls of a complex route: `controls` or the individual control keywords, not both.
function _requested_controls(controls; xm, rhom, N, tol, small_frequency_expansion, large_frequency_expansion)
    controls === nothing && return complex_controls(; xm, rhom, N, tol, small_frequency_expansion,
        large_frequency_expansion)
    any(value !== nothing for value in (xm, rhom, N, tol, small_frequency_expansion, large_frequency_expansion)) &&
        throw(ArgumentError("pass either controls or individual complex-route control keywords, not both."))
    return controls
end

# Route from the P-equation builder (backend=:p_equation); the state is
# normalized to unit GSN transmission.
function _complex_p_route(
    s::Int, l::Int, m::Int, a, omega, branch; controls::Union{Nothing,ComplexControls}=nothing, xm=nothing,
    rhom=nothing, N=nothing, tol=nothing, small_frequency_expansion=nothing, large_frequency_expansion=nothing,
)
    af, omegac = _validate_mode(s, l, m, a, omega)
    branch_symbol = _normalize_branch(branch)
    requested = _requested_controls(controls; xm, rhom, N, tol, small_frequency_expansion,
        large_frequency_expansion)

    requested.small_frequency_expansion === true && throw(ArgumentError(
        "small_frequency_expansion=true is not available for backend=:p_equation."))
    requested.large_frequency_expansion === true && throw(ArgumentError(
        "large_frequency_expansion=true is not available for backend=:p_equation."))

    # PEquation is included after this module, so it is looked up at run time.
    builder = getfield(getfield(_isem_module(), :PEquation), :build_teukolsky_function)
    teukolsky, metadata = builder(
        s, l, m, af, omegac, _boundary_condition(branch_symbol); xm=requested.xm, rhom=requested.rhom, N=requested.N,
        tol=requested.tolerance, return_metadata=true,
    )
    teukolsky.P_solution === missing &&
        error("complex-frequency P-equation construction did not return a real-axis P solution.")

    params = complex_parameters(s, l, m, af, omegac, teukolsky.mode.lambda)
    factors = _amplitude_factors(params, branch_symbol)
    all(_finite_complex, (factors.transmission, factors.incidence, factors.reflection)) ||
        error("nonfinite Teukolsky-to-GSN asymptotic conversion factor.")
    raw_teukolsky_transmission =
        ComplexF64(teukolsky.transmission_amplitude)
    raw_teukolsky_incidence = ComplexF64(teukolsky.incidence_amplitude)
    raw_teukolsky_reflection = ComplexF64(teukolsky.reflection_amplitude)
    any(z -> isnan(real(z)) || isnan(imag(z)), (raw_teukolsky_transmission,
        raw_teukolsky_incidence, raw_teukolsky_reflection)) && error(
        _P_ROUTE_NAN_AMPLITUDE_ERROR * " (transmission=" *
        "$(raw_teukolsky_transmission), incidence=$(raw_teukolsky_incidence)" *
        ", reflection=$(raw_teukolsky_reflection)).")

    raw_gsn_transmission =
        raw_teukolsky_transmission / factors.transmission
    state_scale = inv(raw_gsn_transmission)
    incidence = ComplexF64(
        (raw_teukolsky_incidence / factors.incidence) * state_scale)
    reflection = ComplexF64(
        (raw_teukolsky_reflection / factors.reflection) * state_scale)
    transmission = ComplexF64(1)
    teukolsky_transmission =
        ComplexF64(raw_teukolsky_transmission * state_scale)
    teukolsky_incidence =
        ComplexF64(raw_teukolsky_incidence * state_scale)
    teukolsky_reflection =
        ComplexF64(raw_teukolsky_reflection * state_scale)
    all(_finite_complex, (state_scale, incidence, reflection,
        teukolsky_transmission, teukolsky_incidence,
        teukolsky_reflection)) ||
        error("nonfinite GSN unit-transmission normalization in ISEM complex construction.")

    coefficient_evaluator = _p_to_gsn_coefficients(params)
    state_evaluator = ComplexStateEvaluator(
        params, teukolsky.P_solution, coefficient_evaluator, ComplexF64(state_scale),
    )
    resolved = _resolved_controls(metadata, requested)
    rho_match = resolved.rhom === nothing ? 1.0 : resolved.rhom
    contour = complex_contour_parameters(params; rho_match=rho_match)
    matching = (
        requested_x = _metadata_value(metadata, :xm, missing), allowed_min_x = _metadata_value(metadata, :xm_min,
        _metadata_value(metadata, :xmin, missing)), allowed_max_x = _metadata_value(metadata, :xm_max,
        _metadata_value(metadata, :xmax, missing)), candidate_x = _metadata_value(metadata, :xm_match, missing),
        selected_x = _metadata_value(metadata, :xsplit, missing),
        split_mismatch = _metadata_value(metadata, :split_mismatch, missing),
    )
    amplitude_summary = (
        teukolsky = (
            transmission=teukolsky_transmission, incidence=teukolsky_incidence, reflection=teukolsky_reflection,
        ),
        conversion_factors=factors,
        raw_gsn_transmission=ComplexF64(raw_gsn_transmission),
        gsn=(transmission=transmission, incidence=incidence, reflection=reflection),
    )
    plan = ComplexRoutePlan(contour, matching, resolved, amplitude_summary, _patch_count(metadata))
    return ComplexRoute(
        branch_symbol, params, requested, teukolsky.P_solution, state_evaluator, metadata, plan, transmission,
        incidence, reflection, teukolsky_transmission, teukolsky_incidence, teukolsky_reflection,
    )
end

function _tag_p_build_fallback(route::ComplexRoute, fallback_trigger::Symbol, rational_build_error::String)
    metadata = merge(route.metadata, (;
        backend=:direct_gsn_p_build_fallback,
        fallback_from=:direct_gsn_two_ray_rational,
        fallback_trigger,
        rational_build_error,
    ))
    return _with(route; metadata)
end

@inline function _physical_ray_direction(q)
    iszero(q) && throw(DomainError(q, "complex physical ray frequency cannot be zero."))
    sign = real(q) >= 0 ? 1.0 : -1.0
    return ComplexF64(sign * cis(-angle(q)))
end

@inline _principal_small_frequency_expansion_axis(omega) =
    iszero(real(omega)) && imag(omega) < 0 && abs(omega) <= 0.1

# Error fields of a principal-MST route: the amplitude errors of its real-r match (and its second-pass verdict when
# it is not certified). Without them the certificate read the missing incidence and reflection errors as Inf and
# rejected every negative-imaginary-axis frequency with |omega| <= 0.1 (estimated_error=Inf).
function _principal_match_errors(matched)
    incidence_error, reflection_error = amplitude_errors(matched)
    matched.certified && return (; incidence_error, reflection_error)
    return (; incidence_error, reflection_error, certified=false,
        estimated_error=matched.estimated_error, uncertified_stages=matched.uncertified_stages)
end

# GSN match with small-frequency-expansion (principal MST) endpoint solutions, used on the
# negative imaginary axis for |omega| <= 0.1.
function _complex_principal_small_frequency_expansion_route(
    s, l, m, a, omega, branch, requested; lambda=nothing, nu=nothing,
)
    af, omegac = _validate_mode(s, l, m, a, omega)
    branch_symbol = _normalize_branch(branch)
    order = requested.N === nothing ? 40 : requested.N
    match_x = requested.xm === nothing ? 0.5 : requested.xm
    tolerance = requested.tolerance === nothing ? 1.0e-14 :
        requested.tolerance
    params = gsn_parameters(
        s, l, m, af, omegac; lambda, nu)
    controls = gsn_controls(
        params; horizon_order=order, ordinary_order=order, infinity_order=order, xm=match_x, tol=tolerance,
        small_frequency_expansion=true, large_frequency_expansion=false,
    )
    coefficients = gsn_coefficients(params; controls)
    matched = match_route(coefficients, branch_symbol; controls)
    complex_params = complex_parameters(
        s, l, m, af, omegac, params.lambda)
    factors = _amplitude_factors(complex_params, branch_symbol)
    transmission = ComplexF64(1)
    incidence = ComplexF64(matched.incidence)
    reflection = ComplexF64(matched.reflection)
    teukolsky_transmission = ComplexF64(factors.transmission)
    teukolsky_incidence = ComplexF64(factors.incidence * incidence)
    teukolsky_reflection = ComplexF64(factors.reflection * reflection)
    all(_finite_complex, (
        incidence,
        reflection,
        teukolsky_transmission,
        teukolsky_incidence,
        teukolsky_reflection,
    )) || error("nonfinite principal-MST complex amplitude.")
    patch_count = route_patch_count(matched)
    contour = (;
        model=:principal_mst_logscaled_real_axis,
        omega=complex_params.omega,
        p=complex_params.p,
        horizon_direction=ComplexF64(1),
        infinity_direction=ComplexF64(1),
        horizon_rho=NaN,
        infinity_rho=NaN,
        rho_match=NaN,
        ray_angle=0.0,
    )
    resolved = (;
        xm=match_x,
        rhom=nothing,
        N=order,
        tolerance,
        small_frequency_expansion=true,
        large_frequency_expansion=false,
        rescue_source=:principal_mst_logscaled,
    )
    matching = (;
        requested_x=requested.xm,
        allowed_min_x=0.0,
        allowed_max_x=1.0,
        candidate_x=match_x,
        selected_x=match_x,
        split_mismatch=0.0,
        condition=NaN,
        policy=:principal_mst_logscaled,
    )
    amplitudes = (;
        teukolsky=(
            transmission=teukolsky_transmission, incidence=teukolsky_incidence, reflection=teukolsky_reflection,
        ),
        conversion_factors=factors,
        raw_gsn_transmission=transmission,
        gsn=(; transmission, incidence, reflection),
    )
    plan = ComplexRoutePlan(
        contour, matching, resolved, amplitudes, patch_count)
    metadata = (;
        backend=:principal_mst_logscaled,
        match_policy=:principal_mst_logscaled,
        match_x,
        xsplit=match_x,
        xm_match=match_x,
        split_mismatch=0.0,
        matching_condition=NaN,
        abel_error=0.0,
        patch_count,
        control_xm=match_x,
        control_rhom=nothing,
        control_N=order,
        control_tol=tolerance,
        control_small_frequency_expansion=true,
        control_large_frequency_expansion=false,
        amplitude_backend=:principal_mst_logscaled,
        amplitude_patch_count=patch_count,
        _principal_match_errors(matched)...,
    )
    evaluator = ComplexSmallFrequencyExpansionEvaluator(matched, complex_params)
    return ComplexRoute(
        branch_symbol, complex_params, requested, nothing, evaluator, metadata, plan, transmission, incidence,
        reflection, teukolsky_transmission, teukolsky_incidence, teukolsky_reflection,
    )
end

# Route from the complete MST representation (backend=:mst).
function _complex_mano_suzuki_takasugi_route(
    s::Int, l::Int, m::Int, a, omega, branch; controls::Union{Nothing,ComplexControls}=nothing, lambda=nothing,
    nu=nothing, xm=nothing, rhom=nothing, N=nothing, tol=nothing, small_frequency_expansion=nothing,
    large_frequency_expansion=nothing,
)
    af, omegac = _validate_mode(s, l, m, a, omega)
    branch_symbol = _normalize_branch(branch)
    requested = _requested_controls(controls; xm, rhom, N, tol, small_frequency_expansion,
        large_frequency_expansion)
    requested.xm === nothing || throw(ArgumentError(
        "xm is not used by backend=:mst."))
    requested.rhom === nothing || throw(ArgumentError(
        "rhom is not used by backend=:mst."))
    requested.small_frequency_expansion === true && throw(ArgumentError(
        "small_frequency_expansion=true is incompatible with backend=:mst."))
    requested.large_frequency_expansion === true && throw(ArgumentError(
        "large_frequency_expansion=true is incompatible with backend=:mst."))

    order = requested.N === nothing ? 40 : requested.N
    tolerance = requested.tolerance === nothing ? 1.0e-14 :
        requested.tolerance
    params = gsn_parameters(
        s, l, m, af, omegac; lambda, nu)
    coefficient_controls = gsn_controls(
        params; N=order, xm=0.5, tol=tolerance, small_frequency_expansion=false, large_frequency_expansion=false,
    )
    coefficients = gsn_coefficients(
        params; controls=coefficient_controls)
    mst = mano_suzuki_takasugi_physical_plan(coefficients, branch_symbol)
    mst_amplitudes = mano_suzuki_takasugi_physical_amplitudes(mst)
    anchor = mano_suzuki_takasugi_physical_state(mst, 0.5)

    complex_params = complex_parameters(
        s, l, m, af, omegac, params.lambda)
    factors = _amplitude_factors(complex_params, branch_symbol)
    transmission = ComplexF64(1)
    incidence = ComplexF64(mst_amplitudes.incidence)
    reflection = ComplexF64(mst_amplitudes.reflection)
    teukolsky_transmission = ComplexF64(factors.transmission)
    teukolsky_incidence = ComplexF64(
        factors.incidence * incidence)
    teukolsky_reflection = ComplexF64(
        factors.reflection * reflection)
    all(_finite_complex, (
        incidence,
        reflection,
        teukolsky_transmission,
        teukolsky_incidence,
        teukolsky_reflection,
        anchor.X,
        anchor.dXdx,
    )) || error("nonfinite complete-MST complex route.")

    contour = (;
        model=:physical_mst_real_axis,
        omega=complex_params.omega,
        p=complex_params.p,
        horizon_direction=ComplexF64(1),
        infinity_direction=ComplexF64(1),
        horizon_rho=NaN,
        infinity_rho=NaN,
        rho_match=NaN,
        ray_angle=0.0,
    )
    matching = (;
        requested_x=nothing,
        allowed_min_x=0.0,
        allowed_max_x=1.0,
        candidate_x=missing,
        selected_x=missing,
        split_mismatch=anchor.estimated_relerr,
        condition=anchor.condition,
        policy=:direct_mst,
    )
    resolved = (;
        xm=nothing,
        rhom=nothing,
        N=order,
        tolerance,
        small_frequency_expansion=false,
        large_frequency_expansion=false,
        rescue_source=:none,
    )
    amplitude_summary = (;
        teukolsky=(
            transmission=teukolsky_transmission, incidence=teukolsky_incidence, reflection=teukolsky_reflection,
        ),
        conversion_factors=factors,
        raw_gsn_transmission=transmission,
        gsn=(; transmission, incidence, reflection),
        mst=mst_amplitudes,
    )
    route_plan = ComplexRoutePlan(contour, matching, resolved, amplitude_summary, 0)
    metadata = (;
        backend=:direct_gsn_full_mst,
        match_policy=:direct_mst,
        match_x=missing,
        xsplit=missing,
        xm_match=missing,
        matching_condition=anchor.condition,
        split_mismatch=anchor.estimated_relerr,
        abel_error=0.0,
        patch_count=0,
        control_xm=nothing,
        control_rhom=nothing,
        control_N=order,
        control_tol=tolerance,
        control_small_frequency_expansion=false,
        control_large_frequency_expansion=false,
        amplitude_backend=:direct_mst,
        amplitude_patch_count=0,
        mst_nu=mst_amplitudes.nu,
        mst_nu_offset=mst_amplitudes.nu_offset,
        mst_representation=mst_amplitudes.representation,
        mst_amplitude_certificate=mst_amplitudes.certificate,
        mst_amplitude_nmax=mst_amplitudes.nmax,
        mst_amplitude_check_nmax=mst_amplitudes.check_nmax,
        mst_amplitude_precision_bits=mst_amplitudes.precision_bits,
        mst_nu_residual=mst_amplitudes.nu_residual,
        mst_amplitude_truncation=
            mst_amplitudes.truncation_agreement,
        mst_amplitude_spread=
            mst_amplitudes.representation_spread,
        mst_amplitude_nearest=
            mst_amplitudes.nearest_agreement,
        mst_amplitude_condition=mst_amplitudes.max_condition,
        mst_raw_teukolsky_logs=mst_amplitudes.raw_teukolsky_logs,
        mst_anchor_x=0.5,
        mst_anchor_error=anchor.estimated_relerr,
        mst_anchor_residual=anchor.residual,
        mst_anchor_tail=anchor.tail,
        mst_anchor_condition=anchor.condition,
        mst_anchor_nmin=anchor.nmin,
        mst_anchor_nmax=anchor.nmax,
        mst_anchor_representation=anchor.representation,
    )
    evaluator = ComplexManoSuzukiTakasugiEvaluator(complex_params, mst)
    return ComplexRoute(
        branch_symbol, complex_params, requested, nothing, evaluator, metadata, route_plan, transmission, incidence,
        reflection, teukolsky_transmission, teukolsky_incidence, teukolsky_reflection,
    )
end

# Two-ray rational route (default backend) wrapped as a ComplexRoute;
# with `return_retry_cache=true` also returns the data reused by retries. `branch = :OUT` or `:DOWN` solves that
# solution directly (from its own end, matched to the pair of the other end) and returns it as a route of its side
# (IN, UP) whose amplitudes are the coefficients of the far pair, as `radial_route` does at real frequency.
function _complex_rational_route(
    s::Int, l::Int, m::Int, a, omega, branch; controls::Union{Nothing,ComplexControls}=nothing, lambda=nothing,
    nu=nothing, xm=nothing, rhom=nothing, N=nothing, tol=nothing, small_frequency_expansion=nothing,
    large_frequency_expansion=nothing, return_retry_cache::Bool=false, defer_relaxed_rotation::Bool=false,
)
    af, omegac = _validate_mode(s, l, m, a, omega)
    target = branch in (:OUT, :DOWN) ? branch : _normalize_branch(branch)
    branch_symbol = target === :OUT ? :IN : target === :DOWN ? :UP : target
    requested = _requested_controls(controls; xm, rhom, N, tol, small_frequency_expansion,
        large_frequency_expansion)
    requested.rhom === nothing || throw(ArgumentError(
        "rhom is specific to backend=:p_equation; the rational backend " *
        "selects both physical-ray endpoints adaptively."))
    requested.small_frequency_expansion === true && !_principal_small_frequency_expansion_axis(omegac) &&
        throw(ArgumentError(
            "complex small_frequency_expansion=true is restricted to the negative " *
            "pure-imaginary principal-MST axis."))
    requested.large_frequency_expansion === true && throw(ArgumentError(
        "the complex two-ray rational backend does not use the real-frequency large-frequency-expansion switch."))

    rational_order = requested.N === nothing &&
        _principal_small_frequency_expansion_axis(omegac) ? 56 : requested.N
    build = complex_rational_build(
        s, l, m, af, omegac, target; lambda, nu, N=rational_order, tol=requested.tolerance, xm=requested.xm,
        defer_relaxed_rotation,
    )
    deferred_error = build.deferred_rational_error
    return_retry_cache || deferred_error === nothing || throw(deferred_error)
    params = complex_parameters(
        s, l, m, af, omegac, build.params.lambda)
    factors = _amplitude_factors(params, branch_symbol)
    transmission = ComplexF64(build.transmission)
    incidence = ComplexF64(build.incidence)
    reflection = ComplexF64(build.reflection)
    teukolsky_transmission = ComplexF64(factors.transmission * transmission)
    teukolsky_incidence = ComplexF64(factors.incidence * incidence)
    teukolsky_reflection = ComplexF64(factors.reflection * reflection)
    amplitudes_finite = all(_finite_complex, (
        transmission, incidence, reflection, teukolsky_transmission, teukolsky_incidence, teukolsky_reflection,
    ))
    (amplitudes_finite || _principal_small_frequency_expansion_axis(omegac)) ||
        error("nonfinite asymptotic amplitude in rational complex construction.")

    horizon_rho = build.metadata.horizon_rho
    infinity_rho = build.metadata.infinity_rho
    rho_match = max(isfinite(horizon_rho) ? abs(horizon_rho) : 0.0, abs(infinity_rho))
    contour = (;
        model=:two_physical_rstar_rays,
        omega=params.omega,
        p=params.p,
        horizon_direction=ComplexF64(build.metadata.horizon_direction),
        infinity_direction=_physical_ray_direction(params.omega),
        horizon_rho,
        infinity_rho,
        rho_match,
        ray_angle=angle(_physical_ray_direction(params.omega)),
    )
    resolved = (;
        xm=build.metadata.match_x,
        rhom=rho_match,
        N=build.controls.ordinary_order,
        tolerance=build.controls.tolerance,
        small_frequency_expansion=false,
        large_frequency_expansion=false,
        rescue_source=:none,
    )
    matching = (;
        requested_x=requested.xm,
        allowed_min_x=0.0,
        allowed_max_x=1.0,
        candidate_x=build.metadata.match_x,
        selected_x=build.metadata.match_x,
        split_mismatch=build.metadata.abel_error,
        condition=build.metadata.matching_condition,
        policy=build.metadata.match_policy,
    )
    amplitude_summary = (;
        teukolsky=(
            transmission=teukolsky_transmission, incidence=teukolsky_incidence, reflection=teukolsky_reflection,
        ),
        conversion_factors=factors,
        raw_gsn_transmission=transmission,
        gsn=(transmission=transmission, incidence=incidence, reflection=reflection,),
    )
    plan = ComplexRoutePlan(contour, matching, resolved, amplitude_summary, build.metadata.patch_count)
    metadata = (;
        build.metadata...,
        xsplit=build.metadata.match_x,
        xm_match=build.metadata.match_x,
        split_mismatch=build.metadata.abel_error,
        control_xm=build.metadata.match_x,
        control_rhom=rho_match,
        control_N=build.controls.ordinary_order,
        control_tol=build.controls.tolerance,
        control_small_frequency_expansion=false,
        control_large_frequency_expansion=false,
        amplitude_backend=:complex_rational,
        amplitude_patch_count=0,
    )
    route = ComplexRoute(
        branch_symbol, params, requested, nothing, build.evaluator, metadata, plan, transmission, incidence, reflection,
        teukolsky_transmission, teukolsky_incidence, teukolsky_reflection,
    )
    return return_retry_cache ?
        (; route, retry_cache=build.retry_cache, deferred_error) : route
end

# Trigger and acceptance thresholds of the consensus retries and fallbacks below.
const _P_CONSENSUS_KAPPA_MAX = 0.15
const _P_CONSENSUS_CANCELLATION_MIN = 1.0e5
const _P_CONSENSUS_ROUTE_RESIDUAL_MAX = 1.0e-5
const _P_CONSENSUS_RESIDUAL_MAX = 1.0e-8
const _P_CONSENSUS_RESIDUAL_RATIO_MAX = 1.0e-2
const _P_CONSENSUS_REFLECTION_ERROR_MAX = 1.0e-7
const _P_CONSENSUS_SPLIT_MISMATCH_MAX = 1.0e-10
const _P_CONSENSUS_SCATTERING_CANCELLATION_MIN = 1.0e4
const _P_CONSENSUS_SCATTERING_RESIDUAL_MIN = 3.0e-8
const _P_CONSENSUS_SCATTERING_RESIDUAL_MAX = 2.0e-4
const _P_CONSENSUS_SCATTERING_RESIDUAL_RATIO_MIN = 0.5
const _P_CONSENSUS_SCATTERING_RESIDUAL_RATIO_MAX = 2.0
const _P_CONSENSUS_SCATTERING_REFLECTION_ERROR_MAX = 1.0e-8
const _P_CONSENSUS_UP_RESIDUAL_MIN = 0.5
const _P_CONSENSUS_UP_ORDER_DELTA = 4
const _P_CONSENSUS_UP_AGREEMENT_MAX = 1.0e-10
const _P_CONSENSUS_UP_SEPARATION_MIN = 1.0e-10
const _P_CONSENSUS_UP_SPLIT_MISMATCH_MAX = 1.0e-10
const _P_CONSENSUS_POLE_DUAL_RESIDUAL_RATIO_MAX = 5.0e-2
const _P_CONSENSUS_POLE_DUAL_AGREEMENT_MAX = 5.0e-9
const _P_CONSENSUS_POLE_DUAL_SEPARATION_MIN = 1.0e-8
const _P_CONSENSUS_POLE_DUAL_REFLECTION_ERROR_MAX = 1.0e-12
const _P_CONSENSUS_POLE_DUAL_SPLIT_MISMATCH_MAX = 2.0e-10
const _P_CONTOUR_CONDITION_MIN = 1.0e12
const _P_CONTOUR_SPLIT_MISMATCH_MIN = 1.0e-10
const _P_CONTOUR_ORDER_AGREEMENT_MAX = 1.0e-10
const _P_CONTOUR_SEPARATION_MIN = 1.0e-10
const _P_CONTOUR_SPLIT_MISMATCH_MAX = 1.0e-10
const _P_CONTOUR_USABLE_ORDER_AGREEMENT_MAX = 1.0e-8
const _P_CONTOUR_USABLE_SEPARATION_MIN = 1.0e-8
const _P_CONTOUR_USABLE_SPLIT_MISMATCH_MAX = 2.0e-8
const _P_NEGATIVE_IMAGINARY_AXIS_REAL_RATIO_MAX = 1.0e-8
const _P_NEGATIVE_IMAGINARY_AXIS_MAX_ABS_OMEGA = 0.1
const _P_NEGATIVE_IMAGINARY_AXIS_MAX_SPHEROIDICITY = 64eps(Float64)
const _P_NEGATIVE_IMAGINARY_AXIS_ORDER = 40
const _P_NEGATIVE_IMAGINARY_AXIS_ORDER_DELTA = 4
const _P_NEGATIVE_IMAGINARY_AXIS_ORDER_AGREEMENT_MAX = 1.0e-10
const _P_NEGATIVE_IMAGINARY_AXIS_STATE_AGREEMENT_MAX = 1.0e-10
const _P_NEGATIVE_IMAGINARY_AXIS_SEPARATION_MIN = 1.0e-8
const _P_NEGATIVE_IMAGINARY_AXIS_BUILD_ORDER_AGREEMENT_MAX = 1.0e-9
const _P_NEGATIVE_IMAGINARY_AXIS_BUILD_STATE_AGREEMENT_MAX = 1.0e-7
const _P_NEGATIVE_IMAGINARY_AXIS_NONROTATING_MAX_ABS_A = 64eps(Float64)
const _P_NEGATIVE_IMAGINARY_AXIS_PARTNER_ORDER_AGREEMENT_MAX = 1.0e-9
const _NEGATIVE_IMAGINARY_AXIS_SIDE_AGREEMENT_MAX = 1.0e-8
const _NEGATIVE_IMAGINARY_AXIS_SIDE_OFFSET_FACTOR = 4.0
const _PRINCIPAL_P_FALLBACK_ORDER = 40
const _PRINCIPAL_P_FALLBACK_ORDER_DELTA = 8
const _PRINCIPAL_P_FALLBACK_AGREEMENT_MAX = 1.0e-10
const _PRINCIPAL_P_FALLBACK_SPLIT_MAX = 1.0e-10
const _PRINCIPAL_P_FALLBACK_STATE_POINTS = (-2.0, 0.0, 2.0)
const _UP_INITIAL_MATCH_RESIDUAL_MAX = 1.0e-8
const _UP_INITIAL_MATCH_FAR_MID_AGREEMENT_MAX = 1.5e-8
const _UP_INITIAL_MATCH_MID_INITIAL_AGREEMENT_MAX = 5.0e-9
const _UP_INITIAL_MATCH_FAR_INITIAL_AGREEMENT_MAX = 1.5e-8
const _UP_INITIAL_MATCH_REFLECTION_AGREEMENT_MAX = 3.0e-11
const _UP_INITIAL_MATCH_SEPARATION_MIN = 1.0e-8
const _UP_INITIAL_MATCH_SPLIT_MISMATCH_MAX = 1.0e-10
const _UP_HORIZON_IN_KAPPA_MAX = 0.05
const _UP_HORIZON_IN_CANCELLATION_MIN = 1.1
const _UP_HORIZON_IN_ORDER_DELTA = 4
const _UP_HORIZON_IN_LOWER_BACKOFF = 12
const _UP_HORIZON_IN_AGREEMENT_MAX = 1.0e-10
const _UP_HORIZON_IN_SEPARATION_MIN = 1.0e-10
const _UP_HORIZON_IN_SPLIT_MISMATCH_MAX = 1.0e-10
const _POLE_RECIPROCAL_KAPPA_MAX = 0.05
const _POLE_RECIPROCAL_IN_RESIDUAL_MIN = 1.0e-10
const _POLE_RECIPROCAL_IN_RESIDUAL_MAX = 1.0e-7
const _POLE_RECIPROCAL_UP_RESIDUAL_MAX = 1.0e-6
const _POLE_RECIPROCAL_ORDER_DELTA = 4
const _POLE_RECIPROCAL_ORDER_AGREEMENT_MAX = 5.0e-10
const _POLE_RECIPROCAL_STATE_ERROR_MAX = 2.0e-5
const _POLE_RECIPROCAL_SEPARATION_MIN = 1.0e-10
const _POLE_RECIPROCAL_SPLIT_MISMATCH_MAX = 1.0e-10
const _OFFPOLE_MATCH_PLATEAU_KAPPA_MAX = 0.15
const _OFFPOLE_MATCH_PLATEAU_UP_AGREEMENT_MAX = 2.5e-10
const _OFFPOLE_MATCH_PLATEAU_IN_AGREEMENT_MAX = 2.5e-11
const _OFFPOLE_MATCH_PLATEAU_UP_SEPARATION_RATIO_MIN = 10.0
const _OFFPOLE_MATCH_PLATEAU_IN_SEPARATION_RATIO_MIN = 11.0
const _OFFPOLE_MATCH_PLATEAU_SPLIT_MISMATCH_MAX = 1.0e-10
const _OFFPOLE_MATCH_PLATEAU_CONTINUITY_MAX = 7.5e-10
const _OFFPOLE_MATCH_PLATEAU_MEMBER_AGREEMENT_MAX = 5.0e-12
const _OFFPOLE_MATCH_PLATEAU_P_OVERRIDE_RATIO_MAX = 1.0e5

@inline function _raw_incidence_residual(route::ComplexRoute)
    scale = max(
        abs(route.teukolsky_transmission), abs(route.teukolsky_incidence), abs(route.teukolsky_reflection),
        floatmin(Float64),
    )
    return abs(route.teukolsky_incidence) / scale
end

@inline function _endpoint_amplitude_match(route::ComplexRoute)
    policy = _metadata_value(
        route.metadata, :amplitude_match_policy, missing)
    return policy !== missing &&
        policy in (:scaled_infinity_endpoint, :scaled_horizon_endpoint)
end

# Pretriggers: cheap tests on the two-ray route's metadata (match policy, coefficient
# cancellation, incidence residual), spin, branch and frequency that decide which
# consensus retry or overlay is attempted.
@inline function _p_consensus_pretrigger(route::ComplexRoute)
    _endpoint_amplitude_match(route) && return false
    metadata = route.metadata
    hasproperty(metadata, :coefficient1_cancellation) || return false
    hasproperty(metadata, :coefficient2_cancellation) || return false
    coefficient1_cancellation =
        Float64(metadata.coefficient1_cancellation)
    coefficient2_cancellation =
        Float64(metadata.coefficient2_cancellation)
    cancellation = max(coefficient1_cancellation, coefficient2_cancellation)
    direct_residual = _raw_incidence_residual(route)
    pole_trigger = cancellation >= _P_CONSENSUS_CANCELLATION_MIN &&
        direct_residual <= _P_CONSENSUS_ROUTE_RESIDUAL_MAX
    scattering_trigger = route.branch == :IN &&
        coefficient1_cancellation >=
            _P_CONSENSUS_SCATTERING_CANCELLATION_MIN &&
        _P_CONSENSUS_SCATTERING_RESIDUAL_MIN <= direct_residual <=
            _P_CONSENSUS_SCATTERING_RESIDUAL_MAX
    return route.params.kappa <= _P_CONSENSUS_KAPPA_MAX &&
        (pole_trigger || scattering_trigger)
end

@inline function _p_up_dual_pretrigger(route::ComplexRoute)
    _endpoint_amplitude_match(route) && return false
    metadata = route.metadata
    hasproperty(metadata, :match_policy) || return false
    return route.params.s == 2 &&
        route.branch == :UP &&
        route.params.kappa <= _P_CONSENSUS_KAPPA_MAX &&
        metadata.match_policy == :up_condition_retry &&
        _raw_incidence_residual(route) >= _P_CONSENSUS_UP_RESIDUAL_MIN
end

@inline function _p_pole_dual_pretrigger(route::ComplexRoute)
    return route.params.s == 2 &&
        route.branch == :UP &&
        _p_consensus_pretrigger(route)
end

@inline function _p_contour_pretrigger(route::ComplexRoute)
    _endpoint_amplitude_match(route) && return false
    condition_value = _metadata_value(
        route.metadata, :matching_condition, missing)
    condition = condition_value === missing ? 0.0 : Float64(condition_value)
    split_mismatch = _route_split_mismatch(route)
    return (isfinite(condition) && condition >= _P_CONTOUR_CONDITION_MIN) ||
        (isfinite(split_mismatch) &&
            split_mismatch >= _P_CONTOUR_SPLIT_MISMATCH_MIN)
end

@inline function _p_negative_imaginary_axis_pretrigger(route::ComplexRoute)
    omega = route.params.omega
    imag(omega) < 0 || return false
    !iszero(real(omega)) || return false
    abs(real(omega)) <= _P_NEGATIVE_IMAGINARY_AXIS_REAL_RATIO_MAX * abs(imag(omega)) ||
        return false
    abs(omega) <= _P_NEGATIVE_IMAGINARY_AXIS_MAX_ABS_OMEGA || return false
    return abs(route.params.a * omega) <= _P_NEGATIVE_IMAGINARY_AXIS_MAX_SPHEROIDICITY
end

@inline function _p_negative_imaginary_axis_build_pretrigger(s, a, omega, branch)
    imag(omega) < 0 || return false
    !iszero(real(omega)) || return false
    abs(real(omega)) <= _P_NEGATIVE_IMAGINARY_AXIS_REAL_RATIO_MAX * abs(imag(omega)) ||
        return false
    abs(a * omega) <= _P_NEGATIVE_IMAGINARY_AXIS_MAX_SPHEROIDICITY || return false
    branch_symbol = _normalize_branch(branch)
    return s == 2 || (s == 0 && branch_symbol == :IN)
end

@inline function _p_negative_imaginary_axis_nonrotating(route::ComplexRoute)
    return abs(route.params.a) <= _P_NEGATIVE_IMAGINARY_AXIS_NONROTATING_MAX_ABS_A
end

@inline function _p_negative_imaginary_axis_partner_pretrigger(s, a, omega)
    s < 0 || return false
    iszero(a) || return false
    imag(omega) < 0 || return false
    !iszero(real(omega)) || return false
    abs(real(omega)) <= _P_NEGATIVE_IMAGINARY_AXIS_REAL_RATIO_MAX * abs(imag(omega)) ||
        return false
    return abs(omega) > _P_NEGATIVE_IMAGINARY_AXIS_MAX_ABS_OMEGA
end

@inline function _negative_imaginary_axis_side_pretrigger(route::ComplexRoute)
    omega = route.params.omega
    route.branch == :UP || return false
    abs(route.params.a) > _P_NEGATIVE_IMAGINARY_AXIS_NONROTATING_MAX_ABS_A || return false
    real(omega) < 0 || return false
    imag(omega) < 0 || return false
    abs(real(omega)) <= _P_NEGATIVE_IMAGINARY_AXIS_REAL_RATIO_MAX * abs(imag(omega)) ||
        return false
    return abs(omega) <= _P_NEGATIVE_IMAGINARY_AXIS_MAX_ABS_OMEGA
end

@inline function _up_initial_match_pretrigger(route::ComplexRoute)
    metadata = route.metadata
    hasproperty(metadata, :match_policy) || return false
    return route.params.s == 2 &&
        route.branch == :UP &&
        metadata.match_policy == :up_condition_retry &&
        _p_consensus_pretrigger(route)
end

@inline function _unit_pair_errors(first::ComplexRoute, second::ComplexRoute)
    values = (
        first.transmission, first.incidence, first.reflection, second.transmission, second.incidence, second.reflection,
    )
    all(_finite_complex, values) || return (Inf, Inf, Inf)
    iszero(first.transmission) && return (Inf, Inf, Inf)
    iszero(second.transmission) && return (Inf, Inf, Inf)
    alignment = first.transmission / second.transmission
    aligned_incidence = alignment * second.incidence
    aligned_reflection = alignment * second.reflection
    scale = max(
        abs(first.incidence), abs(first.reflection), abs(aligned_incidence), abs(aligned_reflection), floatmin(Float64),
    )
    incidence_error = abs(
        first.incidence - aligned_incidence) / scale
    reflection_error = abs(
        first.reflection - aligned_reflection) / scale
    return incidence_error, reflection_error,
        max(incidence_error, reflection_error)
end

@inline function _amplitude_pair_errors(first, second)
    values = (first.incidence, first.reflection, second.incidence, second.reflection,)
    all(_finite_complex, values) || return (Inf, Inf, Inf)
    scale = max(maximum(abs, values), floatmin(Float64))
    incidence_error = abs(first.incidence - second.incidence) / scale
    reflection_error = abs(first.reflection - second.reflection) / scale
    return incidence_error, reflection_error,
        max(incidence_error, reflection_error)
end

@inline function _route_split_mismatch(route::ComplexRoute)
    value = route.plan.matching.split_mismatch
    return value === missing ? Inf : Float64(value)
end

@inline function _state_pair_error(first, second)
    values = (first[1], first[2], second[1], second[2])
    all(_finite_complex, values) || return Inf
    scale = max(maximum(abs, values), floatmin(Float64))
    return max(abs(first[1] - second[1]), abs(first[2] - second[2])) / scale
end

function _principal_p_state_agreement(first::ComplexRoute, second::ComplexRoute)
    agreement = 0.0
    for rstar in _PRINCIPAL_P_FALLBACK_STATE_POINTS
        current = _state_pair_error(first.state_evaluator(rstar), second.state_evaluator(rstar))
        isfinite(current) || return Inf
        agreement = max(agreement, current)
    end
    return agreement
end

function _principal_p_unit_state_agreement(first::ComplexRoute, second::ComplexRoute)
    _finite_complex(first.transmission) || return Inf
    _finite_complex(second.transmission) || return Inf
    iszero(first.transmission) && return Inf
    iszero(second.transmission) && return Inf
    alignment = first.transmission / second.transmission
    agreement = 0.0
    for rstar in _PRINCIPAL_P_FALLBACK_STATE_POINTS
        first_state = first.state_evaluator(rstar)
        second_state = second.state_evaluator(rstar)
        aligned_second = (alignment * second_state[1], alignment * second_state[2],)
        current = _state_pair_error(first_state, aligned_second)
        isfinite(current) || return Inf
        agreement = max(agreement, current)
    end
    return agreement
end

function _tag_principal_build_fallback(
    route::ComplexRoute, fallback_backend::Symbol, build_error::String; certificate=missing,
)
    metadata = merge(route.metadata, (;
        fallback_from=:principal_mst_logscaled,
        fallback_trigger=:principal_small_frequency_expansion_build_failure,
        fallback_backend,
        principal_small_frequency_expansion_build_error=build_error,
        principal_fallback_certificate=certificate,
    ))
    return _with(route; metadata)
end

# When the principal-MST route fails: use a dual-order P-equation route if its
# orders agree, otherwise the rational route with small_frequency_expansion=false.
function _principal_small_frequency_expansion_build_fallback(s, l, m, a, omega, branch, requested, build_error)
    first = try
        with_logger(NullLogger()) do
            _complex_p_route(s, l, m, a, omega, branch; N=_PRINCIPAL_P_FALLBACK_ORDER, tol=requested.tolerance)
        end
    catch caught
        absorbable(caught) || rethrow()
        nothing
    end
    confirmation = first === nothing ? nothing : try
        with_logger(NullLogger()) do
            _complex_p_route(
                s, l, m, a, omega, branch;
                N=_PRINCIPAL_P_FALLBACK_ORDER +
                    _PRINCIPAL_P_FALLBACK_ORDER_DELTA,
                tol=requested.tolerance,
            )
        end
    catch caught
        absorbable(caught) || rethrow()
        nothing
    end
    if first !== nothing && confirmation !== nothing
        _, _, amplitude_agreement = _amplitude_pair_errors(first, confirmation)
        state_agreement = try
            _principal_p_state_agreement(first, confirmation)
        catch caught
            absorbable(caught) || rethrow()
            Inf
        end
        split_mismatch = max(_route_split_mismatch(first), _route_split_mismatch(confirmation))
        certificate = (;
            amplitude_agreement,
            state_agreement,
            split_mismatch,
            first_order=_PRINCIPAL_P_FALLBACK_ORDER,
            confirmation_order=_PRINCIPAL_P_FALLBACK_ORDER +
                _PRINCIPAL_P_FALLBACK_ORDER_DELTA,
        )
        if isfinite(amplitude_agreement) &&
                amplitude_agreement <=
                    _PRINCIPAL_P_FALLBACK_AGREEMENT_MAX &&
                isfinite(state_agreement) &&
                state_agreement <= _PRINCIPAL_P_FALLBACK_AGREEMENT_MAX &&
                isfinite(split_mismatch) &&
                split_mismatch <= _PRINCIPAL_P_FALLBACK_SPLIT_MAX
            return _tag_principal_build_fallback(
                confirmation, :p_equation_dual_order, sprint(showerror, build_error); certificate,
            )
        end
    end
    rational = complex_route(
        s, l, m, a, omega, branch; small_frequency_expansion=false)
    return _tag_principal_build_fallback(
        rational, :direct_rational_small_frequency_expansion_off, sprint(showerror, build_error),
    )
end

@inline function _raw_triplet_errors(first::ComplexRoute, second::ComplexRoute)
    values = (
        first.teukolsky_transmission, first.teukolsky_incidence, first.teukolsky_reflection,
        second.teukolsky_transmission, second.teukolsky_incidence, second.teukolsky_reflection,
    )
    all(_finite_complex, values) || return (Inf, Inf, Inf)
    iszero(second.teukolsky_transmission) && return (Inf, Inf, Inf)
    alignment = first.teukolsky_transmission /
        second.teukolsky_transmission
    aligned_incidence = alignment * second.teukolsky_incidence
    aligned_reflection = alignment * second.teukolsky_reflection
    scale = max(
        abs(first.teukolsky_transmission), abs(first.teukolsky_incidence), abs(first.teukolsky_reflection),
        abs(aligned_incidence), abs(aligned_reflection), floatmin(Float64),
    )
    incidence_error = abs(
        first.teukolsky_incidence - aligned_incidence) / scale
    reflection_error = abs(
        first.teukolsky_reflection - aligned_reflection) / scale
    return incidence_error, reflection_error,
        max(incidence_error, reflection_error)
end

@inline function _raw_triplet_errors(first::NTuple{3,ComplexF64},
    second::NTuple{3,ComplexF64})
    values = (first..., second...)
    all(_finite_complex, values) || return (Inf, Inf, Inf)
    iszero(second[1]) && return (Inf, Inf, Inf)
    alignment = first[1] / second[1]
    aligned_incidence = alignment * second[2]
    aligned_reflection = alignment * second[3]
    scale = max(maximum(abs, first), abs(aligned_incidence), abs(aligned_reflection), floatmin(Float64))
    incidence_error = abs(first[2] - aligned_incidence) / scale
    reflection_error = abs(first[3] - aligned_reflection) / scale
    return incidence_error, reflection_error,
        max(incidence_error, reflection_error)
end

@inline function _route_raw_triplet(route::ComplexRoute)
    return (route.teukolsky_transmission, route.teukolsky_incidence, route.teukolsky_reflection,)
end

@inline function _candidate_raw_triplet(candidate, factors, transmission)
    return (
        ComplexF64(factors.transmission * transmission), ComplexF64(factors.incidence * candidate.incidence),
        ComplexF64(factors.reflection * candidate.reflection),
    )
end

@inline function _raw_triplet_residual(values::NTuple{3,ComplexF64})
    return abs(values[2]) /
        max(maximum(abs, values), floatmin(Float64))
end

# Acceptance of the UP initial-match candidate: its incidence residual, the pairwise
# agreement of the far, mid and initial candidates in Teukolsky normalization, the
# separation of the initial candidate from the selected route, and the candidates'
# split mismatch.
function _up_initial_match_metrics(rational::ComplexRoute, candidates)
    factors = rational.plan.amplitudes.conversion_factors
    transmission = rational.transmission
    selected_raw = _route_raw_triplet(rational)
    far_raw = _candidate_raw_triplet(
        candidates.far, factors, transmission)
    mid_raw = _candidate_raw_triplet(
        candidates.mid, factors, transmission)
    initial_raw = _candidate_raw_triplet(
        candidates.initial, factors, transmission)
    _, far_mid_reflection, far_mid_agreement =
        _raw_triplet_errors(far_raw, mid_raw)
    _, mid_initial_reflection, mid_initial_agreement =
        _raw_triplet_errors(mid_raw, initial_raw)
    _, far_initial_reflection, far_initial_agreement =
        _raw_triplet_errors(far_raw, initial_raw)
    _, _, selected_initial_separation =
        _raw_triplet_errors(selected_raw, initial_raw)
    reflection_agreement = max(far_mid_reflection, mid_initial_reflection, far_initial_reflection)
    initial_residual = _raw_triplet_residual(initial_raw)
    split_mismatch = max(candidates.far.abel_error, candidates.mid.abel_error, candidates.initial.abel_error)
    accepted = isfinite(initial_residual) &&
        initial_residual <= _UP_INITIAL_MATCH_RESIDUAL_MAX &&
        isfinite(far_mid_agreement) &&
        far_mid_agreement <= _UP_INITIAL_MATCH_FAR_MID_AGREEMENT_MAX &&
        isfinite(mid_initial_agreement) &&
        mid_initial_agreement <=
            _UP_INITIAL_MATCH_MID_INITIAL_AGREEMENT_MAX &&
        isfinite(far_initial_agreement) &&
        far_initial_agreement <=
            _UP_INITIAL_MATCH_FAR_INITIAL_AGREEMENT_MAX &&
        isfinite(reflection_agreement) &&
        reflection_agreement <=
            _UP_INITIAL_MATCH_REFLECTION_AGREEMENT_MAX &&
        isfinite(selected_initial_separation) &&
        selected_initial_separation >= _UP_INITIAL_MATCH_SEPARATION_MIN &&
        isfinite(split_mismatch) &&
        split_mismatch <= _UP_INITIAL_MATCH_SPLIT_MISMATCH_MAX
    return (;
        accepted,
        initial_residual,
        far_mid_agreement,
        mid_initial_agreement,
        far_initial_agreement,
        reflection_agreement,
        selected_initial_separation,
        split_mismatch,
    )
end

# A route rebuilt from a full match result of the rational solver (same
# coefficients and settings) chosen by a consensus retry; `extra` holds the
# retry's own diagnostics, appended to the metadata.
function _route_from_match(rational::ComplexRoute, candidate, policy, extra)
    Base.@nospecialize rational candidate extra
    factors = rational.plan.amplitudes.conversion_factors
    transmission = rational.transmission
    incidence = ComplexF64(candidate.incidence)
    reflection = ComplexF64(candidate.reflection)
    teukolsky = _candidate_raw_triplet(candidate, factors, transmission)
    evaluator = ComplexRationalEvaluator(
        rational.state_evaluator.params, rational.state_evaluator.coefficients, rational.state_evaluator.settings,
        candidate.match_x, candidate.match_state,
    )
    horizon_rho = candidate.horizon_seed.path.rho
    infinity_rho = candidate.infinity_seed.path.rho
    rho_match = max(abs(horizon_rho), abs(infinity_rho))
    propagation_score = max(candidate.horizon.max_score, candidate.infinity.max_score)
    metadata = merge(rational.metadata, (;
        match_policy=policy,
        match_rstar=candidate.match_rstar,
        match_x=candidate.match_x,
        xsplit=candidate.match_x,
        xm_match=candidate.match_x,
        control_xm=candidate.match_x,
        control_rhom=rho_match,
        matching_condition=candidate.matching_condition,
        coefficient1_cancellation=candidate.coefficient1_cancellation,
        coefficient2_cancellation=candidate.coefficient2_cancellation,
        horizon_path_kind=candidate.horizon_seed.path.kind,
        horizon_direction=candidate.horizon_seed.path.direction,
        horizon_angle_offset=candidate.horizon_seed.path.angle_offset,
        horizon_rho,
        infinity_rho,
        horizon_coordinate_steps=candidate.horizon_seed.path.accepted_steps,
        infinity_coordinate_steps=candidate.infinity_seed.path.accepted_steps,
        horizon_endpoint_score=candidate.horizon_seed.score,
        infinity_endpoint_score=candidate.infinity_seed.score,
        horizon_patches=candidate.horizon.patches,
        infinity_patches=candidate.infinity.patches,
        patch_count=candidate.patch_count,
        propagation_score,
        abel_ratio=candidate.abel_ratio,
        abel_raw_error=candidate.abel_raw_error,
        abel_error=candidate.abel_error,
        split_mismatch=candidate.abel_error,
        endpoint_states=candidate.endpoint_states,
        extra...,
    ))
    contour = merge(rational.plan.contour, (;
        horizon_direction=ComplexF64(candidate.horizon_seed.path.direction),
        horizon_rho,
        infinity_rho,
        rho_match,
    ))
    matching = merge(rational.plan.matching, (;
        candidate_x=candidate.match_x,
        selected_x=candidate.match_x,
        split_mismatch=candidate.abel_error,
        condition=candidate.matching_condition,
        policy=policy,
    ))
    controls = merge(rational.plan.controls, (;
        xm=candidate.match_x,
        rhom=rho_match,
    ))
    amplitudes = merge(rational.plan.amplitudes, (;
        teukolsky=(transmission=teukolsky[1], incidence=teukolsky[2], reflection=teukolsky[3],),
        raw_gsn_transmission=transmission,
        gsn=(; transmission, incidence, reflection),
    ))
    plan = ComplexRoutePlan(contour, matching, controls, amplitudes, candidate.patch_count)
    return ComplexRoute(
        rational.branch, rational.params, rational.controls, rational.p_solution, evaluator, metadata, plan,
        transmission, incidence, reflection, teukolsky[1], teukolsky[2], teukolsky[3],
    )
end

function _up_initial_match_route(rational::ComplexRoute, candidates, metrics)
    Base.@nospecialize rational candidates metrics
    return _route_from_match(rational, candidates.initial,
        :up_initial_match_consensus, (;
            up_initial_match_scale=candidates.scale,
            up_initial_match_far_rstar=candidates.far_rstar,
            up_initial_match_mid_rstar=candidates.mid_rstar,
            up_initial_match_initial_residual=metrics.initial_residual,
            up_initial_match_far_mid_agreement=metrics.far_mid_agreement,
            up_initial_match_mid_initial_agreement=
                metrics.mid_initial_agreement,
            up_initial_match_far_initial_agreement=
                metrics.far_initial_agreement,
            up_initial_match_reflection_agreement=
                metrics.reflection_agreement,
            up_initial_match_selected_separation=
                metrics.selected_initial_separation,
            up_initial_match_split_mismatch=metrics.split_mismatch,
            rational_match_policy=rational.metadata.match_policy,
            rational_match_x=rational.metadata.match_x,
            rational_matching_condition=rational.metadata.matching_condition,
            rational_coefficient1_cancellation=
                rational.metadata.coefficient1_cancellation,
            rational_coefficient2_cancellation=
                rational.metadata.coefficient2_cancellation,
            rational_patch_count=rational.plan.patch_count,
        ))
end

# s = 2 UP after a condition retry: return to the r* = 0 junction when it agrees
# with two shifted junctions and has a small incidence residual.
function _try_up_initial_match_consensus(rational::ComplexRoute)
    Base.@nospecialize rational
    _up_initial_match_pretrigger(rational) || return rational
    candidates = try
        complex_up_initial_match_candidates(rational.state_evaluator)
    catch caught
        absorbable(caught) || rethrow()
        return rational
    end
    metrics = _up_initial_match_metrics(rational, candidates)
    metrics.accepted || return rational
    return _up_initial_match_route(
        rational, candidates, metrics)
end

@inline function _offpole_match_plateau_pretrigger(rational::ComplexRoute, selected::ComplexRoute)
    _endpoint_amplitude_match(rational) && return false
    rational.params.kappa <= _OFFPOLE_MATCH_PLATEAU_KAPPA_MAX ||
        return false
    if rational.branch == :UP
        _p_up_dual_pretrigger(rational) && return false
        return selected === rational
    end
    rational.branch == :IN && rational.params.s < 0 || return false
    selected === rational && return true
    return _metadata_value(selected.metadata, :backend, nothing) ==
        :direct_gsn_p_consensus
end

# Acceptance of the off-pole plateau candidate: agreement of the plateau members,
# separation from the rational route relative to that agreement, split mismatch, and
# continuity of the rebuilt state across the match point. For IN, when the selected
# member fails the continuity test, a member closer to rstar = 0 that agrees with it
# and passes continuity replaces it.
function _offpole_match_plateau_metrics(rational, candidates)
    agreement = candidates.agreement
    agreement_max = rational.branch == :UP ?
        _OFFPOLE_MATCH_PLATEAU_UP_AGREEMENT_MAX :
        _OFFPOLE_MATCH_PLATEAU_IN_AGREEMENT_MAX
    separation_ratio_min = rational.branch == :UP ?
        _OFFPOLE_MATCH_PLATEAU_UP_SEPARATION_RATIO_MIN :
        _OFFPOLE_MATCH_PLATEAU_IN_SEPARATION_RATIO_MIN
    selected = candidates.selected
    continuity = try
        _offpole_match_plateau_continuity(rational, selected)
    catch caught
        absorbable(caught) || rethrow()
        (xerror=Inf, dxerror=Inf, error=Inf)
    end
    member_agreement = 0.0
    if rational.branch == :IN &&
            continuity.error > _OFFPOLE_MATCH_PLATEAU_CONTINUITY_MAX
        for candidate in candidates.all_candidates
            abs(candidate.match_rstar) < abs(selected.match_rstar) || continue
            _, _, candidate_agreement = _amplitude_pair_errors(
                selected, candidate)
            candidate_agreement <=
                _OFFPOLE_MATCH_PLATEAU_MEMBER_AGREEMENT_MAX || continue
            candidate_continuity = try
                _offpole_match_plateau_continuity(rational, candidate)
            catch caught
                absorbable(caught) || rethrow()
                (xerror=Inf, dxerror=Inf, error=Inf)
            end
            candidate_continuity.error <=
                _OFFPOLE_MATCH_PLATEAU_CONTINUITY_MAX || continue
            selected = candidate
            continuity = candidate_continuity
            member_agreement = candidate_agreement
        end
    end
    _, _, separation = _amplitude_pair_errors(rational, selected)
    separation_ratio = separation /
        max(agreement, floatmin(Float64))
    basic_accepted = isfinite(agreement) && agreement <= agreement_max &&
        isfinite(separation_ratio) && separation_ratio >=
            separation_ratio_min &&
        isfinite(candidates.split_mismatch) &&
        candidates.split_mismatch <=
            _OFFPOLE_MATCH_PLATEAU_SPLIT_MISMATCH_MAX
    accepted = basic_accepted && isfinite(continuity.error) &&
        continuity.error <= _OFFPOLE_MATCH_PLATEAU_CONTINUITY_MAX
    return (;
        accepted,
        selected,
        agreement,
        member_agreement,
        separation,
        separation_ratio,
        split_mismatch=candidates.split_mismatch,
        continuity_x_error=continuity.xerror,
        continuity_dx_error=continuity.dxerror,
        continuity_error=continuity.error,
    )
end

# Continuity of the state across the candidate's match point: X and dX/drstar at
# rstar +- epsilon and +- 2 epsilon are extrapolated to the centre (first-order Taylor
# for X, linear for dX/drstar) and compared with each other and with the centre value,
# relative to their scale.
function _offpole_match_plateau_continuity(rational, candidate)
    evaluator = ComplexRationalEvaluator(
        rational.state_evaluator.params, rational.state_evaluator.coefficients, rational.state_evaluator.settings,
        candidate.match_x, candidate.match_state,
    )
    rstar = candidate.match_rstar
    epsilon = min(1.0e-3,
        max(1.0e-7, 1.0e-6 * max(1.0, abs(rstar))))
    left2 = evaluator(rstar - 2epsilon)
    left = evaluator(rstar - epsilon)
    center = evaluator(rstar)
    right = evaluator(rstar + epsilon)
    right2 = evaluator(rstar + 2epsilon)
    values = (left2[1], left2[2], left[1], left[2], center[1], center[2], right[1], right[2], right2[1], right2[2],)
    all(_finite_complex, values) ||
        return (xerror=Inf, dxerror=Inf, error=Inf)
    left_to_center = left[1] + epsilon * left[2]
    right_to_center = right[1] - epsilon * right[2]
    xscale = max(abs(left_to_center), abs(right_to_center), abs(center[1]), floatmin(Float64))
    left_dx_to_center = 2left[2] - left2[2]
    right_dx_to_center = 2right[2] - right2[2]
    dxscale = max(abs(left_dx_to_center), abs(right_dx_to_center), abs(center[2]), floatmin(Float64))
    xerror = max(
        abs(left_to_center - right_to_center), abs(center[1] - (left_to_center + right_to_center) / 2),
    ) / xscale
    dxerror = max(
        abs(left_dx_to_center - right_dx_to_center), abs(center[2] - (left_dx_to_center + right_dx_to_center) / 2),
    ) / dxscale
    return (; xerror, dxerror, error=max(xerror, dxerror))
end

function _offpole_match_plateau_route(rational::ComplexRoute, selected::ComplexRoute, candidates, metrics)
    Base.@nospecialize rational selected candidates metrics
    return _route_from_match(rational, metrics.selected,
        :offpole_match_plateau, (;
            offpole_match_plateau_triggered=true,
            offpole_match_plateau_accepted=true,
            offpole_match_plateau_candidate_count=candidates.candidate_count,
            offpole_match_plateau_reused_candidate_count=
                candidates.reused_candidate_count,
            offpole_match_plateau_agreement=metrics.agreement,
            offpole_match_plateau_member_agreement=metrics.member_agreement,
            offpole_match_plateau_separation=metrics.separation,
            offpole_match_plateau_separation_ratio=metrics.separation_ratio,
            offpole_match_plateau_split_mismatch=metrics.split_mismatch,
            offpole_match_plateau_continuity_x_error=
                metrics.continuity_x_error,
            offpole_match_plateau_continuity_dx_error=
                metrics.continuity_dx_error,
            offpole_match_plateau_continuity_error=metrics.continuity_error,
            offpole_match_plateau_first_rstar=candidates.first_rstar,
            offpole_match_plateau_second_rstar=candidates.second_rstar,
            offpole_match_plateau_replaced_backend=
                _metadata_value(selected.metadata, :backend, missing),
            offpole_match_plateau_rational_match_policy=
                _metadata_value(rational.metadata, :match_policy, missing),
        ))
end

# Re-match at a ladder of junctions along r* and adopt the best-agreeing match
# when it is continuous across the junction and clearly separated from the
# selected route.
function _try_offpole_match_plateau(rational::ComplexRoute, selected::ComplexRoute, retry_cache=nothing)
    Base.@nospecialize rational selected retry_cache
    _offpole_match_plateau_pretrigger(rational, selected) || return selected
    candidates = try
        complex_offpole_match_plateau_candidate(
            rational.state_evaluator, rational.branch, retry_cache)
    catch caught
        absorbable(caught) || rethrow()
        return selected
    end
    metrics = _offpole_match_plateau_metrics(rational, candidates)
    metrics.accepted || return selected
    if selected !== rational && metrics.separation_ratio >
            _OFFPOLE_MATCH_PLATEAU_P_OVERRIDE_RATIO_MAX
        return selected
    end
    return _offpole_match_plateau_route(
        rational, selected, candidates, metrics)
end

@inline function _up_horizon_in_order_pretrigger(route::ComplexRoute)
    metadata = route.metadata
    hasproperty(metadata, :match_policy) || return false
    hasproperty(metadata, :coefficient1_cancellation) || return false
    cancellation = Float64(metadata.coefficient1_cancellation)
    return route.params.s == -2 &&
        route.branch == :UP &&
        route.params.kappa <= _UP_HORIZON_IN_KAPPA_MAX &&
        metadata.match_policy == :up_condition_retry &&
        cancellation >= _UP_HORIZON_IN_CANCELLATION_MIN
end

function _up_horizon_in_order_metrics(
    rational::ComplexRoute, candidate, confirmation, final_candidate, orders, ; window::Symbol=:upper,
)
    _, _, first_agreement = _amplitude_pair_errors(candidate, confirmation)
    _, _, second_agreement =
        _amplitude_pair_errors(confirmation, final_candidate)
    incidence_error, reflection_error, separation =
        _amplitude_pair_errors(rational, final_candidate)
    split_mismatch = max(candidate.split_mismatch, confirmation.split_mismatch, final_candidate.split_mismatch)
    accepted = isfinite(first_agreement) &&
        first_agreement <= _UP_HORIZON_IN_AGREEMENT_MAX &&
        isfinite(second_agreement) &&
        second_agreement <= _UP_HORIZON_IN_AGREEMENT_MAX &&
        isfinite(separation) &&
        separation >= _UP_HORIZON_IN_SEPARATION_MIN &&
        isfinite(split_mismatch) &&
        split_mismatch <= _UP_HORIZON_IN_SPLIT_MISMATCH_MAX
    return (;
        accepted,
        orders,
        window,
        first_agreement,
        second_agreement,
        incidence_error,
        reflection_error,
        separation,
        split_mismatch,
    )
end

function _up_horizon_in_order_route(rational::ComplexRoute, confirmation::ComplexRoute, candidate, metrics)
    Base.@nospecialize rational confirmation candidate metrics
    factors = confirmation.plan.amplitudes.conversion_factors
    transmission = confirmation.transmission
    incidence = ComplexF64(candidate.incidence)
    reflection = ComplexF64(candidate.reflection)
    teukolsky_transmission = confirmation.teukolsky_transmission
    teukolsky_incidence = ComplexF64(factors.incidence * incidence)
    teukolsky_reflection = ComplexF64(factors.reflection * reflection)
    endpoint_states = (;
        horizon_in=candidate.horizon_in,
        horizon_out=candidate.horizon_out,
        infinity_in=missing,
        infinity_out=candidate.infinity_out,
    )
    propagation_score = max(
        candidate.propagated.max_score,
        Float64(_metadata_value(confirmation.metadata, :propagation_score, 0.0)))
    metadata = merge(confirmation.metadata, (;
        match_policy=:up_horizon_in_order_consensus,
        matching_condition=candidate.matching_condition,
        coefficient1_cancellation=candidate.coefficient1_cancellation,
        coefficient2_cancellation=candidate.coefficient2_cancellation,
        horizon_path_kind=candidate.seed.path.kind,
        horizon_direction=candidate.seed.path.direction,
        horizon_angle_offset=candidate.seed.path.angle_offset,
        horizon_rho=candidate.seed.path.rho,
        horizon_coordinate_steps=candidate.seed.path.accepted_steps,
        horizon_endpoint_score=candidate.seed.score,
        horizon_patches=candidate.propagated.patches,
        patch_count=candidate.patch_count,
        propagation_score,
        abel_ratio=candidate.normalization.ratio,
        abel_raw_error=candidate.normalization.raw_error,
        abel_error=candidate.normalization.corrected_error,
        split_mismatch=candidate.normalization.corrected_error,
        endpoint_states,
        up_horizon_in_order_orders=metrics.orders,
        up_horizon_in_order_window=metrics.window,
        up_horizon_in_order_first_agreement=metrics.first_agreement,
        up_horizon_in_order_second_agreement=metrics.second_agreement,
        up_horizon_in_order_incidence_separation=metrics.incidence_error,
        up_horizon_in_order_reflection_separation=metrics.reflection_error,
        up_horizon_in_order_separation=metrics.separation,
        up_horizon_in_order_split_mismatch=metrics.split_mismatch,
        rational_patch_count=rational.plan.patch_count,
        rational_matching_condition=_metadata_value(
            rational.metadata, :matching_condition, missing),
        rational_coefficient1_cancellation=_metadata_value(
            rational.metadata, :coefficient1_cancellation, missing),
        rational_coefficient2_cancellation=_metadata_value(rational.metadata, :coefficient2_cancellation, missing)))
    contour = merge(confirmation.plan.contour, (;
        horizon_direction=ComplexF64(candidate.seed.path.direction),
        horizon_rho=candidate.seed.path.rho,
    ))
    matching = merge(confirmation.plan.matching, (;
        split_mismatch=candidate.normalization.corrected_error,
        condition=candidate.matching_condition,
        policy=:up_horizon_in_order_consensus,
    ))
    amplitudes = merge(confirmation.plan.amplitudes, (;
        teukolsky=(
            transmission=teukolsky_transmission, incidence=teukolsky_incidence, reflection=teukolsky_reflection,
        ),
        raw_gsn_transmission=transmission,
        gsn=(; transmission, incidence, reflection),
    ))
    plan = ComplexRoutePlan(contour, matching, confirmation.plan.controls, amplitudes, candidate.patch_count)
    return ComplexRoute(
        confirmation.branch, confirmation.params, confirmation.controls, confirmation.p_solution,
        confirmation.state_evaluator, metadata, plan, transmission, incidence, reflection, teukolsky_transmission,
        teukolsky_incidence, teukolsky_reflection,
    )
end

# s = -2 UP near extremal spin after a condition retry: recompute the amplitudes
# with a freshly propagated horizon-in solution at three rational orders
# (from the route order upwards, else from below it), accepted when
# consecutive orders agree.
function _try_up_horizon_in_order_consensus(rational::ComplexRoute, s, l, m, a, omega, branch)
    Base.@nospecialize rational
    _up_horizon_in_order_pretrigger(rational) || return rational
    order = rational.state_evaluator.settings.order
    tolerance = rational.plan.controls.tolerance
    order1 = order + _UP_HORIZON_IN_ORDER_DELTA
    order2 = order1 + _UP_HORIZON_IN_ORDER_DELTA
    candidate = try
        complex_up_horizon_in_candidate(
            rational.state_evaluator, rational.metadata)
    catch caught
        absorbable(caught) || rethrow()
        return rational
    end
    params = rational.state_evaluator.params
    confirmation_route = try
        _complex_rational_route(s, l, m, a, omega, branch; lambda=params.lambda, nu=params.nu, N=order1, tol=tolerance)
    catch caught
        absorbable(caught) || rethrow()
        return rational
    end
    confirmation = try
        complex_up_horizon_in_candidate(
            confirmation_route.state_evaluator, confirmation_route.metadata)
    catch caught
        absorbable(caught) || rethrow()
        return rational
    end
    final_route = try
        _complex_rational_route(s, l, m, a, omega, branch; lambda=params.lambda, nu=params.nu, N=order2, tol=tolerance)
    catch caught
        absorbable(caught) || rethrow()
        return rational
    end
    final_candidate = try
        complex_up_horizon_in_candidate(
            final_route.state_evaluator, final_route.metadata)
    catch caught
        absorbable(caught) || rethrow()
        return rational
    end
    metrics = _up_horizon_in_order_metrics(rational, candidate, confirmation, final_candidate, (order, order1, order2))
    if metrics.accepted
        return _up_horizon_in_order_route(
            rational, final_route, final_candidate, metrics)
    end

    lower0 = order - _UP_HORIZON_IN_LOWER_BACKOFF
    lower0 >= _UP_HORIZON_IN_ORDER_DELTA || return rational
    lower_orders = (lower0, lower0 + _UP_HORIZON_IN_ORDER_DELTA, lower0 + 2 * _UP_HORIZON_IN_ORDER_DELTA,)
    lower_routes = try
        map(lower_orders) do lower_order
            _complex_rational_route(
                s, l, m, a, omega, branch; lambda=params.lambda, nu=params.nu, N=lower_order, tol=tolerance,
            )
        end
    catch caught
        absorbable(caught) || rethrow()
        return rational
    end
    lower_candidates = try
        map(lower_routes) do lower_route
            complex_up_horizon_in_candidate(
                lower_route.state_evaluator, lower_route.metadata)
        end
    catch caught
        absorbable(caught) || rethrow()
        return rational
    end
    lower_metrics = _up_horizon_in_order_metrics(rational, lower_candidates..., lower_orders; window=:lower)
    lower_metrics.accepted || return rational
    return _up_horizon_in_order_route(rational, lower_routes[end], lower_candidates[end], lower_metrics)
end

# Dual-order acceptance metrics (this and the next four functions): a P-equation
# `candidate` at the rational order and a `confirmation` at a higher order are adopted
# when they agree, separate from the two-ray `rational` route and keep a small split
# mismatch; each trigger has its own thresholds, and the negative-imaginary-axis
# variants also compare the states.
function _p_up_dual_metrics(
    rational::ComplexRoute, candidate::ComplexRoute, confirmation::ComplexRoute, confirmation_order::Int,
)
    incidence_error, reflection_error, separation =
        _amplitude_pair_errors(rational, confirmation)
    _, _, agreement = _amplitude_pair_errors(candidate, confirmation)
    candidate_split_mismatch = _route_split_mismatch(candidate)
    confirmation_split_mismatch = _route_split_mismatch(confirmation)
    split_mismatch = max(candidate_split_mismatch, confirmation_split_mismatch)
    direct_residual = _raw_incidence_residual(rational)
    candidate_residual = _raw_incidence_residual(confirmation)
    residual_ratio = candidate_residual /
        max(direct_residual, floatmin(Float64))
    accepted = isfinite(agreement) &&
        agreement <= _P_CONSENSUS_UP_AGREEMENT_MAX &&
        isfinite(separation) &&
        separation >= _P_CONSENSUS_UP_SEPARATION_MIN &&
        isfinite(split_mismatch) &&
        split_mismatch <= _P_CONSENSUS_UP_SPLIT_MISMATCH_MAX
    return (;
        accepted,
        acceptance_kind=:up_dual_order,
        direct_residual,
        candidate_residual,
        residual_ratio,
        incidence_error,
        reflection_error,
        split_mismatch,
        confirmation_order,
        confirmation_agreement=agreement,
        candidate_separation=separation,
        candidate_split_mismatch,
        confirmation_split_mismatch,
    )
end

function _p_contour_metrics(
    rational::ComplexRoute, candidate::ComplexRoute, confirmation::ComplexRoute, confirmation_order::Int,
)
    incidence_error, reflection_error, separation =
        _amplitude_pair_errors(rational, confirmation)
    _, _, agreement = _amplitude_pair_errors(candidate, confirmation)
    candidate_split_mismatch = _route_split_mismatch(candidate)
    confirmation_split_mismatch = _route_split_mismatch(confirmation)
    split_mismatch = max(candidate_split_mismatch, confirmation_split_mismatch)
    direct_residual = _raw_incidence_residual(rational)
    candidate_residual = _raw_incidence_residual(confirmation)
    residual_ratio = candidate_residual /
        max(direct_residual, floatmin(Float64))
    strict_accepted = isfinite(agreement) &&
        agreement <= _P_CONTOUR_ORDER_AGREEMENT_MAX &&
        isfinite(separation) &&
        separation >= _P_CONTOUR_SEPARATION_MIN &&
        isfinite(split_mismatch) &&
        split_mismatch <= _P_CONTOUR_SPLIT_MISMATCH_MAX
    usable_accepted = !strict_accepted &&
        isfinite(agreement) &&
        agreement <= _P_CONTOUR_USABLE_ORDER_AGREEMENT_MAX &&
        isfinite(separation) &&
        separation >= _P_CONTOUR_USABLE_SEPARATION_MIN &&
        isfinite(split_mismatch) &&
        split_mismatch <= _P_CONTOUR_USABLE_SPLIT_MISMATCH_MAX
    accepted = strict_accepted || usable_accepted
    acceptance_kind = strict_accepted ?
        :contour_dual_order : :contour_dual_order_usable
    select_candidate = usable_accepted &&
        candidate_split_mismatch <= confirmation_split_mismatch
    return (;
        accepted,
        acceptance_kind,
        select_candidate,
        direct_residual,
        candidate_residual,
        residual_ratio,
        incidence_error,
        reflection_error,
        split_mismatch,
        confirmation_order,
        confirmation_agreement=agreement,
        candidate_separation=separation,
        candidate_split_mismatch,
        confirmation_split_mismatch,
    )
end

function _p_negative_imaginary_axis_metrics(
    rational::ComplexRoute, candidate::ComplexRoute, confirmation::ComplexRoute, confirmation_order::Int,
)
    incidence_error, reflection_error, separation =
        _unit_pair_errors(rational, confirmation)
    _, _, agreement = _unit_pair_errors(candidate, confirmation)
    state_agreement =
        _principal_p_unit_state_agreement(candidate, confirmation)
    candidate_split_mismatch = _route_split_mismatch(candidate)
    confirmation_split_mismatch = _route_split_mismatch(confirmation)
    split_mismatch = max(candidate_split_mismatch, confirmation_split_mismatch)
    direct_residual = _raw_incidence_residual(rational)
    candidate_residual = _raw_incidence_residual(confirmation)
    residual_ratio = candidate_residual /
        max(direct_residual, floatmin(Float64))
    nonrotating = _p_negative_imaginary_axis_nonrotating(rational)
    state_accepted = nonrotating ||
        (isfinite(state_agreement) &&
            state_agreement <= _P_NEGATIVE_IMAGINARY_AXIS_STATE_AGREEMENT_MAX)
    separation_accepted = nonrotating ||
        (isfinite(separation) && separation >= _P_NEGATIVE_IMAGINARY_AXIS_SEPARATION_MIN)
    accepted = isfinite(agreement) &&
        agreement <= _P_NEGATIVE_IMAGINARY_AXIS_ORDER_AGREEMENT_MAX &&
        state_accepted &&
        separation_accepted
    acceptance_kind = nonrotating ?
        :nia_dual_order_nonrotating : :nia_dual_order
    return (;
        accepted,
        acceptance_kind,
        select_candidate=false,
        direct_residual,
        candidate_residual,
        residual_ratio,
        incidence_error,
        reflection_error,
        split_mismatch,
        state_agreement,
        confirmation_order,
        confirmation_agreement=agreement,
        candidate_separation=separation,
        candidate_split_mismatch,
        confirmation_split_mismatch,
    )
end

function _p_negative_imaginary_axis_build_metrics(
    fallback::ComplexRoute, candidate::ComplexRoute, confirmation::ComplexRoute, confirmation_order::Int,
)
    incidence_error, reflection_error, separation =
        _unit_pair_errors(fallback, confirmation)
    _, _, agreement = _unit_pair_errors(candidate, confirmation)
    state_agreement =
        _principal_p_unit_state_agreement(candidate, confirmation)
    candidate_split_mismatch = _route_split_mismatch(candidate)
    confirmation_split_mismatch = _route_split_mismatch(confirmation)
    split_mismatch = max(candidate_split_mismatch, confirmation_split_mismatch)
    direct_residual = _raw_incidence_residual(fallback)
    candidate_residual = _raw_incidence_residual(confirmation)
    residual_ratio = candidate_residual /
        max(direct_residual, floatmin(Float64))
    accepted = isfinite(agreement) &&
        agreement <= _P_NEGATIVE_IMAGINARY_AXIS_BUILD_ORDER_AGREEMENT_MAX &&
        isfinite(state_agreement) &&
        state_agreement <= _P_NEGATIVE_IMAGINARY_AXIS_BUILD_STATE_AGREEMENT_MAX &&
        isfinite(separation) &&
        separation >= _P_NEGATIVE_IMAGINARY_AXIS_SEPARATION_MIN
    return (;
        accepted,
        acceptance_kind=:nia_build_dual_order,
        select_candidate=false,
        direct_residual,
        candidate_residual,
        residual_ratio,
        incidence_error,
        reflection_error,
        split_mismatch,
        state_agreement,
        confirmation_order,
        confirmation_agreement=agreement,
        candidate_separation=separation,
        candidate_split_mismatch,
        confirmation_split_mismatch,
    )
end

function _p_pole_dual_metrics(
    rational::ComplexRoute, candidate::ComplexRoute, confirmation::ComplexRoute, confirmation_order::Int,
)
    incidence_error, reflection_error, separation =
        _raw_triplet_errors(rational, confirmation)
    _, _, agreement = _raw_triplet_errors(candidate, confirmation)
    candidate_split_mismatch = _route_split_mismatch(candidate)
    confirmation_split_mismatch = _route_split_mismatch(confirmation)
    split_mismatch = max(candidate_split_mismatch, confirmation_split_mismatch)
    direct_residual = _raw_incidence_residual(rational)
    candidate_residual = _raw_incidence_residual(confirmation)
    residual_ratio = candidate_residual /
        max(direct_residual, floatmin(Float64))
    accepted = isfinite(candidate_residual) &&
        candidate_residual <= _P_CONSENSUS_RESIDUAL_MAX &&
        isfinite(residual_ratio) &&
        residual_ratio <= _P_CONSENSUS_POLE_DUAL_RESIDUAL_RATIO_MAX &&
        isfinite(agreement) &&
        agreement <= _P_CONSENSUS_POLE_DUAL_AGREEMENT_MAX &&
        isfinite(separation) &&
        separation >= _P_CONSENSUS_POLE_DUAL_SEPARATION_MIN &&
        isfinite(reflection_error) &&
        reflection_error <=
            _P_CONSENSUS_POLE_DUAL_REFLECTION_ERROR_MAX &&
        isfinite(split_mismatch) &&
        split_mismatch <=
            _P_CONSENSUS_POLE_DUAL_SPLIT_MISMATCH_MAX
    return (;
        accepted,
        acceptance_kind=:pole_dual_order,
        direct_residual,
        candidate_residual,
        residual_ratio,
        incidence_error,
        reflection_error,
        split_mismatch,
        confirmation_order,
        confirmation_agreement=agreement,
        candidate_separation=separation,
        candidate_split_mismatch,
        confirmation_split_mismatch,
    )
end

# Acceptance of a single P-equation candidate against the two-ray route: the pole case
# (small candidate incidence residual, well below the two-ray residual, agreeing
# reflections) or the IN scattering case (comparable residuals, agreeing reflections);
# both also require a small split mismatch.
function _p_consensus_metrics(rational::ComplexRoute, candidate::ComplexRoute)
    direct_residual = _raw_incidence_residual(rational)
    candidate_residual = _raw_incidence_residual(candidate)
    transmission = candidate.teukolsky_transmission
    _finite_complex(transmission) && !iszero(transmission) ||
        return (accepted=false, acceptance_kind=:rejected,
            direct_residual, candidate_residual, residual_ratio=Inf,
            incidence_error=Inf, reflection_error=Inf,
            split_mismatch=Inf)
    alignment = rational.teukolsky_transmission / transmission
    aligned_incidence = alignment * candidate.teukolsky_incidence
    aligned_reflection = alignment * candidate.teukolsky_reflection
    scale = max(
        abs(rational.teukolsky_transmission), abs(rational.teukolsky_reflection), abs(aligned_reflection),
        floatmin(Float64),
    )
    reflection_error = abs(
        rational.teukolsky_reflection - aligned_reflection) / scale
    incidence_error = abs(
        rational.teukolsky_incidence - aligned_incidence) /
        max(scale, abs(rational.teukolsky_incidence),
            abs(aligned_incidence))
    split_value = candidate.plan.matching.split_mismatch
    split_mismatch = split_value === missing ? Inf : Float64(split_value)
    residual_ratio = candidate_residual /
        max(direct_residual, floatmin(Float64))
    pole_accepted = isfinite(candidate_residual) &&
        candidate_residual <= _P_CONSENSUS_RESIDUAL_MAX &&
        candidate_residual <=
            _P_CONSENSUS_RESIDUAL_RATIO_MAX * direct_residual &&
        isfinite(reflection_error) &&
        reflection_error <= _P_CONSENSUS_REFLECTION_ERROR_MAX &&
        isfinite(split_mismatch) &&
        split_mismatch <= _P_CONSENSUS_SPLIT_MISMATCH_MAX
    scattering_accepted = rational.branch == :IN &&
        isfinite(candidate_residual) &&
        candidate_residual >= _P_CONSENSUS_SCATTERING_RESIDUAL_MIN &&
        isfinite(residual_ratio) &&
        _P_CONSENSUS_SCATTERING_RESIDUAL_RATIO_MIN <= residual_ratio <=
            _P_CONSENSUS_SCATTERING_RESIDUAL_RATIO_MAX &&
        isfinite(reflection_error) &&
        reflection_error <=
            _P_CONSENSUS_SCATTERING_REFLECTION_ERROR_MAX &&
        isfinite(split_mismatch) &&
        split_mismatch <= _P_CONSENSUS_SPLIT_MISMATCH_MAX
    accepted = pole_accepted || scattering_accepted
    acceptance_kind = pole_accepted ? :pole_residual :
        (scattering_accepted ? :scattering_cross_branch : :rejected)
    return (; accepted, acceptance_kind, direct_residual,
        candidate_residual, residual_ratio, incidence_error,
        reflection_error, split_mismatch)
end

# The adopted candidate's own error: its distance to the two-ray value plus
# that value's error, relative to the candidate's amplitude (both in
# Teukolsky normalisation, the candidate scaled to the same transmission).
function _p_consensus_errors(rational::ComplexRoute, candidate::ComplexRoute)
    alignment = rational.teukolsky_transmission /
        candidate.teukolsky_transmission
    aligned = alignment .* (candidate.teukolsky_incidence,
        candidate.teukolsky_reflection)
    two_ray = (rational.teukolsky_incidence, rational.teukolsky_reflection)
    return Float64.((abs.(two_ray .- aligned) .+
        amplitude_errors(rational) .* abs.(two_ray)) ./ abs.(aligned))
end

function _p_consensus_route(rational::ComplexRoute, candidate::ComplexRoute, metrics)
    Base.@nospecialize rational candidate metrics
    rational_metadata = rational.metadata
    errors = _p_consensus_errors(rational, candidate)
    metadata = merge(candidate.metadata, (;
        backend=:direct_gsn_p_consensus,
        incidence_error=errors[1],
        reflection_error=errors[2],
        consensus_source=:p_equation,
        consensus_acceptance_kind=metrics.acceptance_kind,
        consensus_direct_residual=metrics.direct_residual,
        consensus_candidate_residual=metrics.candidate_residual,
        consensus_residual_ratio=metrics.residual_ratio,
        consensus_incidence_error=metrics.incidence_error,
        consensus_reflection_error=metrics.reflection_error,
        consensus_split_mismatch=metrics.split_mismatch,
        consensus_confirmation_order=hasproperty(
            metrics, :confirmation_order) ?
            metrics.confirmation_order : missing,
        consensus_confirmation_agreement=hasproperty(
            metrics, :confirmation_agreement) ?
            metrics.confirmation_agreement : missing,
        consensus_state_agreement=hasproperty(
            metrics, :state_agreement) ?
            metrics.state_agreement : missing,
        consensus_candidate_separation=hasproperty(
            metrics, :candidate_separation) ?
            metrics.candidate_separation : missing,
        consensus_candidate_split_mismatch=hasproperty(
            metrics, :candidate_split_mismatch) ?
            metrics.candidate_split_mismatch : missing,
        consensus_confirmation_split_mismatch=hasproperty(
            metrics, :confirmation_split_mismatch) ?
            metrics.confirmation_split_mismatch : missing,
        rational_patch_count=rational.plan.patch_count,
        rational_matching_condition=hasproperty(
            rational_metadata, :matching_condition) ?
            rational_metadata.matching_condition : missing,
        rational_coefficient1_cancellation=hasproperty(
            rational_metadata, :coefficient1_cancellation) ?
            rational_metadata.coefficient1_cancellation : missing,
        rational_coefficient2_cancellation=hasproperty(
            rational_metadata, :coefficient2_cancellation) ?
            rational_metadata.coefficient2_cancellation : missing,
    ))
    return _with(candidate; metadata)
end

# Rebuild the route with the P-equation backend when the rational match looks
# unreliable (amplitude cancellation near a pole, large matching condition or
# split mismatch, the negative imaginary axis); the P-equation route is adopted
# only when its own dual-order or residual checks pass.
function _try_p_consensus(rational::ComplexRoute, s, l, m, a, omega, branch)
    Base.@nospecialize rational
    regular_trigger = _p_consensus_pretrigger(rational)
    pole_dual_trigger = _p_pole_dual_pretrigger(rational)
    up_dual_trigger = _p_up_dual_pretrigger(rational)
    contour_trigger = _p_contour_pretrigger(rational)
    nia_trigger = _p_negative_imaginary_axis_pretrigger(rational)
    controls = rational.plan.controls
    if nia_trigger
        candidate = try
            with_logger(NullLogger()) do
                _complex_p_route(s, l, m, a, omega, branch; N=_P_NEGATIVE_IMAGINARY_AXIS_ORDER, tol=controls.tolerance)
            end
        catch caught
            absorbable(caught) || rethrow()
            nothing
        end
        confirmation_order = _P_NEGATIVE_IMAGINARY_AXIS_ORDER + _P_NEGATIVE_IMAGINARY_AXIS_ORDER_DELTA
        confirmation = try
            with_logger(NullLogger()) do
                _complex_p_route(s, l, m, a, omega, branch; N=confirmation_order, tol=controls.tolerance)
            end
        catch caught
            absorbable(caught) || rethrow()
            nothing
        end
        if candidate !== nothing && confirmation !== nothing
            metrics = _p_negative_imaginary_axis_metrics(
                rational, candidate, confirmation, confirmation_order)
            if metrics.accepted
                return metrics.acceptance_kind ==
                    :nia_dual_order_nonrotating ?
                    _negative_imaginary_axis_p_overlay(
                        rational, confirmation, s, metrics.confirmation_agreement, :same_spin,
                    ) :
                    _p_consensus_route(rational, confirmation, metrics)
            end
        end
    end
    (regular_trigger || pole_dual_trigger || up_dual_trigger ||
        contour_trigger) || return rational
    candidate = try
        with_logger(NullLogger()) do
            _complex_p_route(s, l, m, a, omega, branch; N=controls.N, tol=controls.tolerance)
        end
    catch caught
        absorbable(caught) || rethrow()
        return rational
    end
    if regular_trigger
        metrics = _p_consensus_metrics(rational, candidate)
        metrics.accepted &&
            return _p_consensus_route(rational, candidate, metrics)
    end
    if contour_trigger
        confirmation_order = controls.N + _P_CONSENSUS_UP_ORDER_DELTA
        confirmation = try
            with_logger(NullLogger()) do
                _complex_p_route(s, l, m, a, omega, branch; N=confirmation_order, tol=controls.tolerance)
            end
        catch caught
            absorbable(caught) || rethrow()
            nothing
        end
        if confirmation !== nothing
            metrics = _p_contour_metrics(
                rational, candidate, confirmation, confirmation_order)
            if metrics.accepted
                selected = metrics.select_candidate ?
                    candidate : confirmation
                return _p_consensus_route(rational, selected, metrics)
            end
        end
    end
    if pole_dual_trigger &&
        _route_split_mismatch(candidate) <=
            _P_CONSENSUS_POLE_DUAL_SPLIT_MISMATCH_MAX
        confirmation_order = controls.N + _P_CONSENSUS_UP_ORDER_DELTA
        confirmation = try
            with_logger(NullLogger()) do
                _complex_p_route(s, l, m, a, omega, branch; N=confirmation_order, tol=controls.tolerance)
            end
        catch caught
            absorbable(caught) || rethrow()
            nothing
        end
        if confirmation !== nothing
            metrics = _p_pole_dual_metrics(
                rational, candidate, confirmation, confirmation_order)
            metrics.accepted &&
                return _p_consensus_route(rational, confirmation, metrics)
        end
    end
    up_dual_trigger || return rational
    _route_split_mismatch(candidate) <=
        _P_CONSENSUS_UP_SPLIT_MISMATCH_MAX || return rational
    confirmation_order = controls.N + _P_CONSENSUS_UP_ORDER_DELTA
    confirmation = try
        with_logger(NullLogger()) do
            _complex_p_route(s, l, m, a, omega, branch; N=confirmation_order, tol=controls.tolerance)
        end
    catch caught
        absorbable(caught) || rethrow()
        return rational
    end
    metrics = _p_up_dual_metrics(
        rational, candidate, confirmation, confirmation_order)
    return metrics.accepted ?
        _p_consensus_route(rational, confirmation, metrics) : rational
end

# After a rational build failure near the negative imaginary axis, adopt a
# dual-order P-equation route for the amplitudes when the two orders agree.
function _try_p_negative_imaginary_axis_build_consensus(fallback::ComplexRoute, s, l, m, a, omega, branch)
    _p_negative_imaginary_axis_build_pretrigger(s, a, omega, branch) || return fallback
    tolerance = fallback.plan.controls.tolerance
    candidate = try
        with_logger(NullLogger()) do
            _complex_p_route(s, l, m, a, omega, branch; N=_P_NEGATIVE_IMAGINARY_AXIS_ORDER, tol=tolerance)
        end
    catch caught
        absorbable(caught) || rethrow()
        return fallback
    end
    confirmation_order = _P_NEGATIVE_IMAGINARY_AXIS_ORDER + _P_NEGATIVE_IMAGINARY_AXIS_ORDER_DELTA
    confirmation = try
        with_logger(NullLogger()) do
            _complex_p_route(s, l, m, a, omega, branch; N=confirmation_order, tol=tolerance)
        end
    catch caught
        absorbable(caught) || rethrow()
        return fallback
    end
    if _p_negative_imaginary_axis_nonrotating(fallback)
        _, _, agreement = _unit_pair_errors(candidate, confirmation)
        if isfinite(agreement) &&
                agreement <= _P_NEGATIVE_IMAGINARY_AXIS_ORDER_AGREEMENT_MAX
            return _negative_imaginary_axis_p_overlay(fallback, confirmation, s, agreement, :same_spin)
        end
    end
    metrics = _p_negative_imaginary_axis_build_metrics(
        fallback, candidate, confirmation, confirmation_order)
    return metrics.accepted ?
        _p_consensus_route(fallback, confirmation, metrics) : fallback
end

# Replace the route's incidence and reflection by those of `source_route` (a
# dual-order-checked P-equation route of the same spin or of the partner spin),
# rescaled to the route's transmission; the state evaluator is kept.
function _negative_imaginary_axis_p_overlay(
    route::ComplexRoute, source_route::ComplexRoute, source_spin::Int, agreement, source::Symbol,
)
    factors = route.plan.amplitudes.conversion_factors
    values = (
        route.transmission, route.teukolsky_transmission, factors.transmission, factors.incidence, factors.reflection,
        source_route.transmission, source_route.incidence, source_route.reflection,
    )
    all(_finite_complex, values) || return route
    iszero(route.transmission) && return route
    iszero(factors.transmission) && return route
    iszero(source_route.transmission) && return route

    incidence = ComplexF64(
        route.transmission *
        source_route.incidence / source_route.transmission)
    reflection = ComplexF64(
        route.transmission *
        source_route.reflection / source_route.transmission)
    teukolsky_scale = route.teukolsky_transmission /
        (factors.transmission * route.transmission)
    teukolsky_incidence =
        ComplexF64(factors.incidence * incidence * teukolsky_scale)
    teukolsky_reflection =
        ComplexF64(factors.reflection * reflection * teukolsky_scale)
    all(_finite_complex, (incidence, reflection, teukolsky_incidence, teukolsky_reflection,)) || return route

    metadata = merge(route.metadata, (;
        amplitude_backend=source == :spin_partner ?
            :nonrotating_spin_partner_p : :nonrotating_nia_p,
        nia_p_amplitude_source=source,
        nia_p_source_spin=source_spin,
        nia_p_orders=(
            _P_NEGATIVE_IMAGINARY_AXIS_ORDER, _P_NEGATIVE_IMAGINARY_AXIS_ORDER + _P_NEGATIVE_IMAGINARY_AXIS_ORDER_DELTA,
        ),
        nia_p_order_agreement=agreement,
        nia_p_original_incidence=route.incidence,
        nia_p_original_reflection=route.reflection,
    ))
    amplitudes = merge(route.plan.amplitudes, (;
        teukolsky=merge(route.plan.amplitudes.teukolsky, (;
            incidence=teukolsky_incidence,
            reflection=teukolsky_reflection,
        )),
        gsn=merge(route.plan.amplitudes.gsn, (;
            incidence,
            reflection,
        )),
    ))
    plan = _with(route.plan; amplitudes)
    return _with(route; metadata, plan, incidence, reflection, teukolsky_incidence, teukolsky_reflection)
end

function _try_negative_imaginary_axis_partner(route::ComplexRoute, s, l, m, a, omega, branch)
    _p_negative_imaginary_axis_partner_pretrigger(s, a, omega) || return route
    # Function barrier: the triggered work is compiled only when it runs.
    return Base.inferencebarrier(_negative_imaginary_axis_partner_retry)(
        route, s, l, m, a, omega, branch)
end

# For s < 0 on the negative imaginary axis of a Schwarzschild hole, replace the
# unit-transmission amplitudes by those of the spin partner -s from two
# P-equation orders that agree.
function _negative_imaginary_axis_partner_retry(route, s, l, m, a, omega, branch)
    partner_spin = -s
    tolerance = route.plan.controls.tolerance
    candidate = try
        with_logger(NullLogger()) do
            _complex_p_route(partner_spin, l, m, a, omega, branch; N=_P_NEGATIVE_IMAGINARY_AXIS_ORDER, tol=tolerance)
        end
    catch caught
        absorbable(caught) || rethrow()
        return route
    end
    confirmation = try
        with_logger(NullLogger()) do
            _complex_p_route(
                partner_spin, l, m, a, omega, branch;
                N=_P_NEGATIVE_IMAGINARY_AXIS_ORDER + _P_NEGATIVE_IMAGINARY_AXIS_ORDER_DELTA, tol=tolerance,
            )
        end
    catch caught
        absorbable(caught) || rethrow()
        return route
    end
    _, _, agreement = _unit_pair_errors(candidate, confirmation)
    isfinite(agreement) &&
        agreement <= _P_NEGATIVE_IMAGINARY_AXIS_PARTNER_ORDER_AGREEMENT_MAX || return route
    return _negative_imaginary_axis_p_overlay(
        route, confirmation, partner_spin, agreement, :spin_partner)
end

@inline function _teuk_unit_pair(route::ComplexRoute)
    values = (route.teukolsky_transmission, route.teukolsky_incidence, route.teukolsky_reflection,)
    all(_finite_complex, values) || return nothing
    iszero(route.teukolsky_transmission) && return nothing
    return (
        incidence=ComplexF64(
            route.teukolsky_incidence / route.teukolsky_transmission),
        reflection=ComplexF64(route.teukolsky_reflection / route.teukolsky_transmission))
end

# Lateral connection at `omega` just right of the negative imaginary axis: the UP
# amplitudes there mapped through chi = 1 - i q Bref/Binc of the right-side IN pair
# (q is the axis branch strength), then converted to GSN normalization with the
# target's conversion factors.
function _negative_imaginary_axis_side_pair(s, l, m, a, omega, q, target_factors, in_pair)
    up_route = with_logger(NullLogger()) do
        _complex_rational_route(
            s, l, m, a, omega, :UP)
    end
    up_pair = _teuk_unit_pair(up_route)
    up_pair === nothing && error("nonfinite right-side UP amplitudes")
    iszero(in_pair.incidence) &&
        error("zero right-side Teukolsky incidence")
    chi = ComplexF64(
        1 - im * q * in_pair.reflection / in_pair.incidence)
    teukolsky = (
        incidence=ComplexF64(chi * up_pair.incidence),
        reflection=ComplexF64(chi * up_pair.reflection + im * q / in_pair.incidence))
    values = (
        target_factors.transmission, target_factors.incidence, target_factors.reflection, chi, teukolsky.incidence,
        teukolsky.reflection,
    )
    all(_finite_complex, values) ||
        error("nonfinite NIA lateral connection")
    iszero(target_factors.transmission) &&
        error("zero target transmission conversion factor")
    iszero(target_factors.incidence) &&
        error("zero target incidence conversion factor")
    iszero(target_factors.reflection) &&
        error("zero target reflection conversion factor")
    gsn = (
        incidence=ComplexF64(
            teukolsky.incidence *
            target_factors.transmission / target_factors.incidence),
        reflection=ComplexF64(
            teukolsky.reflection *
            target_factors.transmission / target_factors.reflection),
    )
    all(_finite_complex, (gsn.incidence, gsn.reflection)) ||
        error("nonfinite GSN NIA lateral amplitudes")
    return (gsn=gsn, teukolsky=teukolsky, chi=chi, patch_count=up_route.plan.patch_count,)
end

function _negative_imaginary_axis_in_pair(s, l, m, a, omega, tolerance)
    in_route = with_logger(NullLogger()) do
        _complex_p_route(s, l, m, a, omega, :IN; N=_P_NEGATIVE_IMAGINARY_AXIS_ORDER, tol=tolerance)
    end
    in_confirmation = with_logger(NullLogger()) do
        _complex_p_route(
            s, l, m, a, omega, :IN; N=_P_NEGATIVE_IMAGINARY_AXIS_ORDER + _P_NEGATIVE_IMAGINARY_AXIS_ORDER_DELTA,
            tol=tolerance,
        )
    end
    _, _, in_agreement = _unit_pair_errors(
        in_route, in_confirmation)
    isfinite(in_agreement) &&
        in_agreement <= _P_NEGATIVE_IMAGINARY_AXIS_PARTNER_ORDER_AGREEMENT_MAX ||
        error("right-side IN dual-order certificate rejected")
    in_pair = _teuk_unit_pair(in_confirmation)
    in_pair === nothing && error("nonfinite right-side IN amplitudes")
    return (
        pair=in_pair, order_agreement=in_agreement, patch_count=in_confirmation.plan.patch_count, backend=:p_dual_order,
    )
end

function _negative_imaginary_axis_in_rational(s, l, m, a, omega)
    route = with_logger(NullLogger()) do
        _complex_rational_route(s, l, m, a, omega, :IN; N=_P_NEGATIVE_IMAGINARY_AXIS_ORDER)
    end
    confirmation = with_logger(NullLogger()) do
        _complex_rational_route(
            s, l, m, a, omega, :IN; N=_P_NEGATIVE_IMAGINARY_AXIS_ORDER + _P_NEGATIVE_IMAGINARY_AXIS_ORDER_DELTA,
        )
    end
    _, _, agreement = _unit_pair_errors(route, confirmation)
    isfinite(agreement) &&
        agreement <= _NEGATIVE_IMAGINARY_AXIS_SIDE_AGREEMENT_MAX ||
        error("right-side rational IN dual-order certificate rejected")
    pair = _teuk_unit_pair(confirmation)
    pair === nothing && error("nonfinite rational right-side IN amplitudes")
    return (
        pair=pair, order_agreement=agreement, patch_count=confirmation.plan.patch_count, backend=:rational_dual_order,
    )
end

function _negative_imaginary_axis_side_overlay(route::ComplexRoute, mapped, confirmation, strength, offsets, agreement)
    factors = route.plan.amplitudes.conversion_factors
    iszero(route.transmission) && return route
    iszero(factors.transmission) && return route
    incidence = ComplexF64(
        route.transmission * mapped.gsn.incidence)
    reflection = ComplexF64(
        route.transmission * mapped.gsn.reflection)
    teukolsky_scale = route.teukolsky_transmission /
        (factors.transmission * route.transmission)
    teukolsky_incidence = ComplexF64(
        factors.incidence * incidence * teukolsky_scale)
    teukolsky_reflection = ComplexF64(
        factors.reflection * reflection * teukolsky_scale)
    all(_finite_complex, (incidence, reflection, teukolsky_incidence, teukolsky_reflection,)) || return route

    metadata = merge(route.metadata, (;
        amplitude_backend=:nia_lateral_connection,
        nia_lateral_offsets=offsets,
        nia_lateral_source_agreement=agreement,
        nia_lateral_q=ComplexF64(strength.branch_strength),
        nia_lateral_q_estimated_relerr=strength.estimated_relerr,
        nia_lateral_q_adjacent_error=strength.adjacent_error,
        nia_lateral_chi=mapped.chi,
        nia_lateral_confirmation_chi=confirmation.chi,
        nia_lateral_source_patch_counts=(mapped.patch_count, confirmation.patch_count,),
        nia_lateral_original_incidence=route.incidence,
        nia_lateral_original_reflection=route.reflection,
    ))
    amplitudes = merge(route.plan.amplitudes, (;
        teukolsky=merge(route.plan.amplitudes.teukolsky, (;
            incidence=teukolsky_incidence,
            reflection=teukolsky_reflection,
        )),
        gsn=merge(route.plan.amplitudes.gsn, (;
            incidence,
            reflection,
        )),
    ))
    plan = _with(route.plan; amplitudes)
    return _with(route; metadata, plan, incidence, reflection, teukolsky_incidence, teukolsky_reflection)
end

function _try_negative_imaginary_axis_side(route::ComplexRoute, s, l, m, a, omega)
    _negative_imaginary_axis_side_pretrigger(route) || return route
    # Function barrier: the triggered work is compiled only when it runs.
    return Base.inferencebarrier(_negative_imaginary_axis_side_retry)(route, s, l, m, a, omega)
end

# UP amplitudes just left of the negative imaginary axis (Re omega < 0) of a
# rotating hole from the NIA lateral connection: the MST branch strength q on
# the axis combined with the IN amplitudes at a small positive real offset and
# the UP amplitudes at two such offsets, accepted when the two agree.
function _negative_imaginary_axis_side_retry(route, s, l, m, a, omega)
    omegac = ComplexF64(omega)
    axis_omega = ComplexF64(0, imag(omegac))
    strength = try
        axis_params = gsn_parameters(
            s, l, m, a, axis_omega)
        negative_imaginary_axis_strength_fast(
            s, l, m, a, axis_omega, axis_params.lambda)
    catch caught
        absorbable(caught) || rethrow()
        return route
    end
    strength.certificate_accepted || return route
    q = ComplexF64(strength.branch_strength)
    epsilon = abs(real(omegac))
    offsets = (epsilon, _NEGATIVE_IMAGINARY_AXIS_SIDE_OFFSET_FACTOR * epsilon)
    factors = route.plan.amplitudes.conversion_factors
    tolerance = route.plan.controls.tolerance
    in_source = try
        _negative_imaginary_axis_in_pair(s, l, m, a, ComplexF64(offsets[1], imag(omegac)), tolerance)
    catch caught
        absorbable(caught) || rethrow()
        try
            _negative_imaginary_axis_in_rational(s, l, m, a, ComplexF64(offsets[1], imag(omegac)))
        catch caught
            absorbable(caught) || rethrow()
            return route
        end
    end
    first = try
        _negative_imaginary_axis_side_pair(s, l, m, a, ComplexF64(offsets[1], imag(omegac)), q, factors, in_source.pair)
    catch caught
        absorbable(caught) || rethrow()
        return route
    end
    second = try
        _negative_imaginary_axis_side_pair(s, l, m, a, ComplexF64(offsets[2], imag(omegac)), q, factors, in_source.pair)
    catch caught
        absorbable(caught) || rethrow()
        return route
    end
    _, _, agreement = _amplitude_pair_errors(
        first.gsn, second.gsn)
    isfinite(agreement) &&
        agreement <= _NEGATIVE_IMAGINARY_AXIS_SIDE_AGREEMENT_MAX || return route
    overlaid = _negative_imaginary_axis_side_overlay(
        route, first, second, strength, offsets, agreement)
    overlaid === route && return route
    metadata = merge(overlaid.metadata, (;
        nia_lateral_in_order_agreement=in_source.order_agreement,
        nia_lateral_in_patch_count=in_source.patch_count,
        nia_lateral_in_backend=in_source.backend,
    ))
    return _with(overlaid; metadata)
end

@inline function _pole_reciprocal_pretrigger(route::ComplexRoute)
    route.branch == :IN || return false
    route.params.s > 0 || return false
    route.params.a * route.params.m > 0 || return false
    route.params.kappa <= _POLE_RECIPROCAL_KAPPA_MAX || return false
    route.state_evaluator isa ComplexRationalEvaluator || return false
    _metadata_value(route.metadata, :match_policy, missing) == :rstar_zero ||
        return false
    residual = _raw_incidence_residual(route)
    return _POLE_RECIPROCAL_IN_RESIDUAL_MIN <= residual <=
        _POLE_RECIPROCAL_IN_RESIDUAL_MAX
end

@inline function _relative_complex_error(first, second)
    scale = max(abs(first), abs(second), floatmin(Float64))
    return abs(first - second) / scale
end

function _pole_reciprocal_state_error(in_route::ComplexRoute, up_route::ComplexRoute, scale)
    in_x, in_dx, _ = in_route.state_evaluator(0.0)
    up_x, up_dx, _ = up_route.state_evaluator(0.0)
    scaled_up = (scale * up_x, scale * up_dx)
    in_values = (in_x, in_dx)
    state_scale = max(maximum(abs, in_values), maximum(abs, scaled_up), floatmin(Float64))
    return maximum(abs.(in_values .- scaled_up)) / state_scale
end

@inline function _scaled_rational_state(state, scale)
    return typeof(state)(scale * state.X, scale * state.dXdx)
end

function _pole_reciprocal_route(original::ComplexRoute, up_route::ComplexRoute, confirmation::ComplexRoute, metrics)
    Base.@nospecialize original up_route confirmation metrics
    reflection = ComplexF64(metrics.reflection)
    transmission = ComplexF64(1)
    incidence = ComplexF64(0)
    factors = _amplitude_factors(original.params, :IN)
    teukolsky_transmission = ComplexF64(factors.transmission)
    teukolsky_incidence = ComplexF64(0)
    teukolsky_reflection = ComplexF64(factors.reflection * reflection)

    source_evaluator = up_route.state_evaluator
    match_state = _scaled_rational_state(
        source_evaluator.match_state, reflection)
    evaluator = ComplexRationalEvaluator(
        source_evaluator.params, source_evaluator.coefficients, source_evaluator.settings, source_evaluator.match_x,
        match_state,
    )
    source_endpoints = up_route.metadata.endpoint_states
    infinity_out = _scaled_rational_state(
        source_endpoints.infinity_out, reflection)
    endpoint_states = (;
        horizon_in=missing,
        horizon_out=missing,
        infinity_in=missing,
        infinity_out,
    )

    metadata = merge(up_route.metadata, (;
        match_policy=:exact_pole_reciprocal_up_consensus,
        endpoint_states,
        pole_normalization=:exact_incidence_zero,
        pole_incidence_before=original.incidence,
        pole_teukolsky_incidence_before=original.teukolsky_incidence,
        pole_incidence_residual_before=metrics.in_residual,
        pole_reciprocal_source=:up_dual_order,
        pole_reciprocal_orders=metrics.orders,
        pole_reciprocal_up_residual=metrics.up_residual,
        pole_reciprocal_confirmation_residual=
            metrics.confirmation_residual,
        pole_reciprocal_order_agreement=metrics.order_agreement,
        pole_reciprocal_state_error=metrics.state_error,
        pole_reciprocal_separation=metrics.separation,
        pole_reciprocal_split_mismatch=metrics.split_mismatch,
        pole_reciprocal_original_match_policy=
            _metadata_value(original.metadata, :match_policy, missing),
        pole_reciprocal_original_matching_condition=
            _metadata_value(original.metadata, :matching_condition, missing),
        pole_reciprocal_original_reflection=original.reflection,
        pole_reciprocal_source_endpoint_states=source_endpoints,
        pole_reciprocal_confirmation_match_policy=
            _metadata_value(confirmation.metadata, :match_policy, missing),
    ))
    matching = merge(up_route.plan.matching, (;
        policy=:exact_pole_reciprocal_up_consensus,
    ))
    amplitudes = (;
        teukolsky=(
            transmission=teukolsky_transmission, incidence=teukolsky_incidence, reflection=teukolsky_reflection,
        ),
        conversion_factors=factors,
        raw_gsn_transmission=transmission,
        gsn=(; transmission, incidence, reflection),
    )
    plan = _with(up_route.plan; amplitudes, matching)
    return ComplexRoute(
        :IN, original.params, original.controls, nothing, evaluator, metadata, plan, transmission, incidence,
        reflection, teukolsky_transmission, teukolsky_incidence, teukolsky_reflection,
    )
end

# With pole normalization at an IN pole (s > 0, a*m > 0, near-extremal spin),
# take the reflection amplitude as the reciprocal of the UP reflection, accepted
# when two UP orders agree and the UP route's state matches the IN state.
function _try_exact_pole_reciprocal(route::ComplexRoute, s, l, m, a, omega)
    Base.@nospecialize route
    _pole_reciprocal_pretrigger(route) || return route
    evaluator = route.state_evaluator
    order = evaluator.settings.order
    tolerance = route.plan.controls.tolerance
    up_route = try
        _complex_rational_route(
            s, l, m, a, omega, :UP; lambda=route.params.lambda, nu=evaluator.params.nu, N=order, tol=tolerance,
        )
    catch caught
        absorbable(caught) || rethrow()
        return route
    end
    confirmation_order = order + _POLE_RECIPROCAL_ORDER_DELTA
    confirmation = try
        _complex_rational_route(
            s, l, m, a, omega, :UP; lambda=route.params.lambda, nu=evaluator.params.nu, N=confirmation_order,
            tol=tolerance,
        )
    catch caught
        absorbable(caught) || rethrow()
        return route
    end
    iszero(up_route.reflection) && return route
    reflection = ComplexF64(inv(up_route.reflection))
    all(_finite_complex, (reflection, up_route.reflection, confirmation.reflection,)) || return route
    in_residual = _raw_incidence_residual(route)
    up_residual = _raw_incidence_residual(up_route)
    confirmation_residual = _raw_incidence_residual(confirmation)
    order_agreement = _relative_complex_error(
        up_route.reflection, confirmation.reflection)
    state_error = _pole_reciprocal_state_error(
        route, up_route, reflection)
    separation = _relative_complex_error(route.reflection, reflection)
    split_mismatch = max(_route_split_mismatch(up_route), _route_split_mismatch(confirmation))
    accepted = up_residual <= _POLE_RECIPROCAL_UP_RESIDUAL_MAX &&
        confirmation_residual <= _POLE_RECIPROCAL_UP_RESIDUAL_MAX &&
        order_agreement <= _POLE_RECIPROCAL_ORDER_AGREEMENT_MAX &&
        state_error <= _POLE_RECIPROCAL_STATE_ERROR_MAX &&
        separation >= _POLE_RECIPROCAL_SEPARATION_MIN &&
        split_mismatch <= _POLE_RECIPROCAL_SPLIT_MISMATCH_MAX
    accepted || return route
    metrics = (;
        reflection,
        orders=(order, confirmation_order),
        in_residual,
        up_residual,
        confirmation_residual,
        order_agreement,
        state_error,
        separation,
        split_mismatch,
    )
    return _pole_reciprocal_route(
        route, up_route, confirmation, metrics)
end

function _apply_exact_pole_normalization(route::ComplexRoute)
    Base.@nospecialize route
    incidence = zero(route.incidence)
    teukolsky_incidence = zero(route.teukolsky_incidence)
    # The incidence is set to zero at the root, so its own relative error (the
    # resolved size of a ~1e-13 amplitude) no longer applies. Its error is the
    # discarded value or its uncertainty, whichever is larger, in units of the
    # larger amplitude, as in the pair errors; the reflection error is unchanged.
    raw_errors = try
        amplitude_errors(route)
    catch err
        absorbable(err) || rethrow()
        (NaN, NaN)
    end
    scale = max(abs(route.incidence), abs(route.reflection))
    pole_errors = (Float64(max(raw_errors[1] * abs(route.incidence),
            abs(route.incidence)) / scale), Float64(raw_errors[2]))
    metadata = merge(route.metadata, (;
        incidence_error=pole_errors[1],
        reflection_error=pole_errors[2],
        pole_amplitude_errors=pole_errors,
        pole_incidence_error_before=raw_errors[1],
        pole_normalization=:exact_incidence_zero,
        pole_incidence_before=route.incidence,
        pole_teukolsky_incidence_before=route.teukolsky_incidence,
        pole_incidence_residual_before=_raw_incidence_residual(route),
    ))
    amplitudes = merge(route.plan.amplitudes, (;
        teukolsky=merge(route.plan.amplitudes.teukolsky, (;
            incidence=teukolsky_incidence,
        )),
        gsn=merge(route.plan.amplitudes.gsn, (;
            incidence,
        )),
    ))
    plan = _with(route.plan; amplitudes)
    return _with(route; metadata, plan, incidence, teukolsky_incidence)
end

@inline function _apply_exact_pole_normalization(route::ComplexRoute, requested::Bool)
    return requested ? _apply_exact_pole_normalization(route) : route
end

# Consensus retries for the two-ray rational route, in priority order: the UP
# horizon-in order retry, then a pole dual-order P-equation retry; otherwise
# the UP initial-match retry is preferred over any other accepted P-equation
# retry. A retry is built only when no earlier one has already been returned.
function _select_consensus_retry(rational, s, l, m, a, omega, branch)
    horizon_retry = _try_up_horizon_in_order_consensus(
        rational, s, l, m, a, omega, branch)
    horizon_retry !== rational && return horizon_retry
    p_retry = _try_p_consensus(
        rational, s, l, m, a, omega, branch)
    p_retry !== rational && _metadata_value(
        p_retry.metadata, :consensus_acceptance_kind, nothing) ==
        :pole_dual_order && return p_retry
    initial_match_retry = _try_up_initial_match_consensus(rational)
    return initial_match_retry !== rational ? initial_match_retry : p_retry
end

# Backend dispatch of `complex_route`: `:mst`; `:direct_rational` (the principal-MST
# route on the negative imaginary axis, else the two-ray build followed by the
# consensus retries, the plateau and negative-imaginary-axis overlays and the pole
# reciprocal, with the P-equation fallback when the build fails); `:p_equation`.
# Collects log records so that the P-equation fallback's warnings are
# replayed only when its result is used.
struct _RecordingLogger <: Logging.AbstractLogger
    records::Vector{Any}
    min_level::Logging.LogLevel
end
_RecordingLogger() = _RecordingLogger(Any[],
    Logging.min_enabled_level(Logging.current_logger()))
Logging.min_enabled_level(logger::_RecordingLogger) = logger.min_level
Logging.shouldlog(::_RecordingLogger, args...) = true
Logging.catch_exceptions(::_RecordingLogger) = false
Logging.handle_message(logger::_RecordingLogger, args...; kwargs...) =
    push!(logger.records, (args, kwargs))

function _replay_logs(logger::_RecordingLogger)
    target = Logging.current_logger()
    for (args, kwargs) in logger.records
        level, message, _module, group, id = args[1:5]
        Logging.min_enabled_level(target) <= level &&
            Logging.shouldlog(target, level, _module, group, id) &&
            Logging.handle_message(target, args...; kwargs...)
    end
    return nothing
end

# Above this P-equation split mismatch the P fallback has no usable match.
const _P_ROUTE_UNMATCHED_MISMATCH = 1.0e-6

# Split mismatch of a P route's match (plan.matching, as _route_split_mismatch
# reads it), or `nothing` when the route does not record one.
function _p_split_mismatch(route::ComplexRoute)
    value = route.plan.matching.split_mismatch
    return value === missing ? nothing : Float64(value)
end

# P fallback that returned NaN amplitudes (`nothing`) or a recorded split
# mismatch above _P_ROUTE_UNMATCHED_MISMATCH (or not finite). A route without a
# recorded mismatch is not unmatched.
function _p_route_unmatched(route)
    route === nothing && return true
    mismatch = _p_split_mismatch(route)
    return mismatch !== nothing && !(mismatch <= _P_ROUTE_UNMATCHED_MISMATCH)
end

_p_unmatched_error(route, rational_error) = ErrorException(
    "P-equation route split mismatch $(_p_split_mismatch(route)) is above " *
    "$(_P_ROUTE_UNMATCHED_MISMATCH); no usable match. It was the fallback " *
    "after the two-ray rational build failed: " *
    sprint(showerror, rational_error))

# Negative imaginary axis repairs of the P fallback `original`: the final route
# must not be the unrepaired unmatched P fallback, nor a P route rebuilt by a
# repair step (its own P solution) with an unmatched split. Amplitude overlays
# keep the original P solution and their own acceptance.
function _check_repaired_p_fallback(route, original, rational_error)
    if route === original
        _p_route_unmatched(route) &&
            throw(_p_unmatched_error(route, rational_error))
    elseif route.state_evaluator isa ComplexStateEvaluator &&
            route.p_solution !== original.p_solution &&
            _p_route_unmatched(route)
        throw(_p_unmatched_error(route, rational_error))
    end
    return route
end

# Deferred rational build (`build`, or `nothing`) whose infinity rotation match
# only the relaxed bound accepts, used after the default build failed and the
# P fallback (`p_route`, or `nothing` for NaN amplitudes) has no usable match;
# near-extremal spin can send every infinity ray from every real junction past
# the inner horizon to |x| ~ 1e32, where the ordinary P/Q coefficients
# overflow. Used when its amplitude error is below the P split mismatch;
# `nothing` otherwise.
function _relaxed_rotation_build(build, p_route)
    build === nothing && return nothing
    metadata = build.route.metadata
    _metadata_value(metadata, :match_policy, missing) ==
        :infinity_rotation_relaxed || return nothing
    error_bound = max(_metadata_value(metadata, :incidence_error, Inf),
        _metadata_value(metadata, :reflection_error, Inf))
    p_route === nothing && return build
    p_mismatch = _p_split_mismatch(p_route)
    return p_mismatch === nothing || isnan(p_mismatch) ||
        error_bound < p_mismatch ? build : nothing
end

function _complex_route_impl(
    s::Int, l::Int, m::Int, a, omega, branch; backend::Symbol=:direct_rational,
    controls::Union{Nothing,ComplexControls}=nothing, lambda=nothing, nu=nothing, xm=nothing, rhom=nothing, N=nothing,
    tol=nothing, small_frequency_expansion=nothing, large_frequency_expansion=nothing, pole_normalization::Bool=false,
)
    if backend == :mst
        selected = _complex_mano_suzuki_takasugi_route(
            s, l, m, a, omega, branch; controls, lambda, nu, xm, rhom, N, tol, small_frequency_expansion,
            large_frequency_expansion,
        )
        return _apply_exact_pole_normalization(
            selected, pole_normalization)
    end
    # Controls that fix the route itself (matching point, order, eigenvalue,
    # expansions) are not overridden by retries or fallbacks; a tolerance alone
    # sets accuracy targets, which the retries and fallbacks carry along.
    pinned_controls = controls !== nothing || lambda !== nothing ||
        nu !== nothing || xm !== nothing || rhom !== nothing ||
        N !== nothing || small_frequency_expansion !== nothing ||
        large_frequency_expansion !== nothing
    if backend == :direct_rational
        _, omegac = _validate_mode(s, l, m, a, omega)
        principal_requested = controls === nothing ?
            small_frequency_expansion !== false : controls.small_frequency_expansion !== false
        if _principal_small_frequency_expansion_axis(omegac) && principal_requested
            requested = _requested_controls(controls; xm, rhom, N, tol, small_frequency_expansion,
                large_frequency_expansion)
            requested.rhom === nothing || throw(ArgumentError(
                "rhom is not used by the principal-MST complex route."))
            requested.large_frequency_expansion === true && throw(ArgumentError(
                "complex large_frequency_expansion=true is incompatible with principal-MST small-frequency-expansion."))
            selected = try
                _complex_principal_small_frequency_expansion_route(
                    s, l, m, a, omegac, branch, requested; lambda, nu)
            catch error
                pinned_controls && rethrow()
                _principal_small_frequency_expansion_build_fallback(
                    s, l, m, a, omegac, branch, requested, error)
            end
            return _apply_exact_pole_normalization(
                selected, pole_normalization)
        end
    end
    if backend == :direct_rational
        # A build whose match only the relaxed rotation bound accepts comes
        # back with the default build's exception; it is used only after the
        # P fallback below has no usable match.
        build_error = nothing
        rational_build = try
            _complex_rational_route(
                s, l, m, a, omega, branch; controls, lambda, nu, xm, rhom, N, tol, small_frequency_expansion,
                large_frequency_expansion, return_retry_cache=true, defer_relaxed_rotation=!pinned_controls,
            )
        catch exception
            absorbable(exception) || rethrow()
            build_error = exception
            nothing
        end
        deferred_build = nothing
        if rational_build !== nothing &&
                rational_build.deferred_error !== nothing
            deferred_build = rational_build
            build_error = rational_build.deferred_error
            rational_build = nothing
        end
        if build_error !== nothing
            # The principal small-frequency axis returned above, so only a recognised trigger falls back to P.
            fallback_trigger = _rational_build_fallback_trigger(build_error)
            (pinned_controls || fallback_trigger === nothing) && throw(build_error)
            p_logs = _RecordingLogger()
            p_failure = nothing
            fallback = try
                with_logger(p_logs) do
                    _complex_p_route(s, l, m, a, omega, branch; tol)
                end
            catch p_error
                absorbable(p_error) || rethrow()
                p_error isa ErrorException && startswith(
                    p_error.msg, _P_ROUTE_NAN_AMPLITUDE_ERROR) ||
                    (_replay_logs(p_logs); rethrow())
                p_failure = p_error
                nothing
            end
            # P route without a usable match: take the deferred relaxed
            # rotation build, which then flows into the rational path below.
            relaxed = _p_route_unmatched(fallback) ?
                _relaxed_rotation_build(deferred_build, fallback) : nothing
            if relaxed !== nothing
                rational_build = relaxed
            else
                p_failure === nothing || (_replay_logs(p_logs); throw(
                    ErrorException(p_failure.msg * " It was the fallback " *
                        "after the two-ray rational build failed: " *
                        sprint(showerror, build_error))))
                # An unmatched P result is an error (the principal axis, where the P consensus could still
                # repair the match, returned above).
                _p_route_unmatched(fallback) &&
                    throw(_p_unmatched_error(fallback, build_error))
                _replay_logs(p_logs)
                fallback = _tag_p_build_fallback(
                    fallback, fallback_trigger, sprint(showerror, build_error))
                p_original = fallback
                fallback = _try_p_negative_imaginary_axis_build_consensus(
                    fallback, s, l, m, a, omega, branch)
                fallback = _try_negative_imaginary_axis_partner(
                    fallback, s, l, m, a, omega, branch)
                fallback = _try_negative_imaginary_axis_side(
                    fallback, s, l, m, a, omega)
                _check_repaired_p_fallback(fallback, p_original, build_error)
                return _apply_exact_pole_normalization(
                    fallback, pole_normalization)
            end
        end
        rational = rational_build.route
        pinned_controls && return _apply_exact_pole_normalization(
            rational, pole_normalization)
        selected = _select_consensus_retry(
            rational, s, l, m, a, omega, branch)
        pole_normalization || (selected =
            _try_offpole_match_plateau(
                rational, selected, rational_build.retry_cache))
        selected = _try_negative_imaginary_axis_partner(
            selected, s, l, m, a, omega, branch)
        selected = _try_negative_imaginary_axis_side(
            selected, s, l, m, a, omega)
        if pole_normalization
            reciprocal = _try_exact_pole_reciprocal(
                selected, s, l, m, a, omega)
            reciprocal !== selected && return reciprocal
        end
        return _apply_exact_pole_normalization(
            selected, pole_normalization)
    elseif backend == :p_equation
        lambda === nothing || throw(ArgumentError(
            "lambda is not accepted by the legacy backend=:p_equation builder."))
        nu === nothing || throw(ArgumentError(
            "nu is not accepted by the legacy backend=:p_equation builder."))
        selected = _complex_p_route(
            s, l, m, a, omega, branch; controls, xm, rhom, N, tol, small_frequency_expansion, large_frequency_expansion,
        )
        return _apply_exact_pole_normalization(
            selected, pole_normalization)
    end
    throw(ArgumentError(
        "complex-frequency backend must be :direct_rational, :mst, or " *
        ":p_equation."))
end

# The step of `complex_route` after `_complex_route_impl` that post-processes a route built with default controls,
# with its method in NegativeImaginaryAxisAmplitudes (included after this module). The call keeps its inference barrier.
function _post_route end

"""
    complex_route(s, l, m, a, omega, branch; backend=:direct_rational, kwargs...)

Build the IN or UP GSN solution at complex `omega` (nonzero imaginary part).
`backend = :direct_rational` (default) integrates along two physical r* rays
and matches at a real junction, with consensus retries and fallbacks where the
match is ill-conditioned. For damped IN solutions with a resolved scaled
infinity match, real-radius evaluation can use the matched infinity waves
where outward propagation loses accuracy. The incoming infinity wave can be
continued inward when its local series loses accuracy. Damped UP solutions with
a scaled horizon match can continue the two horizon waves separately through
the interval where the inward march loses accuracy. `:mst` uses the complete
MST representation and `:p_equation` the P-equation builder. Passing route-fixing controls (`xm`, `N`,
`lambda`, `nu`, `small_frequency_expansion`, ...) disables the retries and fallbacks.
`pole_normalization=true` sets the incidence amplitude exactly to zero (for
use at a mode frequency).
"""
function complex_route(
    s::Int, l::Int, m::Int, a, omega, branch; backend::Symbol=:direct_rational,
    controls::Union{Nothing,ComplexControls}=nothing, lambda=nothing, nu=nothing, xm=nothing, rhom=nothing, N=nothing,
    tol=nothing, small_frequency_expansion=nothing, large_frequency_expansion=nothing, pole_normalization::Bool=false,
)
    route = Base.inferencebarrier(_complex_route_impl)(
        s, l, m, a, omega, branch; backend, controls, lambda, nu, xm, rhom, N, tol, small_frequency_expansion,
        large_frequency_expansion, pole_normalization,
    )
    # Route-fixing controls (a tolerance alone only sets accuracy targets) or the pole normalization: as built.
    if backend == :direct_rational && controls === nothing && !pole_normalization &&
            all(isnothing, (lambda, nu, xm, rhom, N, small_frequency_expansion, large_frequency_expansion))
        route = Base.inferencebarrier(_post_route)(route)
    end
    return route.branch === :UP ? _with_up_horizon_continuation(route) : _with_damped_two_wave(route)
end

function _with_damped_two_wave(route::ComplexRoute)
    p = route.params
    # Use only the amplitudes from the independently resolved infinity match.
    # An analytic overlay or pole normalization can change those amplitudes.
    route.branch === :IN && imag(p.omega) < 0 && !iszero(real(p.omega)) &&
        route.state_evaluator isa ComplexRationalEvaluator &&
        get(route.metadata, :amplitude_match_policy, nothing) === :scaled_infinity_endpoint &&
        get(route.metadata, :amplitude_backend, nothing) === :complex_rational &&
        get(route.metadata, :pole_normalization, nothing) === nothing || return route
    errors = amplitude_errors(route)
    all(isfinite, errors) && all(isfinite, (route.teukolsky_incidence, route.teukolsky_reflection)) &&
        !iszero(route.teukolsky_reflection) || return route
    cin = _infinity_in_coefficients(p.s, p.m, p.a, p.omega, p.lambda, 80)
    cout = _infinity_out_coefficients(p.s, p.m, p.a, p.omega, p.lambda, 80)
    waves = TeukolskyTwoWave(p.a, p.omega, p.s, route.teukolsky_incidence,
        route.teukolsky_reflection, cin, cout, p.rplus + 2 * p.kappa)
    # An outward march amplifies relative incoming/outgoing contamination by
    # exp(2 |Im omega| Delta r*). Only check after that can cost half the bits.
    rstar_min = route.metadata.match_rstar + log(inv(eps(Float64))) / (4 * abs(imag(p.omega)))
    inner = route.state_evaluator
    r_min = max(waves.r_two, _compact_r(inner.params, inner.match_x))
    inward = Ref{Union{Nothing,Missing,InwardInfinityWave}}(nothing)
    evaluator = ComplexTwoWaveEvaluator(inner, waves, errors, rstar_min, r_min, inward, ReentrantLock())
    return _with(route; state_evaluator=evaluator)
end

function _build_inward_wave(e::ComplexTwoWaveEvaluator)
    p = e.inner.params
    waves = e.waves
    # A damped incoming wave is stable when integrated inward. Compare chains
    # from two resolved seeds to estimate the continuation error at each radius.
    first_chain = nothing
    first_error = 0.0
    for r in TWO_WAVE_RADII
        r > e.r_min || continue
        rstar = rstar_from_r(p.a, r)
        R, Rp, tail = _infinity_in_component(p.a, p.omega, ComplexF64(r), waves.cin,
            waves.incidence * cis(-p.omega * rstar))
        isfinite(R) && isfinite(Rp) && abs(R) >= floatmin(Float64) || continue
        seed_error = tail * (1 + length(waves.cin) / r * abs(R) / abs(Rp))
        seed_error <= 1e-13 || continue
        chain = teukolsky_taylor_chain_inward(p.s, p.m, p.a, p.omega, p.lambda,
            r, R, Rp, e.r_min)
        chain === nothing && continue
        error = seed_error + eps(Float64) * (1 + abs(p.omega * rstar) + 16 * length(chain.centers))
        first_chain !== nothing && return InwardInfinityWave(first_chain, chain, max(first_error, error))
        first_chain, first_error = chain, error
    end
    return missing
end

function _inward_wave!(e::ComplexTwoWaveEvaluator)
    return lock(e.inward_lock) do
        cached = e.inward[]
        if cached === nothing  # `missing` caches an unavailable continuation.
            cached = _build_inward_wave(e)
            e.inward[] = cached
        end
        return cached
    end
end

function _continued_incoming(e::ComplexTwoWaveEvaluator, r, outgoing, out_tail)
    inward = _inward_wave!(e)
    inward === missing && return nothing
    r <= last(inward.primary.centers) || return nothing
    incoming = SVector(teukolsky_taylor_state(inward.primary, r)...)
    confirmation = SVector(teukolsky_taylor_state(inward.confirmation, r)...)
    check_difference = incoming - confirmation
    shape_budget = sqrt(eps(Float64)) .* (abs.(incoming) + abs.(outgoing))
    all(abs.(check_difference) + inward.error .* abs.(incoming) + out_tail .<= shape_budget) || return nothing
    return (; incoming, inward.error, check_difference)
end

function _damped_two_wave_state(e::ComplexTwoWaveEvaluator, r, rstar, legacy, legacy_radial=nothing)
    r >= e.r_min || return nothing
    waves = _damped_two_wave_components(e.waves, Float64(r), rstar)
    incoming, outgoing = waves.incoming, waves.outgoing
    phase_error = eps(Float64) * (1 + abs(e.waves.omega * rstar))
    in_error, out_error = e.amplitude_errors .+ phase_error
    series = (; incoming, outgoing, in_error=in_error + waves.tail_in,
        out_error=out_error + waves.tail_out, slope_error=waves.slope_in + waves.slope_out,
        check_difference=zero(incoming))

    shape_budget = sqrt(eps(Float64)) .* (abs.(incoming) + abs.(outgoing))
    out_tail = waves.tail_out .* abs.(outgoing) + SVector(0.0, waves.slope_out)
    in_tail = waves.tail_in .* abs.(incoming) + SVector(0.0, waves.slope_in)
    series_resolved = all(in_tail + out_tail .<= shape_budget)
    if !series_resolved && all(out_tail .<= shape_budget)
        continued = _continued_incoming(e, r, outgoing, out_tail)
        if continued !== nothing
            bridge = (; continued.incoming, outgoing, in_error=in_error + continued.error,
                out_error=series.out_error, slope_error=waves.slope_out, continued.check_difference)
            return _compare_two_wave_state(e, r, legacy, legacy_radial, bridge)
        end
    end

    # If the continuation is unavailable, retain the established asymptotic
    # path on the infinity side of the crossover.
    dominance = rstar >= e.rstar_min && all(abs.(incoming) .<= 0.1 .* abs.(outgoing))
    series_resolved || dominance || return nothing
    return _compare_two_wave_state(e, r, legacy, legacy_radial, series)
end

function _compare_two_wave_state(e::ComplexTwoWaveEvaluator, r, legacy, legacy_radial, waves)
    radial = waves.incoming + waves.outgoing
    all(isfinite, radial) || return nothing
    r_errors = waves.in_error * abs.(waves.incoming) + waves.out_error * abs.(waves.outgoing) +
        SVector(0.0, waves.slope_error) + abs.(waves.check_difference)
    r_error = maximum(r_errors ./ abs.(radial))
    isfinite(r_error) || return nothing
    agreement = sqrt(eps(Float64))
    if legacy_radial !== nothing
        # Conversion can lose digits while the original GSN state is still
        # accurate. Compare the actual Teukolsky evaluator in its own units.
        _state_pair_error(legacy_radial, radial) > max(agreement, 8 * r_error) || return nothing
        return (; R=radial[1], Rp=radial[2], r_error)
    end
    p = e.inner.params
    matrix = Teukolsky_radial_function_from_Sasaki_Nakamura_function_conversion_matrix(
        p.s, p.m, p.a, p.omega, p.lambda, Float64(r))
    legacy_state = SVector(legacy.X, legacy.dXdrstar)
    # Preserve a legacy state that agrees with the independently reconstructed
    # one. Require a discrepancy in both representations, well clear of the
    # estimated uncertainty from the amplitudes, tails and transformation.
    _state_pair_error(matrix * legacy_state, radial) > max(agreement, 8 * r_error) || return nothing
    diagonal = matrix[1,1] * matrix[2,2]
    antidiagonal = matrix[2,1] * matrix[1,2]
    determinant = diagonal - antidiagonal
    isfinite(determinant) && !iszero(determinant) || return nothing
    inverse = inv(matrix)
    incoming = inverse * waves.incoming
    outgoing = inverse * waves.outgoing
    gsn = incoming + outgoing
    all(isfinite, gsn) || return nothing
    x_errors = waves.in_error * abs.(incoming) + waves.out_error * abs.(outgoing) +
        abs.(inverse[:, 2]) * waves.slope_error + abs.(inverse * waves.check_difference)
    determinant_error = eps(Float64) * (abs(diagonal) + abs(antidiagonal)) / abs(determinant)
    conversion_error = eps(Float64) * (abs.(inverse) * (abs.(waves.incoming) + abs.(waves.outgoing)))
    x_error = determinant_error + maximum((x_errors + conversion_error) ./ abs.(gsn))
    isfinite(x_error) &&
        _state_pair_error(legacy_state, gsn) > max(agreement, 8 * x_error) || return nothing
    return (X=gsn[1], dXdrstar=gsn[2], x_error=x_error)
end

function _state_at_r(e::ComplexTwoWaveEvaluator, r::Real)
    legacy = _state_at_r(e.inner, r)
    r < e.r_min && return legacy
    state = _damped_two_wave_state(e, r, rstar_from_r(e.waves.a, Float64(r)), legacy)
    state === nothing && return legacy
    return (; state.X, state.dXdrstar, error=state.x_error, patches=legacy.patches)
end

function (e::ComplexTwoWaveEvaluator)(rstar::Real)
    rs = Float64(rstar)
    r = r_from_rstar(e.waves.a, rs)
    legacy = _state_at_r(e.inner, r)
    state = _damped_two_wave_state(e, r, rs, legacy)
    state === nothing && return (legacy.X, legacy.dXdrstar, legacy.error)
    return state.X, state.dXdrstar, state.x_error
end

function (e::ComplexTwoWaveEvaluator)(rstars::AbstractVector{<:Real})
    radii = r_from_rstar.(Ref(e.waves.a), Float64.(rstars))
    states = complex_rational_states_r(e.inner, radii)
    X = getproperty.(states, :X)
    dXdrstar = getproperty.(states, :dXdrstar)
    errors = getproperty.(states, :error)
    for (index, (rstar, r)) in enumerate(zip(rstars, radii))
        state = _damped_two_wave_state(e, r, Float64(rstar), states[index])
        state === nothing && continue
        X[index], dXdrstar[index], errors[index] = state.X, state.dXdrstar, state.x_error
    end
    return X, dXdrstar, errors
end

function _with_up_horizon_continuation(route::ComplexRoute)
    p = route.params
    inner = route.state_evaluator
    imag(p.omega) < 0 && !iszero(real(p.omega)) && inner isa ComplexRationalEvaluator &&
        get(route.metadata, :amplitude_match_policy, nothing) === :scaled_horizon_endpoint &&
        get(route.metadata, :amplitude_backend, nothing) === :complex_rational || return route
    amplitudes = inner.amplitudes[]
    amplitudes !== nothing && all(isfinite, amplitudes) || return route
    # Limit the continuation to the side where an inward walk can amplify
    # contamination by at least the reciprocal square root of roundoff.
    rstar = route.metadata.match_rstar - log(inv(eps(Float64))) / (4 * abs(imag(p.omega)))
    r_max = r_from_rstar(p.a, rstar)
    r_max > p.rplus || return route
    continuation = Ref{Union{Nothing,Missing,UPHorizonContinuation}}(nothing)
    evaluator = ComplexUPHorizonEvaluator(inner, r_max, continuation, ReentrantLock())
    return _with(route; state_evaluator=evaluator)
end

function _build_up_horizon_continuation(e::ComplexUPHorizonEvaluator)
    p = e.inner.params
    return setprecision(BigFloat, UP_HORIZON_PRECISION) do
        C = Complex{BigFloat}
        wide = gsn_parameters(p.s, p.l, p.m, BigFloat(p.a), C(p.omega); lambda=C(p.lambda))
        target = ArbitraryPrecisionRoute.x_from_r(wide, BigFloat(e.r_max))
        primary = ArbitraryPrecisionRoute._horizon_continuations(wide, target, 144, 1 // 2)
        primary === nothing && return missing
        confirmation = ArbitraryPrecisionRoute._horizon_continuations(wide, target, 160, 15 // 32)
        confirmation === nothing && return missing
        return UPHorizonContinuation(wide, primary, confirmation)
    end
end

function _up_horizon_continuation!(e::ComplexUPHorizonEvaluator)
    return lock(e.continuation_lock) do
        if e.continuation[] === nothing
            e.continuation[] = try
                _build_up_horizon_continuation(e)
            catch error
                absorbable(error) || rethrow()
                missing
            end
        end
        return e.continuation[]
    end
end

function _up_horizon_reconstruction(e::ComplexUPHorizonEvaluator, r, legacy; teukolsky=false, check_anchor=false)
    r <= e.r_max || return nothing
    anchor = _horizon_anchor!(e.inner)
    anchored = anchor !== nothing && _compact_x(e.inner.params, r) <= anchor.x
    anchored && !check_anchor && return nothing
    bridge = _up_horizon_continuation!(e)
    bridge === missing && return nothing
    return setprecision(BigFloat, UP_HORIZON_PRECISION) do
        _compare_up_horizon_state(bridge, e.inner.amplitudes[], r, legacy, teukolsky, anchored)
    end
end

function _compare_up_horizon_state(bridge::UPHorizonContinuation, amplitudes, r, legacy, teukolsky, anchored)
    p = bridge.params
    radius = BigFloat(r)
    x = ArbitraryPrecisionRoute.x_from_r(p, radius)
    slope = ArbitraryPrecisionRoute.dx_drstar(p, x, radius)
    incoming, outgoing = map(wave -> wave(x), bridge.primary)
    in_check, out_check = map(wave -> wave(x), bridge.confirmation)
    any(isnothing, (incoming, outgoing, in_check, out_check)) && return nothing
    convert_state(values) = SVector(values[1], slope * values[2])
    waves = map(convert_state, (incoming, outgoing, in_check, out_check))
    if teukolsky
        matrix = Teukolsky_radial_function_from_Sasaki_Nakamura_function_conversion_matrix(
            p.s, p.m, p.a, p.omega, p.lambda, radius)
        waves = map(wave -> matrix * wave, waves)
    end
    inn, out, check_in, check_out = waves
    A, B, dA, dB = amplitudes
    parts = abs.(A * inn) + abs.(B * out)
    combined = A * inn + B * out
    all(isfinite, combined) || return nothing
    roundoff = eps(Float64)
    shape_error = abs.(A * (inn - check_in)) + abs.(B * (out - check_out)) + roundoff .* parts
    agreement = sqrt(roundoff)
    all(shape_error .<= agreement .* abs.(combined)) || return nothing
    errors = shape_error + dA .* abs.(inn) + dB .* abs.(out)
    error = Float64(maximum(errors ./ abs.(combined)))
    # Inside the anchor, the converted legacy value already uses exactly the
    # same matched amplitudes. Their uncertainty is shared by both results.
    comparison_error = anchored ? Float64(maximum(shape_error ./ abs.(combined))) : error
    result = ComplexF64.(combined)
    isfinite(error) && all(isfinite, result) &&
        _state_pair_error(legacy, result) > max(agreement, 8 * comparison_error) || return nothing
    return (; result, error)
end

function _state_at_r(e::ComplexUPHorizonEvaluator, r::Real)
    legacy = _state_at_r(e.inner, r)
    state = _up_horizon_reconstruction(e, r, (legacy.X, legacy.dXdrstar))
    state === nothing && return legacy
    return (X=state.result[1], dXdrstar=state.result[2], error=state.error, patches=legacy.patches)
end

function (e::ComplexUPHorizonEvaluator)(rstar::Real)
    state = _state_at_r(e, r_from_rstar(e.inner.params.a, Float64(rstar)))
    return state.X, state.dXdrstar, state.error
end

function (e::ComplexUPHorizonEvaluator)(rstars::AbstractVector{<:Real})
    radii = r_from_rstar.(Ref(e.inner.params.a), Float64.(rstars))
    states = complex_rational_states_r(e.inner, radii)
    X = getproperty.(states, :X)
    dXdrstar = getproperty.(states, :dXdrstar)
    errors = getproperty.(states, :error)
    for (i, r) in enumerate(radii)
        state = _up_horizon_reconstruction(e, r, (X[i], dXdrstar[i]))
        state === nothing && continue
        X[i], dXdrstar[i], errors[i] = state.result[1], state.result[2], state.error
    end
    return X, dXdrstar, errors
end

# GSN state (X, dXdrstar, error) of a route at a real radius r > rplus.
complex_route_state_r(route::ComplexRoute, r::Real) =
    _state_at_r(route.state_evaluator, r)

# The callable rstar -> (X, dXdrstar, error) of a route.
complex_gsn_solution_rstar(route::ComplexRoute) = route.state_evaluator

struct ComplexTeukolskyPair{R,C,T}
    route::R
    converter::C
    inv_scale::T
    use_two_wave::Bool
end

@inline function _teukolsky_state(evaluator::ComplexTeukolskyPair, r::Real)
    route = evaluator.route
    source = route.state_evaluator
    inner = source isa Union{ComplexTwoWaveEvaluator,ComplexUPHorizonEvaluator} ? source.inner : source
    state = _state_at_r(inner, r)
    p = route.params
    x = (Float64(r) - p.rplus) / (Float64(r) - p.rminus)
    dxdrstar = dx_drstar(p, x)
    iszero(dxdrstar) && throw(DomainError(
        r, "ISEM complex Teukolsky evaluation requires a finite exterior radius."))
    dXdx = state.dXdrstar / dxdrstar
    R, Rp = evaluator.converter(r, state.X, dXdx)
    if source isa ComplexTwoWaveEvaluator && evaluator.use_two_wave && r >= source.r_min
        rstar = rstar_from_r(p.a, Float64(r))
        reconstructed = _damped_two_wave_state(source, r, rstar, state, (R, Rp))
        reconstructed === nothing || return (
            R=evaluator.inv_scale * reconstructed.R,
            Rp=evaluator.inv_scale * reconstructed.Rp, error=reconstructed.r_error)
    end
    # Near the horizon the conversion can cancel strongly (for s = -2 the
    # ingoing R ~ Delta^2 comes from terms of size one), multiplying the state's
    # error; there the horizon series with the route's Teukolsky amplitudes is
    # used when its error (the amplitudes' errors) is the smaller.
    value_part = evaluator.converter(r, state.X, zero(dXdx))
    derivative_part = evaluator.converter(r, zero(state.X), dXdx)
    cancellation = max(
        (abs(value_part[1]) + abs(derivative_part[1])) / abs(R),
        (abs(value_part[2]) + abs(derivative_part[2])) / abs(Rp))
    conversion_error = state.error * cancellation + eps(Float64) * cancellation
    legacy = (
        R=evaluator.inv_scale * R, Rp=evaluator.inv_scale * Rp,
        error=isfinite(conversion_error) ? conversion_error : Inf,
    )
    used_horizon_series = false
    if Float64(r) - p.rplus < 2 * p.kappa && conversion_error > eps(Float64)
        series = _teukolsky_horizon_state(evaluator, r)
        if series !== nothing && series.error < conversion_error
            legacy = series
            used_horizon_series = true
        end
    end
    if source isa ComplexUPHorizonEvaluator && evaluator.use_two_wave && r <= source.r_max
        comparison = (legacy.R / evaluator.inv_scale, legacy.Rp / evaluator.inv_scale)
        reconstructed = _up_horizon_reconstruction(source, r, comparison;
            teukolsky=true, check_anchor=!used_horizon_series && legacy.error > sqrt(eps(Float64)))
        reconstructed === nothing || return (
            R=evaluator.inv_scale * reconstructed.result[1],
            Rp=evaluator.inv_scale * reconstructed.result[2], error=reconstructed.error)
    end
    return legacy
end

function _teukolsky_horizon_state(evaluator::ComplexTeukolskyPair, r::Real)
    route = evaluator.route
    p = route.params
    incoming, outgoing = _teukolsky_horizon_components(
        p.s, p.m, p.a, p.omega, p.lambda, r)
    if route.branch == :IN
        tail = max(incoming.tail, outgoing.tail)
        isfinite(tail) || return nothing
        A = route.teukolsky_transmission
        R = evaluator.inv_scale * A * incoming.R
        Rp = evaluator.inv_scale * A * incoming.Rp
        return (R=R, Rp=Rp, error=tail)
    end
    # The horizon coefficients of the solution the state evaluator represents
    # (they differ from the route's amplitudes when an analytic overlay
    # replaced those), in the route's Teukolsky normalization.
    A = route.teukolsky_reflection
    B = route.teukolsky_incidence
    incidence_error, reflection_error = amplitude_errors(route)
    evaluator_state = route.state_evaluator
    evaluator_state isa ComplexUPHorizonEvaluator && (evaluator_state = evaluator_state.inner)
    if evaluator_state isa ComplexRationalEvaluator &&
            evaluator_state.amplitudes[] !== nothing &&
            !iszero(route.reflection) && !iszero(route.incidence)
        a, b, da, db = evaluator_state.amplitudes[]
        A *= a / route.reflection
        B *= b / route.incidence
        reflection_error = da / abs(a)
        incidence_error = db / abs(b)
    end
    inn = A * SVector(incoming.R, incoming.Rp)
    out = B * SVector(outgoing.R, outgoing.Rp)
    state = inn + out
    # A finite tail can still be larger than the series sum. Test truncation
    # and cancellation of both components in the actual value and derivative.
    roundoff = eps(Float64)
    in_shape = SVector(incoming.tail + roundoff * incoming.cancellation,
        incoming.slope_tail + roundoff * incoming.slope_cancellation)
    out_shape = SVector(outgoing.tail + roundoff * outgoing.cancellation,
        outgoing.slope_tail + roundoff * outgoing.slope_cancellation)
    shape_error = abs.(inn) .* in_shape + abs.(out) .* out_shape
    all(shape_error .<= sqrt(roundoff) .* abs.(state)) || return nothing
    errors = shape_error + reflection_error .* abs.(inn) + incidence_error .* abs.(out)
    error = maximum(errors ./ abs.(state))
    return (R=evaluator.inv_scale * state[1], Rp=evaluator.inv_scale * state[2],
        error=isfinite(error) ? error : Inf)
end

function (evaluator::ComplexTeukolskyPair)(r::Real)
    state = _teukolsky_state(evaluator, r)
    return state.R, state.Rp
end


struct ComplexTeukolskyTuple{P,E,F}
    params::P
    pair::E
    d2R::F
end

function (evaluator::ComplexTeukolskyTuple)(r::Real)
    state = _teukolsky_state(evaluator.pair, r)
    p = evaluator.params
    Rpp = evaluator.d2R(r, state.R, state.Rp,
        p.s, p.a, p.omega, p.m, p.lambda)
    return state.R, state.Rp, Rpp, state.error
end

function complex_gsn_solution_rstar(route::ConjugatedRoute{R}) where {R<:ComplexRoute}
    source = complex_gsn_solution_rstar(route.route)
    return rstar -> begin
        X, dXdrstar, error = source(rstar)
        return conj(X), conj(dXdrstar), error
    end
end

function _public_match_rstar(route::ComplexRoute, backend)
    backend == :direct_gsn_two_ray_rational &&
        return _metadata_value(route.metadata, :match_rstar, missing)
    selected_x = route.plan.matching.selected_x
    selected_x === missing && return missing
    p = route.params
    candidate_r = p.rplus - 2 * p.kappa * selected_x
    iszero(imag(candidate_r)) && real(candidate_r) > p.rplus ||
        return missing
    return rstar_from_r(p.a, real(candidate_r))
end

# Horizon resonance: `order` is the exponent difference 2i (rplus/kappa) p of the two
# horizon solutions when it is a positive integer, else 0; `threshold` marks p = 0.
function _complex_horizon_resonance(params::ComplexParameters)
    iszero(params.p) && return (order=0, threshold=true)
    # the IN detuning from K+ in fma form and the classification of the complex-rational horizon series
    return (order=_horizon_resonant_order(_horizon_resonance_data(params, :in)), threshold=false)
end

function _complex_amplitude_observable(route::ComplexRoute)
    explicit = _metadata_value(
        route.metadata, :amplitude_observable, nothing)
    explicit === nothing || return explicit
    resonance = _complex_horizon_resonance(route.params)
    resonance.threshold &&
        return :threshold_log_connection_coefficients
    resonance.order > 0 &&
        return :resonant_horizon_connection_coefficients
    return :plane_wave_amplitudes
end

# GSNRadialFunction of a complex route in unit-GSN-transmission normalization; its
# numerical metadata mirrors the real-frequency fields (regimes, orders, patch counts)
# and adds the complex backend's retry, fallback and MST diagnostics.
function _complex_gsn_wrapper(route::ComplexRoute)
    p = route.params
    backend = _metadata_value(
        route.metadata, :backend, :p_equation_complex_contour)
    rsmp = _public_match_rstar(route, backend)
    N = route.plan.controls.N
    order = N === nothing ? missing : Int(N)
    horizon_resonance = _complex_horizon_resonance(route.params)
    matching = route.plan.matching
    selected_x = _metadata_value(matching, :selected_x, missing)
    match_policy = _metadata_value(
        matching, :policy,
        _metadata_value(route.metadata, :match_policy, :unknown))
    small_frequency_expansion = _metadata_value(route.plan.controls, :small_frequency_expansion, false)
    large_frequency_expansion = _metadata_value(route.plan.controls, :large_frequency_expansion, false)
    horizon_patches = Int(_metadata_value(
        route.metadata, :horizon_patches, 0))
    infinity_patches = Int(_metadata_value(
        route.metadata, :infinity_patches, 0))
    ordinary_patches = max(
        0, route.plan.patch_count - horizon_patches - infinity_patches)
    anchor_backend = backend == :direct_gsn_mst_anchor
    full_mst_backend = backend == :direct_gsn_full_mst
    spin_regime = p.kappa <= 0.02 ? :near_extreme : :regular
    numerical_metadata = (
        backend,
        amplitude_backend=_metadata_value(
            route.metadata, :amplitude_backend, :complex_rational),
        branch=route.branch,
        route_plan=route.plan,
        xm=selected_x,
        patch_count=route.plan.patch_count,
        small_frequency_expansion,
        large_frequency_expansion,
        frequency_regime=full_mst_backend ? :mst_full :
            anchor_backend ? :mst_anchor : :complex,
        frequency_reason=backend,
        spin_regime,
        spin_reason=spin_regime,
        endpoint_representation=full_mst_backend ? :physical_mst :
            anchor_backend ? :mst : backend,
        propagation_representation=full_mst_backend ? :direct_mst :
            anchor_backend ? :ordinary_taylor : :complex_rational,
        matching_representation=match_policy,
        match_policy,
        match_error=_complex_match_error(route),
        control_tolerance=route.plan.controls.tolerance,
        horizon_endpoint_score=_metadata_value(
            route.metadata, :horizon_endpoint_score, missing),
        infinity_endpoint_score=_metadata_value(
            route.metadata, :infinity_endpoint_score, missing),
        propagation_score=_metadata_value(
            route.metadata, :propagation_score, missing),
        horizon_path_kind=_metadata_value(
            route.metadata, :horizon_path_kind, missing),
        horizon_coordinate_steps=_metadata_value(
            route.metadata, :horizon_coordinate_steps, missing),
        infinity_horizon_winding=_metadata_value(
            route.metadata, :infinity_horizon_winding, 0),
        horizon_monodromy=_metadata_value(
            route.metadata, :horizon_monodromy, one(ComplexF64)),
        eikonal_candidate=false,
        horizon_order=order,
        ordinary_order=order,
        infinity_out_order=order,
        infinity_in_order=order,
        ordinary_patches,
        eikonal_patches=0,
        endpoint_patches=0,
        horizon_patches,
        infinity_patches,
        solution_scale=1.0,
        unit_pair_available=true,
        unit_state_available=true,
        normalization=:unit_gsn_transmission,
        horizon_in_representation=_metadata_value(
            route.metadata, :horizon_in_representation, missing),
        horizon_out_representation=_metadata_value(
            route.metadata, :horizon_out_representation, missing),
        horizon_resonance_order=_metadata_value(
            route.metadata, :horizon_resonance_order,
            horizon_resonance.order),
        amplitude_observable=_complex_amplitude_observable(route),
        fallback_from=_metadata_value(
            route.metadata, :fallback_from, missing),
        fallback_trigger=_metadata_value(
            route.metadata, :fallback_trigger, missing),
        rational_build_error=_metadata_value(
            route.metadata, :rational_build_error, missing),
        mst_nu=_metadata_value(route.metadata, :mst_nu, missing),
        mst_nu_offset=_metadata_value(
            route.metadata, :mst_nu_offset, missing),
        mst_representation=_metadata_value(
            route.metadata, :mst_representation, missing),
        mst_amplitude_certificate=_metadata_value(
            route.metadata, :mst_amplitude_certificate, missing),
        mst_amplitude_precision_bits=_metadata_value(
            route.metadata, :mst_amplitude_precision_bits, missing),
        mst_nu_residual=_metadata_value(
            route.metadata, :mst_nu_residual, missing),
        mst_amplitude_truncation=_metadata_value(
            route.metadata, :mst_amplitude_truncation, missing),
        mst_amplitude_condition=_metadata_value(
            route.metadata, :mst_amplitude_condition, missing),
        mst_anchor_error=_metadata_value(
            route.metadata, :mst_anchor_error, missing),
        mst_anchor_residual=_metadata_value(
            route.metadata, :mst_anchor_residual, missing),
        mst_anchor_tail=_metadata_value(
            route.metadata, :mst_anchor_tail, missing), derivative_coordinate=:rstar,
            stored_normalization=:unit_gsn_transmission, _complex_route_certificate(route)...,
    )
    mode = Mode(p.s, p.l, p.m, p.a, p.omega, p.lambda)
    return GSNRadialFunction(
        mode,
        _boundary_condition(route.branch),
        missing,
        missing,
        rsmp,
        order,
        order,
        route.transmission,
        route.incidence,
        route.reflection,
        numerical_metadata,
        missing,
        complex_gsn_solution_rstar(route),
        UNIT_GSN_TRANS,
        "ISEM",
    )
end

# Estimated error of the route's match (larger of the matched incidence and
# reflection errors), whatever backend supplied the amplitudes; missing when
# not recorded.
function _complex_match_error(route::ComplexRoute)
    errors = (_metadata_value(route.metadata, :incidence_error, missing),
        _metadata_value(route.metadata, :reflection_error, missing))
    any(ismissing, errors) && return missing
    # When the analytic amplitudes replaced a match whose own amplitude errors are not finite, the match enters only
    # through the state: its split (Abel) mismatch and the real-axis anchor stand in for the discarded amplitude errors.
    if !all(isfinite, errors) &&
            _metadata_value(route.metadata, :amplitude_backend, nothing) == :complex_mst_analytic
        state = (_metadata_value(route.metadata, :abel_error, missing),
            _metadata_value(route.metadata, :split_mismatch, missing),
            _metadata_value(route.metadata, :real_axis_state_anchor_projective_error, missing))
        any(ismissing, state) || return Float64(maximum(state))
    end
    return Float64(maximum(_certificate_amplitude_errors(route, Float64.(errors))))
end

# Certification fields of the GSN metadata (see ISEM.certificate): a second pass stores certified = false, its
# estimate and stages in the route metadata; a strict route's estimate is its larger amplitude error (NaN when the
# estimate cannot be formed).
# Every matching strategy contributes to the final error, including a route
# returned after a relaxed patch limit. This changes only the certificate.
# Amplitude errors for the certificate, in units of the larger amplitude as in
# the pair errors: near a mode the incidence is small, and its own relative
# error says only how well its size relative to the reflection is resolved.
# An exact pole normalization already records them in these units.
function _certificate_amplitude_errors(route::ComplexRoute, errors)
    _metadata_value(route.metadata, :pole_normalization, nothing) ===
        :exact_incidence_zero && return errors
    amplitudes = (abs(route.incidence), abs(route.reflection))
    scale = maximum(amplitudes)
    (isfinite(scale) && scale > 0) || return errors
    return errors .* (amplitudes ./ scale)
end

function _complex_route_certificate(route::ComplexRoute)
    certificate = _complex_amplitude_certificate(route)
    match_error = _complex_match_error(route)
    return _finalize_complex_certificate(certificate, match_error,
        route.plan.controls.tolerance)
end

function _finalize_complex_certificate(certificate, match_error, tolerance)
    estimate = match_error === missing ? certificate.estimated_error :
        max(certificate.estimated_error, match_error)
    if !isfinite(estimate) || estimate >= 1e-2
        error("ISEM complex route has unusable estimated_error=$estimate; " *
            "a finite estimate below 0.01 is required.")
    end
    within_tolerance = estimate <= tolerance
    if !within_tolerance
        @warn "ISEM complex result not certified: estimated_error=$estimate exceeds tolerance=$tolerance." maxlog=1
    end
    return merge(certificate, (certified=certificate.certified && within_tolerance,
        estimated_error=estimate))
end

function _complex_amplitude_certificate(route::ComplexRoute)
    _metadata_value(route.metadata, :certified, true) || return (certified=false,
        estimated_error=Float64(_metadata_value(route.metadata, :estimated_error, NaN)),
        uncertified_stages=_metadata_value(route.metadata, :uncertified_stages, ()))
    error = try
        maximum(_certificate_amplitude_errors(route, amplitude_errors(route)))
    catch err
        absorbable(err) || rethrow()
        NaN
    end
    return (certified=true, estimated_error=Float64(error), uncertified_stages=())
end

# Wrap a complex route as a GSNRadialFunction (solver label "ISEM").
function complex_gsn_radial_function(route::ComplexRoute)
    return _complex_gsn_wrapper(route)
end

function _teukolsky_scale(route::ComplexRoute, normalize)
    if normalize == :teukolsky
        scale = route.teukolsky_transmission
        _finite_complex(scale) && !iszero(scale) || throw(ArgumentError(
            "unit-Teukolsky normalization requires finite nonzero transmission."))
        return scale, UNIT_TEUKOLSKY_TRANS
    elseif normalize == :gsn
        return one(route.transmission), UNIT_GSN_TRANS
    end
    throw(ArgumentError("normalize must be :teukolsky or :gsn."))
end

function route_teukolsky_solution(route::ComplexRoute; normalize=:teukolsky, scale=nothing, converter=nothing)
    p = route.params
    scale_value = scale === nothing ? first(_teukolsky_scale(route, normalize)) : scale
    pair_converter = converter === nothing ?
        _teukolsky_converter(p) : converter
    pair = ComplexTeukolskyPair(
        route, pair_converter, inv(scale_value), converter === nothing)
    transformation = _matching_transformation_module()
    tuple_value = ComplexTeukolskyTuple(
        p, pair, getfield(transformation, :d2R))
    radial_value = TeukolskyRadialEvaluator(pair)
    return TeukolskySolution(tuple_value, pair, radial_value)
end

function teukolsky_radial_function(route::ComplexRoute; normalize=:teukolsky)
    scale, convention = _teukolsky_scale(route, normalize)
    solution = route_teukolsky_solution(
        route; normalize, scale)
    p = route.params
    mode = Mode(
        p.s, p.l, p.m, p.a, p.omega, p.lambda)
    return TeukolskyRadialFunction(
        mode, _boundary_condition(route.branch), route.teukolsky_transmission / scale,
        route.teukolsky_incidence / scale, route.teukolsky_reflection / scale, route.p_solution,
        complex_gsn_radial_function(route), solution, convention,
    )
end

y_branch_supported(route::ComplexRoute) =
    (route.params.s == -2 && route.branch == :IN) ||
    (route.params.s == 2 && route.branch == :UP)

function _check_y_branch(route::ComplexRoute)
    y_branch_supported(route) && return nothing
    error("ISEM Y transformation supports only s = -2 with IN and s = +2 with UP.")
end

function _y_amplitudes(route::ComplexRoute)
    _check_y_branch(route)
    return (
        trans=route.teukolsky_transmission, incidence=route.teukolsky_incidence, reflection=route.teukolsky_reflection,
    )
end

function route_y_solution(route::ComplexRoute; amplitudes=nothing)
    _check_y_branch(route)
    p = route.params
    iszero(p.omega) && error("ISEM Y transformation requires nonzero omega.")
    amps = amplitudes === nothing ? _y_amplitudes(route) : amplitudes
    transformation = _matching_transformation_module()
    matrix = r ->
        Teukolsky_radial_function_from_Sasaki_Nakamura_function_conversion_matrix(
            p.s, p.m, p.a, p.omega, p.lambda, r)
    return getfield(transformation, :GSN_to_Y_solution_from_matrix)(
        r -> rstar_from_r(p.a, r), matrix, complex_gsn_solution_rstar(route), p.s, p.m, p.a, p.omega, p.lambda,
        amps.trans,
    )
end

function y_radial_function(route::ComplexRoute)
    _check_y_branch(route)
    certificate = _complex_route_certificate(route)
    isem = _isem_module()
    y_type = getfield(isem, :YRadialFunction)
    amps = _y_amplitudes(route)
    y_solution = route_y_solution(route; amplitudes=amps)
    if !certificate.certified
        y_solution = getfield(isem, :Certification).UncertifiedSolution(
            y_solution, certificate.estimated_error, certificate.uncertified_stages)
    end
    x_state = complex_gsn_solution_rstar(route)
    x_solution = r -> x_state(rstar_from_r(route.params.a, r))[1]
    y_scalar = r -> y_solution(r)[1]
    p = route.params
    mode = Mode(
        p.s, p.l, p.m, p.a, p.omega, p.lambda)
    p_solution = route.p_solution isa Function ? route.p_solution : missing
    return y_type(
        mode, _boundary_condition(route.branch), amps.trans, amps.incidence, amps.reflection, p_solution, missing,
        x_solution, y_scalar, y_solution, UNIT_TEUKOLSKY_TRANS,
    )
end

complex_gsn_radial_function(route::ConjugatedRoute{R}) where {R<:ComplexRoute} = gsn_radial_function(route)

# Complex-omega method of `radial_route`: a zero imaginary part is forwarded to the
# real-frequency route; with default controls and Re omega < 0 (including -0.0) the
# route is built at (-m, -conj(omega)) and returned as a ConjugatedRoute; otherwise
# `complex_route` is called with `:auto` expansion switches mapped to `nothing`.
function radial_route(
    s::Integer, l::Integer, m::Integer, a, omega::Complex, branch=:IN; lambda=nothing, nu=nothing, controls=nothing,
    small_frequency_expansion=:auto, large_frequency_expansion=:auto, kwargs...,
)
    iszero(imag(omega)) && return radial_route(
        s, l, m, a, real(omega), branch;
        lambda, nu, controls, small_frequency_expansion, large_frequency_expansion, kwargs...)
    # Inputs beyond binary64 take the arbitrary-precision series route with the MST infinity side
    # (ArbitraryPrecisionRoute.jl); the rotated-contour route below is binary64.
    if !(_binary64_compatible(a) && _binary64_compatible(omega) &&
            (lambda === nothing || _binary64_compatible(lambda)))
        params = gsn_parameters(s, l, m, a, omega; lambda, nu)
        return arbitrary_precision_route(params, branch;
            N=get(kwargs, :N, nothing), xm=get(kwargs, :xm, nothing),
            tol=get(kwargs, :tol, nothing), controls=controls)
    end
    complex_small_frequency_expansion = small_frequency_expansion === :auto ? nothing : small_frequency_expansion
    complex_large_frequency_expansion = large_frequency_expansion === :auto ? nothing : large_frequency_expansion
    omegac = ComplexF64(omega)
    default_controls = lambda === nothing && nu === nothing &&
        controls === nothing && small_frequency_expansion === :auto && large_frequency_expansion === :auto &&
        all(value === nothing for value in values(kwargs))
    # Re omega < 0: the exact reflection R_m(omega) = conj R_{-m}(-conj(omega))
    # (the MST closed forms hold only for Re epsilon > 0); the sign of the
    # zero of Re omega picks the side of the negative imaginary axis.
    if default_controls && signbit(real(omegac))
        source_omega = -conj(omegac)
        source = complex_route(
            Int(s), Int(l), -Int(m), a, source_omega, branch;
            small_frequency_expansion=complex_small_frequency_expansion,
            large_frequency_expansion=complex_large_frequency_expansion,
        )
        target_params = complex_parameters(Int(s), Int(l), Int(m), a, omegac, conj(source.params.lambda))
        return ConjugatedRoute(source, target_params)
    end
    return complex_route(
        Int(s), Int(l), Int(m), a, omegac, branch; lambda, nu, controls,
        small_frequency_expansion=complex_small_frequency_expansion,
        large_frequency_expansion=complex_large_frequency_expansion, kwargs...,
    )
end

gsn_radial_function(route::ComplexRoute) =
    complex_gsn_radial_function(route)


# Relative errors (incidence, reflection) of the route's amplitudes: those
# recorded by the two-ray build, or, when the analytic (MST) amplitudes
# replaced them, the analytic estimate (condition and the agreement of their
# representations, rescaled to each amplitude, plus the running error bound of
# their sums where recorded); Inf when neither is recorded.
function amplitude_errors(route::ComplexRoute)
    metadata = route.metadata
    pole = _metadata_value(metadata, :pole_amplitude_errors, nothing)
    pole === nothing || return pole
    if _metadata_value(metadata, :amplitude_backend, nothing) ==
            :complex_mst_analytic
        analytic = max(
            eps(Float64) * _metadata_value(
                metadata, :mst_amplitude_max_condition, Inf),
            _metadata_value(metadata, :mst_amplitude_nearest_agreement, Inf),
            _metadata_value(metadata,
                :mst_amplitude_truncation_agreement, Inf))
        bound = _metadata_value(metadata, :mst_amplitude_errors, (NaN, NaN))
        own = all(isfinite, bound) ? bound : (0.0, 0.0)
        # Each amplitude's own relative distance from the other evaluations
        # where recorded; otherwise the pair distance (units of the larger
        # amplitude) rescaled to it. Plus the running error of its own sums.
        components = _metadata_value(metadata,
            :mst_amplitude_component_agreement, (NaN, NaN))
        all(isfinite, components) && return Float64.(own .+ max.(
            eps(Float64) * _metadata_value(
                metadata, :mst_amplitude_max_condition, Inf), components))
        amplitudes = abs.((route.incidence, route.reflection))
        return Float64.(own .+ analytic .* maximum(amplitudes) ./ amplitudes)
    end
    return (Float64(_metadata_value(metadata, :incidence_error, Inf)),
        Float64(_metadata_value(metadata, :reflection_error, Inf)))
end

end
