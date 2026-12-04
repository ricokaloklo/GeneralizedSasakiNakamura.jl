module ConvolutionIntegrals
using ..Errors: absorbable
using ..ExtremalRadial: is_exact_extremal_spin
using ..GeneralizedSasakiNakamura: Teukolsky_radial, IN, UP

using LinearAlgebra
using SpinWeightedSpheroidalHarmonics
using KerrGeodesics

using ..ISEM
using ..Coordinates
using ..GridSampling

export convolution_integral_trapezoidal_isem, convolution_integral_levin_isem
export convolution_integral_circular_equatorial_isem
export convolution_integral_eccentric_adaptive_levin_isem
export convolution_integral_generic_adaptive_levin_isem

#=
SWSH raises its documented error instead of returning a harmonic that binary64 cannot resolve (a mode nearly
degenerate with a neighbour, e.g. (s, l, m) = (-2, 3, -2) for c above ~14.85) and resolves the same mode at 256 bits.
The flux routines then use that harmonic, read in binary64. Inference does not see it (dynamic calls, an inference
barrier), so it adds no specializations to the binary64 routes; its code is compiled only when such a mode occurs.
=#
struct _Binary64Harmonic
    harmonic::Any
    params::NamedTuple{(:s, :l, :m, :c), Tuple{Int, Int, Int, Float64}}
    lambda::Float64
end
SpinWeightedSpheroidalHarmonics.value_and_theta_derivative(h::_Binary64Harmonic, θ, φ = 0) =
    map(ComplexF64, value_and_theta_derivative(h.harmonic, θ, φ))::NTuple{2, ComplexF64}
(h::_Binary64Harmonic)(θ, φ; kwargs...) = ComplexF64(h.harmonic(θ, φ; kwargs...))

function _binary64_harmonic(s, l, m, c; kwargs...)
    try
        return spin_weighted_spheroidal_harmonic(s, l, m, c; kwargs...)
    catch err
        err isa ErrorException && occursin("cannot be resolved in Float64", err.msg) || rethrow()
        h = Base.invokelatest(spin_weighted_spheroidal_harmonic, s, l, m, c; kwargs..., precision = 256)
        return Base.inferencebarrier(_Binary64Harmonic(h, (; s, l, m, c), h.lambda))
    end
end

function horizon_factor(ω, a, m)
    rp = 1 + sqrt(1 - a^2)
    κ = ω - a * m / (2 * rp)
    ϵ0 = sqrt(1 - a^2) / (4 * rp)
    return ω / (κ * (2 * rp)^3 * (κ^2 + 4 * ϵ0^2) * 64pi)
end

@inline _omega_horizon(a, m) = m * a / (2 * (1 + sqrt(1 - a^2)))
@inline _skip_infinity_mode(ω) = iszero(ω)
@inline _skip_horizon_mode(a, m, ω) = iszero(ω - _omega_horizon(a, m))

@inline function _require_subextremal_pointparticle_spin(a)
    is_exact_extremal_spin(a) && throw(ArgumentError("Radiative point-particle fluxes require |a| < 1."))
    return nothing
end

# Nonradiative modes can return zero without a radial solution or a source integral.
@inline function _skip_radiative_mode(s, a, m, ω)
    if (s == -2 && _skip_infinity_mode(ω)) || (s == 2 && _skip_horizon_mode(a, m, ω))
        return true
    end
    _require_subextremal_pointparticle_spin(a)
    return false
end

# A high-l mode whose flux is negligible on analytic grounds, so it is not computed. With |omega| r_max < l / 2
# the whole orbit lies inside the mode's centrifugal barrier (near zone): the amplitude at infinity carries
# (omega r)^(l+1) / (2l+1)!! and the horizon one the tidal factor (r_+ / r)^(l+1), so the energy flux is bounded by
# [(|omega| r_max)^(l+1) / (2l+1)!!]^2 (s = -2) or (r_+ / r_min)^(2(l-1)) (s = 2) times O(1). Below 1e-40 the mode is
# skipped (recorded as zero, counted with the near-static zeros); the bound is taken relative to that of the l = 2 mode at
# omega = 2 Omega_phi, so that a weak-field orbit, whose fluxes are all small, keeps its leading modes. For retrograde orbits omega crosses zero at m ~ 0.66 n
# on the positive-m side, which the walk must pass at every n; at (a, p, e) = (0.999, 12.0, 0.633) the
# (l, m, n) = (29, 27, 41) horizon mode (|omega| r_max = 3.2) alone took 30 s. Spherical and generic orbits use it too
# (r_max = p / (1 - e), r_min = p / (1 + e)): at (a, p, x) = (0.998, 8.4e6, 0.77) the near-static (l, m, k) = (12, -5, 5)
# horizon mode (omega ~ 1e-10 Omega_phi) came out as L = -95 (the true horizon L flux is -1e-41) without any error.
const NEGLIGIBLE_LOW_FREQUENCY_BOUND = 1e-40
# A mode that still fails after the coverage retry is zeroed without a warning (counted with the near-static zeros, not
# as failed) when this bound puts it below 1e-20 of the leading mode: at (a, p, x) = (0.998, 3.7e4, 0.004) the
# (l, m, k) = (9, -9, 4) and (8, -8, 5) infinity modes (|omega| r ~ 0.03, bound ~ 1e-35) lost the ISEM recurrence.
const NEGLIGIBLE_FAILED_MODE_BOUND = 1e-20
function _negligible_low_frequency_mode(s::Int, l::Int, ω::Real, Ωφ::Real, a::Real, p::Real, e::Real; bound::Real = NEGLIGIBLE_LOW_FREQUENCY_BOUND)
    rmax = p / (1 - e)
    x = abs(ω) * rmax
    x < l / 2 || return false
    log_bound = if s == -2
        _log10_near_zone_bound(l, x) - _log10_near_zone_bound(2, min(2 * abs(Ωφ) * rmax, 1.0))
    else
        2 * (l - 2) * log10((1 + sqrt(1 - a^2)) / (p / (1 + e)))
    end
    return log_bound < log10(bound)
end
# log10 [x^(l+1) / (2l+1)!!]^2
function _log10_near_zone_bound(l::Int, x::Real)
    log_double_factorial = (_lgamma_int(2l + 2) - l * log(2) - _lgamma_int(l + 1)) / log(10)
    return 2 * ((l + 1) * log10(max(x, floatmin(Float64))) - log_double_factorial)
end
_lgamma_int(n::Int) = sum(log, 1:(n - 1); init = 0.0)   # log Gamma(n) = log (n-1)!

# Near-static modes (|omega| <= NEAR_STATIC_RATIO |Omega_phi|) whose radial matching overflows Float64: at
# omega ~ 1e-16 the incidence amplitude grows like |omega|^-(l+1), and the flux of such a mode is far below any
# cutoff (the l = 2 nodal mode of (a, p, x) = (0.948, 195382, 0.478) carries 3e-75). Only the ISEM nonfinite
# solver error ("ISEM ...", "nonfinite ISEM ..." or "MST ...": at p ~ 1e7 the near-static modes of a ~ 1 also lose
# the MST handoff, the recurrence or the MST residual check) on a near-static mode counts (a non-finite flux without an
# error: _zero_nonfinite_near_static); every other error still propagates.
const NEAR_STATIC_RATIO = 1e-6
_near_static_overflow(err, ω, Ωφ) = abs(ω) <= NEAR_STATIC_RATIO * abs(Ωφ) && _isem_solver_error(err)
function _isem_solver_error(err)
    (err isa ErrorException || err isa ISEM.ManoSuzukiTakasugiInfinity.ManoSuzukiTakasugiCertificateError) || return false
    msg = err isa ErrorException ? err.msg : err.message
    return startswith(msg, "nonfinite ISEM") || startswith(msg, "ISEM ") || startswith(msg, "MST ")
end

# A non-finite mode flux would turn every later cutoff into NaN, so that no walk can stop; fail on the mode instead.
function _check_finite_mode_flux(res, s, l, m, n, k)
    all(isfinite, (res["EnergyFlux"], res["AngularMomentumFlux"], res["CarterConstantFlux"])) && return res
    error("Non-finite flux for mode (s, l, m, n, k) = ($s, $l, $m, $n, $k), omega = $(res["omega"]): " *
        "E = $(res["EnergyFlux"]), L = $(res["AngularMomentumFlux"]), Q = $(res["CarterConstantFlux"])")
end

# A radial basis that does not cover the source radius (ISEM's small-frequency UP route can leave a gap between its
# marched patches and the MST out-sum, e.g. x = 0.92..0.94 at a ~ 0.95) used to end a multi-hour run. Such a mode is
# retried with the small-frequency expansion off; if that fails too it is recorded as a failed mode (zero flux,
# FailedMode = true, counted in reached) with a warning. The coverage error is recognized by its message: ISEM keeps
# it an ErrorException because its complex-frequency paths catch that type. Interrupts always propagate.
# The retry runs in this scope (a ScopedValue: seen by the tasks the mode spawns, set by nobody else).
const _FORCE_ORDINARY_Y = Base.ScopedValues.ScopedValue(false)
_is_basis_coverage_error(err) = (err isa ErrorException &&
    (occursin("basis does not cover", err.msg) || occursin("basis has no patch for", err.msg))) ||
    # The MST certificate can reject a sum just above its residual tolerance (1.0e-13 to 1.3e-13 for modes at
    # p ~ 1e7, a ~ 0.998); the retry takes the ordinary route.
    err isa ISEM.ManoSuzukiTakasugiInfinity.ManoSuzukiTakasugiCertificateError ||
    (err isa ErrorException && startswith(err.msg, "ISEM radial self-check failed"))

# A low-frequency, high-l mode whose matching overflows: the flux scales like (omega r)^(2l), and with
# (|omega| r_max)^(2(l - 1)) < 1e-100 it is far below any cutoff ((l, m, n) = (68, -67, 84) at
# (a, p, e) = (0.036, 16.7, 0.9) with omega = 8.1e-5 and r_max = 167, reached at tol = 1e-10, gives 1e-250).
_negligible_overflow(err, ω, l, rmax) = rmax !== nothing && ω !== nothing && err isa ErrorException &&
    startswith(err.msg, "nonfinite ISEM GSN matching") && 2 * (l - 1) * log10(abs(ω) * rmax) < -100

# A near-static mode whose flux came out non-finite without an error (omega ~ 1e-24 at p ~ 2.6e7) is recorded as zero,
# as for its solver errors; every sum and the single-mode routes treat it alike.
function _zero_nonfinite_near_static(res, omega, Ωφ)
    (omega === nothing || !(res isa AbstractDict) || !haskey(res, "EnergyFlux")) && return res
    all(isfinite, (res["EnergyFlux"], res["AngularMomentumFlux"], res["CarterConstantFlux"])) && return res
    abs(omega) <= NEAR_STATIC_RATIO * abs(Ωφ) || return res
    zero = _zero_radiative_mode(omega, nothing; reason = "near_static_overflow")
    zero["NearStaticOverflow"] = true
    return zero
end

function _with_coverage_retry(f, s, l, m, n, k; omega = nothing, Ωφ = nothing, rmax = nothing, negligible_if_failed::Bool = false)
    try
        return _zero_nonfinite_near_static(f(), omega, Ωφ)
    catch err
        absorbable(err) || rethrow()
        if (omega !== nothing && _near_static_overflow(err, omega, Ωφ)) || _negligible_overflow(err, omega, l, rmax)
            res = _zero_radiative_mode(omega, nothing; reason = "near_static_overflow")
            res["NearStaticOverflow"] = true
            return res
        end
        # An ISEM solver error (low-frequency s = 2 modes at high l, amplitudes ~ |omega|^-(l+1), overflow binary64 in
        # the recurrence: (l, m, n, k) = (65, -61, 203, -4) of (a, p, e, x) = (0.83, 4.21, 0.9, 0.93), omega = 1.2e-3)
        # takes the same retry, then the negligible or failed-mode record, instead of ending the sum.
        if !(_is_basis_coverage_error(err) || _isem_solver_error(err))
            @error "Mode (s, l, m, n, k) = ($s, $l, $m, $n, $k), omega = $(omega) failed" exception = sprint(showerror, err)
            rethrow()
        end
    end
    try
        return _zero_nonfinite_near_static(Base.ScopedValues.with(f, _FORCE_ORDINARY_Y => true), omega, Ωφ)
    catch err
        absorbable(err) || rethrow()
        if negligible_if_failed
            res = _zero_radiative_mode(omega === nothing ? 0.0 : omega, nothing; reason = "negligible_failed_mode")
            res["NearStaticOverflow"] = true
            return res
        end
        @warn "Mode (s, l, m, n, k) = ($s, $l, $m, $n, $k) failed after a retry without the small-frequency expansion; recorded as a failed mode with zero flux." exception = sprint(showerror, err)
        res = _zero_radiative_mode(0.0, nothing; reason = "failed_mode")
        res["FailedMode"] = true
        return res
    end
end

function _zero_radiative_mode(ω, trajectory; reason = "")
    return Dict(
        "Amplitude" => 0.0 + 0.0im,
        "omega" => ω,
        "EnergyFlux" => 0.0,
        "AngularMomentumFlux" => 0.0,
        "CarterConstantFlux" => 0.0,
        "Trajectory" => trajectory,
        "YSolution" => nothing,
        "SWSH" => nothing,
        "SkippedMode" => true,
        "SkippedReason" => reason,
    )
end


include("SubmissionGeometry.jl")

mutable struct EccentricFluxCache
    samples::Dict{Int, Dict}
    levin_samples::Dict{Int, Dict}
    adaptive_levin_segments::Dict{Tuple{Int, Int, Int}, Any}
    phase_vectors::Dict{Tuple{Int, Int, Int, UInt64}, Any}
    levin_phase_factors::Dict{Tuple{Int, Int, Int, Int, UInt64}, Any}
    levin_factored_phase_factors::Dict{Tuple{Int, Int, Int, Int, UInt64}, Any}
    geometry_owner::Union{Nothing, EccentricGeometryOwner}
    # Adaptive Levin phase factorizations shared by the modes of one l walk (see _cached_levin_phase_factors!): set by
    # the walk on each of its mode caches, owned by the walk, not cleared with the cache. A Dict when the walk computes
    # its modes one after the other, a _SharedFactors when it computes them on several tasks.
    walk_factors::Any
end

mutable struct InclinedFluxCache
    samples::Dict{Int, Dict}
    geometry_owner::Union{Nothing, InclinedGeometryOwner}
end

# The positional constructors build a cache without a geometry owner. The owner-based constructors build a
# submission-aware cache that owns only its private dictionaries and borrows read-only owner data.
EccentricFluxCache(samples, levin_samples, adaptive_segments, phase_vectors, phase_factors, factored_factors) =
    EccentricFluxCache(samples, levin_samples, adaptive_segments, phase_vectors, phase_factors, factored_factors, nothing, nothing)
InclinedFluxCache(samples::Dict{Int, Dict}) = InclinedFluxCache(samples, nothing)
function EccentricFluxCache(owner::EccentricGeometryOwner)
    check_submission_geometry(owner, owner.master)
    cache = EccentricFluxCache()
    cache.geometry_owner = owner
    return cache
end
function InclinedFluxCache(owner::InclinedGeometryOwner)
    check_submission_geometry(owner, owner.master)
    cache = InclinedFluxCache()
    cache.geometry_owner = owner
    return cache
end

function _check_mode_geometry(cache, master::Dict)
    cache === nothing && return nothing
    hasproperty(cache, :geometry_owner) || return nothing
    owner = cache.geometry_owner
    owner === nothing || check_submission_geometry(owner, master)
    return nothing
end

function _clear_private_mode_cache!(cache)
    for field in fieldnames(typeof(cache))
        field === :walk_factors && continue   # owned by the l walk, see EccentricFluxCache
        value = getfield(cache, field)
        value isa AbstractDict && empty!(value)
    end
    cache.geometry_owner = nothing
    hasfield(typeof(cache), :walk_factors) && (cache.walk_factors = nothing)
    return nothing
end
clear_eccentric_mode_cache!(cache::EccentricFluxCache) = _clear_private_mode_cache!(cache)
clear_inclined_mode_cache!(cache::InclinedFluxCache) = _clear_private_mode_cache!(cache)

EccentricFluxCache() = EccentricFluxCache(Dict{Int, Dict}(), Dict{Int, Dict}(), Dict{Tuple{Int, Int, Int}, Any}(), Dict{Tuple{Int, Int, Int, UInt64}, Any}(), Dict{Tuple{Int, Int, Int, Int, UInt64}, Any}(), Dict{Tuple{Int, Int, Int, Int, UInt64}, Any}())
EccentricFluxCache(samples::Dict{Int, Dict}) = EccentricFluxCache(samples, Dict{Int, Dict}(), Dict{Tuple{Int, Int, Int}, Any}(), Dict{Tuple{Int, Int, Int, UInt64}, Any}(), Dict{Tuple{Int, Int, Int, Int, UInt64}, Any}(), Dict{Tuple{Int, Int, Int, Int, UInt64}, Any}())
InclinedFluxCache() = InclinedFluxCache(Dict{Int, Dict}())

function _cached_eccentric_sample!(cache::EccentricFluxCache, KG_master::Dict, N::Int)
    _check_mode_geometry(cache, KG_master)
    return get!(cache.samples, N) do
        owner = cache.geometry_owner
        owner === nothing && return subsample_eccentric_sample(KG_master, N)
        _submission_geometry_lookup!(owner, :samples, N, KG_master) do
            subsample_eccentric_sample(KG_master, N)
        end
    end
end

function _kg_from_presampled_master(KG_sample::Dict)
    cross = KG_sample["CrossFunction"]
    cross4 = length(cross) == 2 ? (cross[1], nothing, cross[2], nothing) : cross
    dcross = KG_sample["DerivativesCrossFunction"]
    dcross4 = length(dcross) == 2 ? (dcross[1], nothing, dcross[2], nothing) : dcross
    kg = Dict{String, Any}(
        "a" => KG_sample["a"],
        "p" => KG_sample["p"],
        "Energy" => KG_sample["E"],
        "AngularMomentum" => KG_sample["Lz"],
        "Frequencies" => KG_sample["Frequencies"],
        "Trajectory" => KG_sample["Trajectory"],
        "FourVelocity" => KG_sample["FourVelocity"],
        "CrossFunction" => cross4,
        "DerivativesCrossFunction" => dcross4,
        "InitialPhases" => KG_sample["InitialPhases"],
    )
    haskey(KG_sample, "e") && (kg["e"] = KG_sample["e"])
    haskey(KG_sample, "x") && (kg["Cosθ_inc"] = KG_sample["x"])
    haskey(KG_sample, "Phases") && (kg["Phases"] = KG_sample["Phases"])
    return kg
end

function _cached_inclined_sample!(cache::InclinedFluxCache, KG_master::Dict, K::Int)
    _check_mode_geometry(cache, KG_master)
    return get!(cache.samples, K) do
        owner = cache.geometry_owner
        owner === nothing && return subsample_inclined_sample(KG_master, K)
        _submission_geometry_lookup!(owner, :samples, K, KG_master) do
            subsample_inclined_sample(KG_master, K)
        end
    end
end

function _inclined_trapezoidal_context(KG_sample::Dict, s::Int, l::Int, m::Int, k::Int, K_interval::Int64, cache = nothing;
        arena = nothing)
    Frequencies = KG_sample["Frequencies"]
    Γ = Frequencies["ϒt"]
    ϒθ = Frequencies["ϒθ"]
    ϒφ = Frequencies["ϒϕ"]
    a = KG_sample["a"]
    ω = (m * ϒφ + k * ϒθ) / Γ
    KG_samp = cache isa InclinedFluxCache ? _cached_inclined_sample!(cache, KG_sample, K_interval) : subsample_inclined_sample(KG_sample, K_interval)
    SH = _binary64_harmonic(s, l, m, a * ω; method = "jacobi")
    Ysol = _isem_y_solution(s, l, m, a, ω; lambda = SH.lambda, check_radii = () -> _orbit_check_radii(KG_sample), arena)
    Y, Yp, X, _ = Ysol.Y_solution(KG_sample["p"])
    Ydic = Dict(
        "params" => (s = s, l = l, m = m, a = a, omega = ω, lambda = SH.lambda),
        (s == 2 ? "Cinc" : "Binc") => GridSampling._isem_gsn_incidence_amplitude(Ysol),
        "Y" => Y,
        "Yp" => Yp,
        "X" => X,
    )
    SHsamp = swsh_sample(SH, KG_samp)
    return (KG_samp = KG_samp, Ysol = Ysol, Ydic = Ydic, SH = SH, SHsamp = SHsamp, omega = ω, a = a, m = m, Trajectory = KG_sample["Trajectory"])
end

# <Lz / sin^2θ> = ϒφ + a E - Φr is exact. A trapezoid of Lz cot^2θ is not: near the pole it is a spike of width ~x,
# and the trapezoid overshoots by about coth(K x), so nearly polar orbits never converged in K.
# m <L_z cot^2 theta> - a^2 omega E <cos^2 theta>, the mode factor of the Carter-constant flux, from the orbit's
# closed-form Mino averages (GridSampling.carter_averages; stored in the dense masters).
function _carter_factor(KG_samp::Dict, m, ω)
    averages = get(() -> GridSampling.carter_averages(KG_samp), KG_samp, "CarterAverages")
    return m * averages.lz_cot2 - KG_samp["a"]^2 * ω * KG_samp["E"] * averages.cos2
end

function _inclined_flux_from_sample(KG_samp::Dict, Ysol, Ydic::Dict, SH_samp::Dict, s::Int, a, ω, m, k::Int)
    carter_factor = _carter_factor(KG_samp, m, ω)
    if s == 2
        inte = integrand_inclined_sample(KG_samp, Ydic, SH_samp, k, 2)
        integral = trapezoidal_1d_integral(inte)
        hf = horizon_factor(ω, a, m)
        return Dict(
            "Amplitude" => integral,
            "omega" => ω,
            "EnergyFlux" => hf * abs2(integral),
            "AngularMomentumFlux" => hf * m * abs2(integral) / ω,
            "CarterConstantFlux" => 2 * hf * abs2(integral) * (carter_factor + k * KG_samp["Frequencies"]["ϒθ"]) / ω,
            "Trajectory" => KG_samp,
            "YSolution" => Ysol,
            "SWSH" => SH_samp,
        )
    elseif s == -2
        inte = integrand_inclined_sample(KG_samp, Ydic, SH_samp, k, -2)
        integral = trapezoidal_1d_integral(inte)
        return Dict(
            "Amplitude" => integral,
            "omega" => ω,
            "EnergyFlux" => abs2(integral) / (4.0pi * ω^2),
            "AngularMomentumFlux" => m * abs2(integral) / (4.0pi * ω^3),
            "CarterConstantFlux" => abs2(integral) * (carter_factor + k * KG_samp["Frequencies"]["ϒθ"]) / (2.0pi * ω^3),
            "Trajectory" => KG_samp,
            "YSolution" => Ysol,
            "SWSH" => SH_samp,
        )
    else
        error("Spin weight s must be either 2 or -2.")
    end
end

const _INHOMOGENEOUS_ORDINARY_MIN_OMEGA = 0.05
const _INHOMOGENEOUS_ORDINARY_MAX_L = 4

# Small-frequency-expansion control for the ISEM Y solve: off for real, low-l (l <= 4) modes with
# |omega| >= 0.05 and |a| <= 0.95, otherwise left to ISEM (:auto).
@inline function _inhomogeneous_small_frequency_expansion_control(l, a, omega)
    _FORCE_ORDINARY_Y[] && return false
    regular_low_mode = isreal(omega) &&
        abs(omega) >= _INHOMOGENEOUS_ORDINARY_MIN_OMEGA &&
        l <= _INHOMOGENEOUS_ORDINARY_MAX_L && abs(a) <= 0.95
    return regular_low_mode ? false : :auto
end

# Wronskian self-check of the ISEM radial solutions that took the small-frequency route (real
# 0 < |omega| <= ISEM_WRONSKIAN_CHECK_MAX_OMEGA, l >= ISEM_WRONSKIAN_CHECK_MIN_L): Delta^(s+1) (R_in R_up' - R_in' R_up)
# must not depend on r. That route returned wrong UP solutions without an error at high l and near-extremal spin
# (|W(r) / W(3) - 1| = 5e86 at (a, l, omega) = (0.997, 28, 0.072), 3e43 at (0.99, 40, 0.05); correct solutions give
# 1e-12..3e-9). A spread above ISEM_WRONSKIAN_CHECK_TOL over radii spanning the orbit raises "ISEM radial self-check
# failed", which _with_coverage_retry treats like a coverage error (retry on the ordinary route, then a failed mode).
# Wrong solutions were only seen from l = 18 on; checking every mode of that route from l = 12 on cost 30 % of the
# time of the FEWv2 validation set without finding one.
const ISEM_WRONSKIAN_CHECK_MIN_L = 16
const ISEM_WRONSKIAN_CHECK_MAX_OMEGA = 0.15
const ISEM_WRONSKIAN_CHECK_TOL = 1e-6

# Radii spanning the orbit of a sample (min, geometric mean and max of r; 0.8 p, p, 1.25 p for a fixed radius).
# Smallest radius of an eccentric orbit (its periapsis p / (1 + e)), or nothing.
function _orbit_periapsis(KG)
    p, e = Float64(get(KG, "p", NaN)), Float64(get(KG, "e", NaN))
    isfinite(p) && isfinite(e) && return p / (1 + e)
    haskey(KG, "r") && return minimum(Float64, KG["r"])
    return nothing
end

function _orbit_check_radii(KG)
    if haskey(KG, "r")
        rmin, rmax = Float64.(extrema(KG["r"]))
        rmax > 1.01 * rmin && return (rmin, sqrt(rmin * rmax), rmax)
        return (0.8 * rmin, rmin, 1.25 * rmax)
    end
    haskey(KG, "p") || return nothing
    p = Float64(KG["p"])
    return (0.8 * p, p, 1.25 * p)
end

# `route` (optional) is the Y route already built for this mode (IN for s = -2, UP for s = +2); its Teukolsky
# solution stands in for that branch, so only the other branch is solved here.
function _isem_wronskian_check(s, l, m, a, omega, radii; route = nothing)
    radii === nothing && return nothing
    (isreal(omega) && 0 < abs(omega) <= ISEM_WRONSKIAN_CHECK_MAX_OMEGA && l >= ISEM_WRONSKIAN_CHECK_MIN_L) || return nothing
    control = _inhomogeneous_small_frequency_expansion_control(l, a, omega)
    sfe = control === :auto ? nothing : control
    solve(bc) = Teukolsky_radial(s, l, m, a, real(omega), bc; method = "ISEM", sfe = sfe)
    own = route === nothing ? nothing : ISEM.teukolsky_radial_function(route)
    Rin = own !== nothing && s == -2 ? own : solve(IN)
    Rup = own !== nothing && s == 2 ? own : solve(UP)
    ws = ComplexF64[]
    # Near-static high-l solutions (amplitudes ~ |omega|^-(l+1)): a radius where a solution is beyond binary64 is
    # left out like one where its evaluation fails, and each solution is divided by its size at the first radius used
    # (the spread does not depend on it), since products of pairs of size 1e290 overflowed ((s, l, m) = (2, 45, -44),
    # omega = -2.6e-6).
    cin = cup = 0.0
    for r in radii
        w = try
            pin = Rin.Teukolsky_solution.pair_value(r)
            pup = Rup.Teukolsky_solution.pair_value(r)
            all(isfinite, pin) && all(isfinite, pup) || continue
            iszero(cin) && (cin = maximum(abs, pin); cup = maximum(abs, pup))
            (r^2 - 2r + a^2)^(s + 1) * ((pin[1] / cin) * (pup[2] / cup) - (pin[2] / cin) * (pup[1] / cup))
        catch err
            absorbable(err) || rethrow()
            continue
        end
        push!(ws, ComplexF64(w))
    end
    length(ws) >= 2 || return nothing
    spread = maximum(abs(w / ws[1] - 1) for w in ws)
    (isfinite(spread) && spread <= ISEM_WRONSKIAN_CHECK_TOL) ||
        error("ISEM radial self-check failed: the Wronskian varies by $(spread) over r = $(radii) for (s, l, m, omega) = ($s, $l, $m, $omega)")
    return spread
end

# ISEM Y radial function for the source integrals: IN branch for s = -2, UP branch for s = +2. With check_radii
# (radii spanning the orbit) the Wronskian self-check runs first.
# check_radii may be a function returning them: they are needed only for the small-frequency Wronskian check.
# A fresh work arena of the closed-form series (one per mode walk of the sums).
_series_arena() = ISEM.OrdinaryPointExpansion.SeriesArena()

# `arena`: the caller's work arena of the closed-form series (ISEM.match_route), reused by the modes of one task.
@inline function _isem_y_solution(s, l, m, a, omega; lambda = nothing, check_radii = nothing, arena = nothing)
    branch = s == -2 ? :IN : s == 2 ? :UP :
        error("ISEM Y interfaces currently support only s = -2 and s = 2.")
    route = ISEM.radial_route(s, l, m, a, omega, branch;
        lambda = lambda, arena = arena,
        small_frequency_expansion = _inhomogeneous_small_frequency_expansion_control(l, a, omega),
        large_frequency_expansion = :auto)
    route.controls.small_frequency_expansion &&
        _isem_wronskian_check(s, l, m, a, omega, check_radii isa Function ? check_radii() : check_radii; route = route)
    return ISEM.y_radial_function(route)
end

@inline function _generic_isem_y_solution(s, l, m, a, omega;
        lambda = nothing, check_radii = nothing, arena = nothing)
    return _isem_y_solution(s, l, m, a, omega; lambda = lambda, check_radii = check_radii, arena = arena)
end

function _generic_flux_from_sample(KG_samp::Dict, Y_samp::Dict, SH_samp::Dict, s::Int, l::Int, m::Int, n::Int, k::Int, a::Float64, ω::Float64, ϒθ::Float64)
    carter_factor = _carter_factor(KG_samp, m, ω)
    if s == 2
        integral = GridSampling._generic_integral_sample_p2_fast(
            KG_samp, Y_samp, SH_samp, n, k)
        hf = horizon_factor(ω, a, m)
        return Dict(
            "Amplitude" => integral,
            "omega" => ω,
            "EnergyFlux" => hf * abs2(integral),
            "AngularMomentumFlux" => hf * m * abs2(integral) / ω,
            "CarterConstantFlux" => 2 * hf * abs2(integral) * (carter_factor + k * ϒθ) / ω,
            "Trajectory" => KG_samp,
            "YSolution" => Y_samp,
            "SWSH" => SH_samp,
        )
    elseif s == -2
        integral = GridSampling._generic_integral_sample_m2_fast(
            KG_samp, Y_samp, SH_samp, n, k)
        return Dict(
            "Amplitude" => integral,
            "omega" => ω,
            "EnergyFlux" => abs2(integral) / (4.0pi * ω^2),
            "AngularMomentumFlux" => m * abs2(integral) / (4.0pi * ω^3),
            "CarterConstantFlux" => abs2(integral) * (carter_factor + k * ϒθ) / (2.0pi * ω^3),
            "Trajectory" => KG_samp,
            "YSolution" => Y_samp,
            "SWSH" => SH_samp,
        )
    else
        error("Spin weight s must be either 2 or -2.")
    end
end

mutable struct GenericM2FluxCache
    samples::Dict{Tuple{Int, Int}, Dict}
    mcaches::Dict{Tuple{Int, Int, Int}, Any}
    levin_samples::Dict{Tuple{Int, Int}, Dict}
    levin_phase_factors::Dict{Tuple, Any}
    levin_phase_bases::Dict{Tuple{Int, Int, Int, Int}, Any}
    adaptive_levin_segments::Dict{Tuple, Dict}
    adaptive_levin_phase_bases::Dict{Tuple, Any}
    adaptive_levin_weights::Dict{Tuple, Vector{Float64}}
    geometry_owner::Union{Nothing, GenericGeometryOwner}
    # adaptive radial Levin phase factorizations shared by the modes of one l walk, as in EccentricFluxCache
    walk_factors::Any
end

GenericM2FluxCache(samples, mcaches, levin_samples, phase_factors, phase_bases, segments, adaptive_bases, weights) =
    GenericM2FluxCache(samples, mcaches, levin_samples, phase_factors, phase_bases, segments, adaptive_bases, weights, nothing, nothing)
function GenericM2FluxCache(owner::GenericGeometryOwner)
    check_submission_geometry(owner, owner.master)
    cache = GenericM2FluxCache()
    cache.geometry_owner = owner
    return cache
end
GenericFluxCache(owner::GenericGeometryOwner) = GenericM2FluxCache(owner)
clear_generic_mode_cache!(cache::GenericM2FluxCache) = _clear_private_mode_cache!(cache)

GenericM2FluxCache() = GenericM2FluxCache(
    Dict{Tuple{Int, Int}, Dict}(), Dict{Tuple{Int, Int, Int}, Any}(), Dict{Tuple{Int, Int}, Dict}(), Dict{Tuple, Any}(),
    Dict{Tuple{Int, Int, Int, Int}, Any}(), Dict{Tuple, Dict}(), Dict{Tuple, Any}(), Dict{Tuple, Vector{Float64}}(),
)
GenericM2FluxCache(samples::Dict{Tuple{Int, Int}, Dict}, mcaches::Dict{Tuple{Int, Int, Int}, Any}) = GenericM2FluxCache(
    samples, mcaches, Dict{Tuple{Int, Int}, Dict}(), Dict{Tuple, Any}(), Dict{Tuple{Int, Int, Int, Int}, Any}(),
    Dict{Tuple, Dict}(), Dict{Tuple, Any}(), Dict{Tuple, Vector{Float64}}(),
)
GenericFluxCache() = GenericM2FluxCache()

struct GenericLevinPhaseBasis
    theta_m::Vector{Float64}
    theta_n::Vector{Float64}
    theta_k::Vector{Float64}
    dtheta_m::Vector{Float64}
    dtheta_n::Vector{Float64}
    dtheta_k::Vector{Float64}
    radial_m::Vector{Float64}
    radial_n::Vector{Float64}
    radial_k::Vector{Float64}
end

struct GenericM2MCache
    r::Vector{Float64}
    rs::Vector{Float64}
    theta::Vector{Float64}
    dtr::Vector{Float64}
    dttheta::Vector{Float64}
    dphir::Vector{Float64}
    dphitheta::Vector{Float64}
    cross::Vector{Function}
    initial_phases::NTuple{4, Float64}
    wr::Vector{Float64}
    wtheta::Vector{Float64}
    qr::Vector{Float64}
    qtheta::Vector{Float64}
    m_phase_r::Vector{ComplexF64}
    m_phase_theta::Vector{ComplexF64}
    m_log_phase::Vector{ComplexF64}
    Np::Vector{Float64}
    Nm::Vector{Float64}
    Np2::Vector{Float64}
    Nm2::Vector{Float64}
    Lp::Vector{Float64}
    Lm::Vector{Float64}
    Lp2::Vector{Float64}
    Lm2::Vector{Float64}
    st::Vector{Float64}
    ct::Vector{Float64}
    invst::Vector{Float64}
    invst2::Vector{Float64}
    termM::Vector{ComplexF64}
    uthetap::Vector{Float64}
    uthetam::Vector{Float64}
    rho::Matrix{ComplexF64}
    rhobar::Matrix{ComplexF64}
    invrho::Matrix{ComplexF64}
    rho_minus::Matrix{ComplexF64}
    rho_plus::Matrix{ComplexF64}
    radial_phase::Vector{ComplexF64}
    radial_tortoise::Vector{ComplexF64}
    theta_phase::Vector{ComplexF64}
    partial::Vector{ComplexF64}
    N::Int
    K::Int
    Gamma::Float64
    E::Float64
    Lz::Float64
    a::Float64
    m::Int
end

function _trap_weights_1d(N::Int, dq::Float64)
    w = fill(dq, N)
    w[1] *= 0.5
    w[end] *= 0.5
    return w
end

function _cached_generic_sample!(cache::GenericM2FluxCache, KG_master::Dict, N::Int, K::Int)
    _check_mode_geometry(cache, KG_master)
    key = (N, K)
    return get!(cache.samples, key) do
        owner = cache.geometry_owner
        owner === nothing && return GridSampling.subsample_generic_sample(KG_master, N, K)
        _submission_geometry_lookup!(owner, :trap_samples, key, KG_master) do
            GridSampling.subsample_generic_sample(KG_master, N, K)
        end
    end
end

function _cached_generic_levin_phase_factor!(build::Function, cache, key::Tuple)
    cache isa GenericM2FluxCache || return build()
    if cache.walk_factors !== nothing && (key[1] === :adaptive_radial || key[1] === :adaptive_radial_in)
        # (:adaptive_radial[_in], level_r, ib, s, m, n, k, sign, nr) depends on (s, m, n, k) and the segment only:
        # shared by the modes of the l walk of (s, m, n, k) through the walk's own dictionary (one task per walk)
        return _walk_factors_get!(build, cache.walk_factors, key)
    end
    return get!(cache.levin_phase_factors, key) do
        build()
    end
end

function _glevin_freqs(KG_samp::Dict)
    freqs = KG_samp["Frequencies"]
    Γ = freqs["ϒt"]
    return (Ωφ = freqs["ϒϕ"] / Γ, Ωr = freqs["ϒr"] / Γ, Ωθ = freqs["ϒθ"] / Γ)
end

function _glevin_theta(basis::GenericLevinPhaseBasis, m::Int, n::Int, k::Int)
    return (
        phase = m .* basis.theta_m .+ n .* basis.theta_n .+ k .* basis.theta_k,
        derivative = m .* basis.dtheta_m .+ n .* basis.dtheta_n .+ k .* basis.dtheta_k,
    )
end

function _glevin_radial(basis::GenericLevinPhaseBasis, m::Int, n::Int, k::Int)
    return m .* basis.radial_m .+ n .* basis.radial_n .+ k .* basis.radial_k
end

struct GenericAdaptiveLevin2DKey
    level_r::Int
    level_theta::Int
    ib::Int
    jb::Int
end

struct GenericAdaptiveLevin2DLeaf
    key::GenericAdaptiveLevin2DKey
    amp::ComplexF64
    active::Bool
end

@inline _generic_adaptive_radial_children(key::GenericAdaptiveLevin2DKey) = (
    GenericAdaptiveLevin2DKey(key.level_r + 1, key.level_theta, 2 * key.ib, key.jb),
    GenericAdaptiveLevin2DKey(key.level_r + 1, key.level_theta, 2 * key.ib + 1, key.jb),
)

@inline function _generic_adaptive_segment_bounds(key::GenericAdaptiveLevin2DKey)
    sr = 2.0^key.level_r
    st = 2.0^key.level_theta
    return (π * key.ib / sr, π * (key.ib + 1) / sr, π * key.jb / st, π * (key.jb + 1) / st,)
end

function _generic_adaptive_cheby_nodes(n::Int, lo::Float64, hi::Float64)
    n >= 2 || throw(ArgumentError("local Chebyshev node count must be at least 2"))
    xref = [cos(π * k / (n - 1)) for k in 0:(n - 1)]
    return (hi - lo) .* (xref .+ 1.0) ./ 2.0 .+ lo
end

function _generic_adaptive_cc_weights(n::Int, lo::Float64, hi::Float64)
    n >= 2 || return zeros(Float64, n)
    N = n - 1
    θ = [π * j / N for j in 0:N]
    weights = zeros(Float64, n)
    if N == 1
        weights .= 1.0
    else
        v = ones(Float64, N - 1)
        if iseven(N)
            weights[1] = 1.0 / (N^2 - 1.0)
            weights[end] = weights[1]
            for k in 1:(N ÷ 2 - 1)
                @inbounds for j in 1:(N - 1)
                    v[j] -= 2.0 * cos(2.0 * k * θ[j + 1]) / (4.0 * k^2 - 1.0)
                end
            end
            @inbounds for j in 1:(N - 1)
                v[j] -= cos(N * θ[j + 1]) / (N^2 - 1.0)
            end
        else
            weights[1] = 1.0 / N^2
            weights[end] = weights[1]
            for k in 1:((N - 1) ÷ 2)
                @inbounds for j in 1:(N - 1)
                    v[j] -= 2.0 * cos(2.0 * k * θ[j + 1]) / (4.0 * k^2 - 1.0)
                end
            end
        end
        @inbounds for j in 1:(N - 1)
            weights[j + 1] = 2.0 * v[j] / N
        end
    end
    weights .*= 0.5 * (hi - lo)
    return weights
end

function _generic_adaptive_segment_sample_cheby(KG_in::Dict, key::GenericAdaptiveLevin2DKey, nr::Int, nt::Int)
    KG = haskey(KG_in, "Energy") ? KG_in : _kg_from_presampled_master(KG_in)
    qr_lo, qr_hi, qθ_lo, qθ_hi = _generic_adaptive_segment_bounds(key)
    a = Float64(KG["a"])
    qt0, qr0, qθ0, qφ0 = KG["InitialPhases"]
    freqs = KG["Frequencies"]
    Γ = freqs["ϒt"]

    qr_vals = _generic_adaptive_cheby_nodes(nr, qr_lo, qr_hi)
    qθ_vals = _generic_adaptive_cheby_nodes(nt, qθ_lo, qθ_hi)
    phases = GridSampling.orbit_phases(KG)
    radial = kerr_geo_radial_motion(phases, qr_vals)
    r_vals = radial.r
    ur_fwd = radial.dr_dlambda
    θ_vals = clamp.(kerr_geo_polar_motion(phases, qθ_vals).theta, GridSampling.POLE_EPS, π - GridSampling.POLE_EPS)
    # The polar parts from the mirror phase pi - q below pi / 2: delta_t and delta_phi odd, their q derivatives and the
    # polar velocity even about pi / 2.
    mirror = kerr_geo_polar_motion(phases, map(q -> q >= π / 2 ? q : π - q, qθ_vals))
    odd(values) = [q >= π / 2 ? v : -v for (q, v) in zip(qθ_vals, values)]
    uθ_fwd = mirror.dtheta_dlambda

    return Dict{String, Any}(
        "qr" => qr_vals,
        "qθ" => qθ_vals,
        "r" => r_vals,
        "rs" => rstar_from_r.(a, r_vals),
        "θ" => θ_vals,
        "Δtr" => radial.delta_t,
        "Δtθ" => odd(mirror.delta_t),
        "Δφr" => radial.delta_phi,
        "Δφθ" => odd(mirror.delta_phi),
        "dtr" => radial.ddelta_t_dq,
        "dtθ" => mirror.ddelta_t_dq,
        "dφr" => radial.ddelta_phi_dq,
        "dφθ" => mirror.ddelta_phi_dq,
        "ur_fwd" => ur_fwd,
        "ur_rev" => -ur_fwd,
        "uθ_fwd" => uθ_fwd,
        "uθ_rev" => -uθ_fwd,
        "N_sample" => nr,
        "K_sample" => nt,
        "a" => a,
        "p" => get(KG, "p", NaN),
        "e" => get(KG, "e", NaN),
        "x" => KG["Cosθ_inc"],
        "E" => KG["Energy"],
        "Lz" => KG["AngularMomentum"],
        "Γ" => Γ,
        "Frequencies" => freqs,
        "Trajectory" => KG["Trajectory"],
        "FourVelocity" => KG["FourVelocity"],
        "CrossFunction" => KG["CrossFunction"],
        "DerivativesCrossFunction" => KG["DerivativesCrossFunction"],
        "InitialPhases" => (qt0, qr0, qθ0, qφ0),
        "initialPhases" => (qt0, qr0, qθ0, qφ0),
    )
end

function _generic_adaptive_segment_sample!(cache::GenericM2FluxCache, KG::Dict, key::GenericAdaptiveLevin2DKey, nr::Int, nt::Int)
    return get!(cache.adaptive_levin_segments, (key.level_r, key.level_theta, key.ib, key.jb, nr, nt)) do
        owner = cache.geometry_owner
        owner === nothing && return _generic_adaptive_segment_sample_cheby(KG, key, nr, nt)
        _submission_geometry_lookup!(owner, :adaptive_segments,
                (key.level_r, key.level_theta, key.ib, key.jb, nr, nt), KG) do
            _generic_adaptive_segment_sample_cheby(KG, key, nr, nt)
        end
    end
end

function _generic_adaptive_phase_basis_build(KG_samp::Dict, s::Int, a::Float64, sign::Int)
    Ω = _glevin_freqs(KG_samp)
    qr = Float64.(KG_samp["qr"])
    qθ = Float64.(KG_samp["qθ"])
    r = Float64.(KG_samp["r"])
    rs = Float64.(KG_samp["rs"])
    κ = sqrt(1.0 - a^2)
    rp = 1.0 + κ
    rm = 1.0 - κ
    log_term = log.((r .- rp) ./ (r .- rm))
    σrs = 1.0
    σlog = -1.0
    radial_base = sign .* KG_samp["Δtr"] .+ σrs .* rs
    return GenericLevinPhaseBasis(
        Ω.Ωφ .* KG_samp["Δtθ"] .- KG_samp["Δφθ"],
        Ω.Ωr .* KG_samp["Δtθ"],
        Ω.Ωθ .* KG_samp["Δtθ"] .+ qθ,
        Ω.Ωφ .* KG_samp["dtθ"] .- KG_samp["dφθ"],
        Ω.Ωr .* KG_samp["dtθ"],
        Ω.Ωθ .* KG_samp["dtθ"] .+ 1.0,
        Ω.Ωφ .* radial_base .- sign .* KG_samp["Δφr"] .+ σlog .* a .* log_term ./ (2.0κ),
        Ω.Ωr .* radial_base .+ sign .* qr,
        Ω.Ωθ .* radial_base,
    )
end

function _generic_adaptive_phase_basis!(cache::GenericM2FluxCache, KG_samp::Dict, key::GenericAdaptiveLevin2DKey, s::Int, a::Float64, sign::Int)
    nr = KG_samp["N_sample"]::Int
    nt = KG_samp["K_sample"]::Int
    return get!(cache.adaptive_levin_phase_bases, (key.level_r, key.level_theta, key.ib, key.jb, nr, nt, s, sign)) do
        _generic_adaptive_phase_basis_build(KG_samp, s, a, sign)
    end
end

@inline function _generic_adaptive_effective_theta_intervals(local_theta_intervals::Int, k::Int, l::Int = 0)
    required = nextpow(2, 2 * (l + abs(k)) + 1)
    return max(local_theta_intervals, required)
end

function _generic_adaptive_theta_weights!(cache::GenericM2FluxCache, key::GenericAdaptiveLevin2DKey, nt::Int)
    _, _, qθ_lo, qθ_hi = _generic_adaptive_segment_bounds(key)
    return get!(cache.adaptive_levin_weights, (:theta_cc, key.level_theta, key.jb, nt)) do
        owner = cache.geometry_owner
        owner === nothing && return _generic_adaptive_cc_weights(nt, qθ_lo, qθ_hi)
        _submission_geometry_lookup!(owner, :adaptive_weights,
                (:theta_cc, key.level_theta, key.jb, nt), owner.master) do
            _generic_adaptive_cc_weights(nt, qθ_lo, qθ_hi)
        end
    end
end

function _generic_adaptive_radial_levin_theta_cc(
        f1::AbstractMatrix{ComplexF64},
        f2::AbstractMatrix{ComplexF64},
        theta_weights::AbstractVector{Float64},
        theta_phase::AbstractVector{<:Number},
        radial_factor1,
        radial_factor2)
    nr, nt = size(f1)
    size(f2) == (nr, nt) || throw(ArgumentError("paired radial Levin inputs must have matching size"))
    length(theta_weights) == nt || throw(ArgumentError("theta weights length mismatch"))
    length(theta_phase) == nt || throw(ArgumentError("theta phase length mismatch"))
    weights = theta_weights .* exp.(1im .* theta_phase)
    return transpose(_levin_1d_columns_factored(f1, radial_factor1)) * weights,
           transpose(_levin_1d_columns_factored(f2, radial_factor2)) * weights
end

@inline function _generic_adaptive_energy_from_amp(amp::ComplexF64, s::Int, a::Float64, m::Int, ω::Float64)
    if s == -2
        return abs2(amp) / (4.0pi * ω^2)
    elseif s == 2
        return horizon_factor(ω, a, m) * abs2(amp)
    else
        error("Spin weight s must be either 2 or -2.")
    end
end

function _generic_adaptive_radial_gprime(KG_samp::Dict, key::GenericAdaptiveLevin2DKey, s::Int, a::Float64, ω::Float64, m::Int, n::Int, sign::Int)
    qr_lo, qr_hi, _, _ = _generic_adaptive_segment_bounds(key)
    r = Float64.(KG_samp["r"])
    drdq = Float64.(KG_samp["ur_fwd"]) ./ KG_samp["Frequencies"]["ϒr"]
    Δ = r .^ 2 .- 2.0 .* r .+ a^2
    σ = 1.0
    gq = sign .* (ω .* KG_samp["dtr"] .- m .* KG_samp["dφr"] .+ n) .+ σ .* (ω .* (r .^ 2 .+ a^2) .- a * m) ./ Δ .* drdq
    return gq .* ((qr_hi - qr_lo) / π)
end

function _generic_adaptive_segment_amplitude!(cache::GenericM2FluxCache, KG::Dict, Ysol, SH, s::Int, a::Float64, ω::Float64, m::Int, n::Int, k::Int, key::GenericAdaptiveLevin2DKey, nr::Int, nt::Int; threaded_sampling::Bool = false, sh_cache = nothing, two_wave = nothing)
    KG_samp = _generic_adaptive_segment_sample!(cache, KG, key, nr, nt)
    if two_wave !== nothing
        res = _generic_two_wave_segment_amplitude!(cache, KG_samp, two_wave, Ysol, SH, s, a, ω, m, n, k, key, nr, nt;
            threaded_sampling = threaded_sampling, sh_cache = sh_cache)
        res === nothing || return res
    end
    Ysamp = if s == -2
        threaded_sampling ? GridSampling.y_sample_m2_isem_threaded(Ysol, KG_samp) : GridSampling.y_sample_m2_isem(Ysol, KG_samp)
    else
        threaded_sampling ? GridSampling.y_sample_p2_isem_threaded(Ysol, KG_samp) : GridSampling.y_sample_p2_isem(Ysol, KG_samp)
    end
    swsh_eval = () -> threaded_sampling ? GridSampling.swsh_sample_threaded(SH, KG_samp) : GridSampling.swsh_sample(SH, KG_samp)
    SHsamp = sh_cache === nothing ? swsh_eval() : get!(swsh_eval, sh_cache, (key.level_theta, key.jb, nt))
    Jpp, Jpm, Jmp, Jmm, _, _, _, _, _, _, prefactor = if s == -2
        integrand_generic_sample_cheby(KG_samp, Ysamp, SHsamp, n, k, -2; geometry = _generic_geometry_for_sample(cache, KG_samp))
    else
        integrand_generic_sample_cheby(KG_samp, Ysamp, SHsamp, n, k, 2; geometry = _generic_geometry_for_sample(cache, KG_samp))
    end

    basis_plus = _generic_adaptive_phase_basis!(cache, KG_samp, key, s, a, 1)
    basis_minus = _generic_adaptive_phase_basis!(cache, KG_samp, key, s, a, -1)
    radial_internal = reshape(exp.(1im .* _internal_radial_phase(KG_samp, s, a, ω, m).phase_values), :, 1)
    rfactor_plus = _cached_generic_levin_phase_factor!(cache, (:adaptive_radial, key.level_r, key.ib, s, m, n, k, 1, nr)) do
        _levin_1d_local_phase_factor(_generic_adaptive_radial_gprime(KG_samp, key, s, a, ω, m, n, 1), _glevin_radial(basis_plus, m, n, k); local_order = nr)
    end
    rfactor_minus = _cached_generic_levin_phase_factor!(cache, (:adaptive_radial, key.level_r, key.ib, s, m, n, k, -1, nr)) do
        _levin_1d_local_phase_factor(_generic_adaptive_radial_gprime(KG_samp, key, s, a, ω, m, n, -1), _glevin_radial(basis_minus, m, n, k); local_order = nr)
    end
    theta_weights = _generic_adaptive_theta_weights!(cache, key, nt)
    theta_phase = _glevin_theta(basis_plus, m, n, k).phase
    Fa = ComplexF64.(Jpp ./ radial_internal)
    Fb = ComplexF64.(Jmp ./ radial_internal)
    integralpp, integralmp = _generic_adaptive_radial_levin_theta_cc(Fa, Fb, theta_weights, theta_phase, rfactor_plus, rfactor_minus)
    Fa = ComplexF64.(Jpm ./ radial_internal)
    Fb = ComplexF64.(Jmm ./ radial_internal)
    integralpm, integralmm = _generic_adaptive_radial_levin_theta_cc(Fa, Fb, theta_weights, -theta_phase, rfactor_plus, rfactor_minus)
    qr_lo, qr_hi, _, _ = _generic_adaptive_segment_bounds(key)
    return ComplexF64((integralpp + integralpm + integralmp + integralmm) * prefactor * ((qr_hi - qr_lo) / π))
end

# Generic segment with Y of s = -2 split into its two waves (see YTwoWave): the integrand of each wave, the out wave
# with the radial Levin phase as before and the in wave with that phase less 2 omega r* (its e^{-2 i omega r*} is no
# longer left to the smooth part), as for eccentric orbits. nothing when the samples are not available.
function _generic_two_wave_segment_amplitude!(cache::GenericM2FluxCache, KG_samp::Dict, w, Ysol, SH, s::Int, a::Float64, ω::Float64, m::Int, n::Int, k::Int, key::GenericAdaptiveLevin2DKey, nr::Int, nt::Int; threaded_sampling::Bool = false, sh_cache = nothing)
    parts = _y_two_wave_samples(w, KG_samp, GridSampling._isem_gsn_incidence_amplitude(Ysol))
    parts === nothing && return nothing
    parts.out["params"] = Ysol.mode
    parts.in["params"] = Ysol.mode
    swsh_eval = () -> threaded_sampling ? GridSampling.swsh_sample_threaded(SH, KG_samp) : GridSampling.swsh_sample(SH, KG_samp)
    SHsamp = sh_cache === nothing ? swsh_eval() : get!(swsh_eval, sh_cache, (key.level_theta, key.jb, nt))
    geometry = _generic_geometry_for_sample(cache, KG_samp)
    Jo = integrand_generic_sample_cheby(KG_samp, parts.out, SHsamp, n, k, -2; geometry = geometry)
    Ji = integrand_generic_sample_cheby(KG_samp, parts.in, SHsamp, n, k, -2; geometry = geometry)
    prefactor = Jo[11]
    basis_plus = _generic_adaptive_phase_basis!(cache, KG_samp, key, s, a, 1)
    basis_minus = _generic_adaptive_phase_basis!(cache, KG_samp, key, s, a, -1)
    radial_internal = reshape(exp.(1im .* _internal_radial_phase(KG_samp, s, a, ω, m).phase_values), :, 1)
    rfactor_plus = _cached_generic_levin_phase_factor!(cache, (:adaptive_radial, key.level_r, key.ib, s, m, n, k, 1, nr)) do
        _levin_1d_local_phase_factor(_generic_adaptive_radial_gprime(KG_samp, key, s, a, ω, m, n, 1), _glevin_radial(basis_plus, m, n, k); local_order = nr)
    end
    rfactor_minus = _cached_generic_levin_phase_factor!(cache, (:adaptive_radial, key.level_r, key.ib, s, m, n, k, -1, nr)) do
        _levin_1d_local_phase_factor(_generic_adaptive_radial_gprime(KG_samp, key, s, a, ω, m, n, -1), _glevin_radial(basis_minus, m, n, k); local_order = nr)
    end
    # in wave: radial phase - 2 omega r*, its q derivative - 2 omega (r^2 + a^2) / Delta dr/dq (same segment Jacobian)
    rs = Float64.(KG_samp["rs"])
    r = Float64.(KG_samp["r"])
    qr_lo, qr_hi, _, _ = _generic_adaptive_segment_bounds(key)
    shift_prime = 2ω .* (r .^ 2 .+ a^2) ./ (r .^ 2 .- 2.0 .* r .+ a^2) .* (Float64.(KG_samp["ur_fwd"]) ./ KG_samp["Frequencies"]["ϒr"]) .*
        ((qr_hi - qr_lo) / π)
    rfactor_plus_in = _cached_generic_levin_phase_factor!(cache, (:adaptive_radial_in, key.level_r, key.ib, s, m, n, k, 1, nr)) do
        _levin_1d_local_phase_factor(_generic_adaptive_radial_gprime(KG_samp, key, s, a, ω, m, n, 1) .- shift_prime,
            _glevin_radial(basis_plus, m, n, k) .- 2ω .* rs; local_order = nr)
    end
    rfactor_minus_in = _cached_generic_levin_phase_factor!(cache, (:adaptive_radial_in, key.level_r, key.ib, s, m, n, k, -1, nr)) do
        _levin_1d_local_phase_factor(_generic_adaptive_radial_gprime(KG_samp, key, s, a, ω, m, n, -1) .- shift_prime,
            _glevin_radial(basis_minus, m, n, k) .- 2ω .* rs; local_order = nr)
    end
    rotate = reshape(exp.(2im .* (ω .* rs)), :, 1)
    theta_weights = _generic_adaptive_theta_weights!(cache, key, nt)
    theta_phase = _glevin_theta(basis_plus, m, n, k).phase
    total = zero(ComplexF64)
    for (J, rot, fp, fm) in ((Jo, 1, rfactor_plus, rfactor_minus), (Ji, rotate, rfactor_plus_in, rfactor_minus_in))
        Jpp, Jpm, Jmp, Jmm = J[1], J[2], J[3], J[4]
        ipp, imp = _generic_adaptive_radial_levin_theta_cc(ComplexF64.(Jpp ./ radial_internal .* rot), ComplexF64.(Jmp ./ radial_internal .* rot),
            theta_weights, theta_phase, fp, fm)
        ipm, imm = _generic_adaptive_radial_levin_theta_cc(ComplexF64.(Jpm ./ radial_internal .* rot), ComplexF64.(Jmm ./ radial_internal .* rot),
            theta_weights, -theta_phase, fp, fm)
        total += ipp + ipm + imp + imm
    end
    return ComplexF64(total * prefactor * ((qr_hi - qr_lo) / π))
end

# Per-m cache for the generic trapezoidal integrand: the azimuthal phases exp(-i m Δφ) on the radial and polar
# grids, the horizon log-phase exp(-i a m log((r-r+)/(r-r-))/(2κ)) and per-mode scratch vectors, layered on the
# m-independent orbit geometry (shared through the geometry owner when one is attached, see _cached_m2_mcache!).
function _generic_m2_m_cache(KG_samp::Dict, m::Int, geometry::GenericM2Geometry = _generic_m2_geometry(KG_samp))
    r = geometry.r
    N = geometry.N
    K = geometry.K
    a = geometry.a
    rp = 1.0 + sqrt(1.0 - a^2)
    rm = 1.0 - sqrt(1.0 - a^2)
    inv2kappa = 1.0 / (2.0 * sqrt(1.0 - a^2))
    dphir = geometry.dphir
    dphitheta = geometry.dphitheta
    m_phase_r = Vector{ComplexF64}(undef, N)
    m_log_phase = Vector{ComplexF64}(undef, N)
    @inbounds for i in 1:N
        ri = r[i]
        m_phase_r[i] = exp(-im * m * dphir[i])
        m_log_phase[i] = exp(-im * a * m * log((ri - rp) / (ri - rm)) * inv2kappa)
    end
    m_phase_theta = Vector{ComplexF64}(undef, K)
    @inbounds for j in 1:K
        m_phase_theta[j] = exp(-im * m * dphitheta[j])
    end
    radial_phase = Vector{ComplexF64}(undef, N)
    radial_tortoise = Vector{ComplexF64}(undef, N)
    theta_phase = Vector{ComplexF64}(undef, K)
    partial = Vector{ComplexF64}(undef, Threads.maxthreadid())
    return GenericM2MCache(geometry.r, geometry.rs, geometry.theta, geometry.dtr, geometry.dttheta,
        geometry.dphir, geometry.dphitheta, geometry.cross, geometry.initial_phases,
        geometry.wr, geometry.wtheta, geometry.qr, geometry.qtheta,
        m_phase_r, m_phase_theta, m_log_phase, geometry.Np, geometry.Nm, geometry.Np2, geometry.Nm2,
        geometry.Lp, geometry.Lm, geometry.Lp2, geometry.Lm2, geometry.st, geometry.ct,
        geometry.invst, geometry.invst2, geometry.termM, geometry.uthetap, geometry.uthetam,
        geometry.rho, geometry.rhobar, geometry.invrho, geometry.rho_minus, geometry.rho_plus,
        radial_phase, radial_tortoise, theta_phase, partial,
        N, K, geometry.Gamma, geometry.E, geometry.Lz, a, m)
end

function _generic_geometry_for_sample(cache, KG_samp::Dict)
    cache isa GenericM2FluxCache || return nothing
    owner = cache.geometry_owner
    owner === nothing && return nothing
    return _submission_geometry_lookup!(owner, :geometries, KG_samp, owner.master) do
        KG_samp["Trajectory"] === owner.master["Trajectory"] &&
            KG_samp["Frequencies"] === owner.master["Frequencies"] ||
            throw(ArgumentError("Geometry sample belongs to another orbit"))
        _generic_m2_geometry(KG_samp)
    end
end

function _cached_m2_mcache!(cache::GenericM2FluxCache, KG_samp::Dict, m::Int)
    key = (m, KG_samp["N_sample"], KG_samp["K_sample"])
    return get!(cache.mcaches, key) do
        geometry = _generic_geometry_for_sample(cache, KG_samp)
        geometry === nothing ? _generic_m2_m_cache(KG_samp, m) : _generic_m2_m_cache(KG_samp, m, geometry)
    end
end

@inline function _relative_energy_change(new_energy, old_energy)
    return abs(new_energy - old_energy) / max(min(abs(new_energy), abs(old_energy)), eps(Float64))
end

@inline function _low_flux_cutoff(max_flux::Float64, tol::Float64)
    return min(0.1 * max(max_flux, eps(Float64)) * tol, 1e-16)
end

@inline function _suspect_min_sample(min_stop::Int, max_stop::Int, excess::Float64, level100::Int, level1e4::Int, level1e8::Int)
    target = min_stop
    if excess > 1e8
        target = max(target, level1e8)
    elseif excess > 1e4
        target = max(target, level1e4)
    elseif excess > 100.0
        target = max(target, level100)
    elseif excess > 10.0
        target = max(target, 2 * min_stop)
    end

    return min(target, max_stop)
end

@inline function _eccentric_fourier_min_sample(min_stop::Int, max_stop::Int, n::Integer)
    harmonic = abs(n)
    harmonic == 0 && return min_stop
    target = nextpow(2, max(min_stop, 4 * harmonic))
    return min(target, max_stop)
end

# Fewest radial trapezoidal intervals that resolve the integrand's phase: the largest rate, per unit
# q_r on [0, pi], of n q_r + omega Delta t_r - m Delta phi_r plus that of the carrier omega r_*, read off
# the dense master grid. 4|n| alone misses the Delta phi_r term near periapsis: at (a, p, e) = (0.9, 8, 0.95)
# the counter-rotating mode (n, m, l) = (101, -18, 18) needs 1063 intervals, and at N = 256 and 512 it
# settled on an aliased 4.1e-7 instead of 6e-25.
# max over the derivative pairs of |n + omega dt - m dphi|: the linear part peaks at the support point of the
# direction (omega, -m) and is lowest at that of (-omega, m); each is read from the four stored directions
# around it.
function _support_phase_rate(dt::Vector{Float64}, dφ::Vector{Float64}, ω::Float64, m::Float64, n::Float64)
    (ω == 0.0 && m == 0.0) && return abs(n)
    K = length(dt)
    function support(vx, vy)
        θ = mod(atan(vy, vx), 2π)
        k0 = floor(Int, θ / (2π) * K)
        best = -Inf
        @inbounds for j in k0 - 1:k0 + 2
            i = mod(j, K) + 1
            best = max(best, vx * dt[i] + vy * dφ[i])
        end
        return best
    end
    high = support(ω, -m)
    low = -support(-ω, m)
    return max(abs(high + n), abs(low + n))
end

function _radial_phase_min_sample(KG_master::Dict, ω, m::Integer, n::Integer, min_stop::Int, max_stop::Int)
    data = get(KG_master, "radial_phase_rate", nothing)
    if data !== nothing
        # dense masters carry the support points of the derivative pairs (GridSampling._radial_phase_rate_data)
        needed = _support_phase_rate(data.dt, data.dφ, Float64(ω), Float64(m), Float64(n)) + abs(ω) * data.max_drs
        isfinite(needed) || return max_stop
        return min(max(min_stop, nextpow(2, max(1, ceil(Int, needed)))), max_stop)
    end
    Δt = KG_master["Δtr"]
    Δφ = KG_master["Δφr"]
    rs = KG_master["rs"]
    intervals = length(Δt) - 1
    intervals > 0 || return min_stop
    h = π / intervals
    rate = 0.0
    carrier = 0.0
    @inbounds for i in 1:intervals
        rate = max(rate, abs((ω * (Δt[i + 1] - Δt[i]) - m * (Δφ[i + 1] - Δφ[i])) / h + n))
        carrier = max(carrier, abs(ω * (rs[i + 1] - rs[i]) / h))
    end
    needed = rate + carrier
    isfinite(needed) || return max_stop
    return min(max(min_stop, nextpow(2, max(1, ceil(Int, needed)))), max_stop)
end

function _phase_vector_recurrence!(out::Vector{ComplexF64}, base_omega::Float64, freq_vec::Vector{Float64}, mode_index::Int, step::Float64, fixed_phase::Vector{ComplexF64})
    qphase = 1.0 + 0.0im
    qstep = exp(im * mode_index * step)
    @inbounds for i in eachindex(freq_vec)
        out[i] = exp(im * base_omega * freq_vec[i]) * qphase * fixed_phase[i]
        qphase *= qstep
    end
    return out
end

function _generic_m2_integral_threaded(cache::GenericM2MCache, Y_samp::Dict, SH_samp::Dict, omega::Float64, n::Int, k::Int; new_only::Bool = false)
    N = cache.N
    K = cache.K
    a = cache.a
    m = cache.m
    dqr = pi / (N - 1)
    dqtheta = pi / (K - 1)
    radial_phase = _phase_vector_recurrence!(cache.radial_phase, omega, cache.dtr, n, dqr, cache.m_phase_r)
    radial_tortoise = cache.radial_tortoise
    @inbounds for i in 1:N
        radial_tortoise[i] = exp(im * omega * cache.rs[i]) * cache.m_log_phase[i]
    end
    theta_phase = _phase_vector_recurrence!(cache.theta_phase, omega, cache.dttheta, k, dqtheta, cache.m_phase_theta)
    Binc = Y_samp["Binc"]::ComplexF64
    Y = Y_samp["Y"]::Vector{ComplexF64}
    Yp = Y_samp["Yp"]::Vector{ComplexF64}
    X = Y_samp["X"]::Vector{ComplexF64}
    S0 = SH_samp["S0"]::Vector{ComplexF64}
    S1 = SH_samp["S1"]::Vector{ComplexF64}
    S2 = SH_samp["S2"]::Vector{ComplexF64}
    dt_r, dt_theta, dphi_r, dphi_theta = cache.cross
    qt0, qr0, qtheta0, qphi0 = cache.initial_phases
    Xi0 = Float64(m * (dphi_r(qr0) + dphi_theta(qtheta0) - qphi0) -
                  omega * (dt_r(qr0) + dt_theta(qtheta0) - qt0) -
                  k * qtheta0 - n * qr0)
    prefactor = 4im * pi * omega * exp(im * Xi0) / (cache.Gamma * Binc)
    inv4pi2 = 1.0 / (4.0 * pi^2)
    total = 0.0 + 0.0im
    @inbounds for j in 1:K
        total_j = 0.0 + 0.0im
        stj = cache.st[j]
        invstj = cache.invst[j]
        invst2j = cache.invst2[j]
        ctj = cache.ct[j]
        L1j = -m * invstj + a * omega * stj + ctj * invstj
        L2j = -m * invstj + a * omega * stj + 2.0 * ctj * invstj
        L2pj = m * ctj * invst2j + a * omega * ctj - 2.0 * invst2j
        S0j = S0[j]
        S1j = S1[j]
        S2j = S2[j]
        L2S = S1j + L2j * S0j
        L1Sp = S2j + L1j * S1j
        L1L2S = L1Sp + L2pj * S0j + L2j * S1j + L1j * L2j * S0j
        theta_const = 3im * a * ctj * S0j + 2im * a * stj * S1j - 1im * a * stj * L2j * S0j
        theta_L1 = 3im * a * stj * S0j
        exp_theta_p = theta_phase[j]
        exp_theta_m = conj(theta_phase[j])
        Mpj = cache.termM[j] + cache.uthetap[j]
        Mmj = cache.termM[j] + cache.uthetam[j]
        Mp2 = Mpj * Mpj
        Mm2 = Mmj * Mmj
        @inbounds for i in (new_only ? (2:2:N) : (1:N))
            r = cache.r[i]
            r2 = r * r
            rhoi = cache.rho[i, j]
            rhobari = cache.rhobar[i, j]
            Yi = Y[i]
            Ypi = Yp[i]
            Xi = X[i]
            phase_r = radial_tortoise[i]
            L1pL2pS = cache.invrho[i, j] * L1L2S + theta_const + theta_L1 * L1j
            Wnn = rhobari * L1pL2pS * r2 * Yi * phase_r / 2.0
            termA = L2S + im * a * stj * cache.rho_minus[i, j] * S0j
            termB = 2.0 * Yi + r * Ypi
            termC = L2S * cache.rho_plus[i, j] * r * Yi
            Wnm = (-r * rhobari * (termA * termB + termC) / rhoi) * phase_r
            termD = Xi / (2.0 * sqrt(r2 + a^2))
            termE = (Yi + 2.0 * r * Ypi) * phase_r
            termF = rhoi * r * (2.0 * Yi + r * Ypi) * phase_r
            Wmm = S0j * rhobari * (termD + termE + termF) / rhoi
            Np = cache.Np[i]
            Nm = cache.Nm[i]
            exp_rp = radial_phase[i]
            exp_rm = conj(radial_phase[i])
            Jpp = (Wnn * cache.Np2[i] + Wnm * Np * Mpj + Wmm * Mp2) * exp_rp * exp_theta_p * inv4pi2
            Jpm = (Wnn * cache.Np2[i] + Wnm * Np * Mmj + Wmm * Mm2) * exp_rp * exp_theta_m * inv4pi2
            Jmp = (Wnn * cache.Nm2[i] + Wnm * Nm * Mpj + Wmm * Mp2) * exp_rm * exp_theta_p * inv4pi2
            Jmm = (Wnn * cache.Nm2[i] + Wnm * Nm * Mmj + Wmm * Mm2) * exp_rm * exp_theta_m * inv4pi2
            total_j += cache.wr[i] * (Jpp + Jpm + Jmp + Jmm)
        end
        total += cache.wtheta[j] * total_j
    end
    return prefactor * total
end

function _generic_p2_integral_threaded(cache::GenericM2MCache, Y_samp::Dict, SH_samp::Dict, omega::Float64, lambda::Float64, n::Int, k::Int; new_only::Bool = false)
    N = cache.N
    K = cache.K
    a = cache.a
    m = cache.m
    dqr = pi / (N - 1)
    dqtheta = pi / (K - 1)
    radial_phase = _phase_vector_recurrence!(cache.radial_phase, omega, cache.dtr, n, dqr, cache.m_phase_r)
    radial_tortoise = cache.radial_tortoise
    @inbounds for i in 1:N
        radial_tortoise[i] = exp(-im * omega * cache.rs[i]) * conj(cache.m_log_phase[i])
    end
    theta_phase = _phase_vector_recurrence!(cache.theta_phase, omega, cache.dttheta, k, dqtheta, cache.m_phase_theta)
    Cinc = Y_samp["Cinc"]::ComplexF64
    Y = Y_samp["Y"]::Vector{ComplexF64}
    Yp = Y_samp["Yp"]::Vector{ComplexF64}
    X = Y_samp["X"]::Vector{ComplexF64}
    S0 = SH_samp["S0"]::Vector{ComplexF64}
    S1 = SH_samp["S1"]::Vector{ComplexF64}
    S2 = SH_samp["S2"]::Vector{ComplexF64}
    dt_r, dt_theta, dphi_r, dphi_theta = cache.cross
    qt0, qr0, qtheta0, qphi0 = cache.initial_phases
    rp = 1.0 + sqrt(1.0 - a^2)
    kappa = omega - a * m / (2.0 * rp)
    c0 = 24 + 12im * omega + lambda * (10 + lambda) - 12 * a * omega * (a * omega - m)
    c1 = -32im * a * m - 8im * a * m * lambda + 8im * a^2 * omega * (1 + lambda)
    c2 = 12 * a^2 - 24im * a * m - 24 * a^2 * m^2 + 24im * a^2 * omega + 48 * a^3 * m * omega - 24 * a^4 * omega^2
    c3 = -24im * a^3 * (a * omega - m) - 24 * a^2
    c4 = 12 * a^4
    eta = c0 + c1 / rp + c2 / rp^2 + c3 / rp^3 + c4 / rp^4
    factor = 2 * sqrt(2) * rp^(3 / 2) * (((4 * omega) * (im - 4 * omega) - a * m * (im - 8 * omega) - a^2 * (m^2 + 2im * omega - 4 * omega^2)) * rp^2 +
        a^2 * (im - 4 * omega) * (a * m - 2 * omega) * rp) / (2 * rp^3 * (24 + 10 * lambda + lambda^2 + 12im * omega) -
        rp^2 * (8im * a * m * (11 + 2 * lambda + 6im * omega) + a^2 * (24 + 24 * m^2 + 10 * lambda + lambda^2 - 28im * omega - 16im * lambda * omega + 48 * omega^2)) +
        8im * a^3 * rp * (m * (7 + lambda - 6im * omega) - a * omega * (4 + lambda)) + 12 * a^5 * omega * (a * omega - 3 * m))
    Xi0 = Float64(m * (dphi_r(qr0) + dphi_theta(qtheta0) - qphi0) -
                  omega * (dt_r(qr0) + dt_theta(qtheta0) - qt0) -
                  k * qtheta0 - n * qr0)
    prefactor = -im * pi * factor * eta * exp(im * Xi0) / (cache.Gamma * kappa * Cinc)
    inv4pi2 = 1.0 / (4.0 * pi^2)
    total = 0.0 + 0.0im
    @inbounds for j in 1:K
        total_j = 0.0 + 0.0im
        stj = cache.st[j]
        invstj = cache.invst[j]
        invst2j = cache.invst2[j]
        ctj = cache.ct[j]
        L1j = m * invstj - a * omega * stj + ctj * invstj
        L2j = m * invstj - a * omega * stj + 2.0 * ctj * invstj
        L2pj = -m * ctj * invst2j - a * omega * ctj - 2.0 * invst2j
        S0j = S0[j]
        S1j = S1[j]
        S2j = S2[j]
        L2S = S1j + L2j * S0j
        L1Sp = S2j + L1j * S1j
        L1L2S = L1Sp + L2pj * S0j + L2j * S1j + L1j * L2j * S0j
        theta_const = 3im * a * ctj * S0j + 2im * a * stj * S1j - 1im * a * stj * L2j * S0j
        theta_L1 = 3im * a * stj * S0j
        exp_theta_p = theta_phase[j]
        exp_theta_m = conj(theta_phase[j])
        Mpj = -cache.termM[j] + cache.uthetap[j]
        Mmj = -cache.termM[j] + cache.uthetam[j]
        Mp2 = Mpj * Mpj
        Mm2 = Mmj * Mmj
        @inbounds for i in (new_only ? (2:2:N) : (1:N))
            r = cache.r[i]
            r2 = r * r
            rhoi = cache.rho[i, j]
            rhobari = cache.rhobar[i, j]
            Yi = Y[i]
            Ypi = Yp[i]
            Xi = X[i]
            phase_r = radial_tortoise[i]
            L1pL2pS = cache.invrho[i, j] * L1L2S + theta_const + theta_L1 * L1j
            Wll = 2.0 * rhobari * L1pL2pS * r2 * Yi * phase_r
            termA = L2S + im * a * stj * cache.rho_minus[i, j] * S0j
            termB = 2.0 * Yi + r * Ypi
            termC = L2S * cache.rho_plus[i, j] * r * Yi
            Wlm = 4.0 * (r * rhobari * (termA * termB + termC) / rhoi) * phase_r
            termD = Xi / (2.0 * sqrt(r2 + a^2))
            termE = (Yi + 2.0 * r * Ypi) * phase_r
            termF = rhoi * r * (2.0 * Yi + r * Ypi) * phase_r
            Wmm = 4.0 * S0j * rhobari * (termD + termE + termF) / rhoi
            exp_rp = radial_phase[i]
            exp_rm = conj(radial_phase[i])
            Jpp = (Wll * cache.Lp2[i] + Wlm * cache.Lp[i] * Mpj + Wmm * Mp2) * exp_rp * exp_theta_p * inv4pi2
            Jpm = (Wll * cache.Lp2[i] + Wlm * cache.Lp[i] * Mmj + Wmm * Mm2) * exp_rp * exp_theta_m * inv4pi2
            Jmp = (Wll * cache.Lm2[i] + Wlm * cache.Lm[i] * Mpj + Wmm * Mp2) * exp_rm * exp_theta_p * inv4pi2
            Jmm = (Wll * cache.Lm2[i] + Wlm * cache.Lm[i] * Mmj + Wmm * Mm2) * exp_rm * exp_theta_m * inv4pi2
            total_j += cache.wr[i] * (Jpp + Jpm + Jmp + Jmm)
        end
        total += cache.wtheta[j] * total_j
    end
    return prefactor * total
end

function _generic_m2_integral_cached!(cache::GenericM2FluxCache, KG_master::Dict, Y_samp::Dict, SH_samp::Dict, omega::Float64, m::Int, n::Int, k::Int, N::Int, K::Int; new_only::Bool = false)
    KG_samp = _cached_generic_sample!(cache, KG_master, N, K)
    mcache = _cached_m2_mcache!(cache, KG_samp, m)
    return _generic_m2_integral_threaded(mcache, Y_samp, SH_samp, omega, n, k; new_only)
end

function _generic_p2_integral_cached!(cache::GenericM2FluxCache, KG_master::Dict, Y_samp::Dict, SH_samp::Dict, omega::Float64, lambda::Float64, m::Int, n::Int, k::Int, N::Int, K::Int; new_only::Bool = false)
    KG_samp = _cached_generic_sample!(cache, KG_master, N, K)
    mcache = _cached_m2_mcache!(cache, KG_samp, m)
    return _generic_p2_integral_threaded(mcache, Y_samp, SH_samp, omega, lambda, n, k; new_only)
end

# Generic-orbit mode flux by nested trapezoidal refinement on subsamples of the dense master grid, doubling
# N (and K when the polar band looks under-resolved) until the energy flux converges to sample_tol.
function generic_mode_flux_from_master_cached!(cache::GenericM2FluxCache, KG_master::Dict, s::Int, l::Int, m::Int, n::Int, k::Int; N0::Int = 64, K0::Int = 16, Nmax::Int = 2^14, Kmax::Int = 2^12, sample_tol::Float64 = 1e-3, tol::Float64 = 1e-8, max_flux::Float64 = 1.0, mode_abs_floor::Float64 = 1e-16, threaded_sampling::Bool = false, arena = nothing)
    _check_mode_geometry(cache, KG_master)
    if !(s == -2 || s == 2)
        error("Spin weight s must be either 2 or -2.")
    end
    ispow2(N0) || throw(ArgumentError("N0 must be a power of 2"))
    ispow2(K0) || throw(ArgumentError("K0 must be a power of 2"))
    ispow2(Nmax) || throw(ArgumentError("Nmax must be a power of 2"))
    ispow2(Kmax) || throw(ArgumentError("Kmax must be a power of 2"))
    N0 <= Nmax || throw(ArgumentError("N0 must not exceed Nmax"))
    K0 <= Kmax || throw(ArgumentError("K0 must not exceed Kmax"))

    Frequencies = KG_master["Frequencies"]
    Γ = Frequencies["ϒt"]
    ϒr = Frequencies["ϒr"]
    ϒθ = Frequencies["ϒθ"]
    ϒφ = Frequencies["ϒϕ"]
    a = KG_master["a"]
    ω = (m * ϒφ + n * ϒr + k * ϒθ) / Γ
    if _skip_radiative_mode(s, a, m, ω)
        res = _zero_radiative_mode(ω, KG_master; reason = s == -2 ? "infinity_static_frequency" : "horizon_static_frequency")
        res["N_sample_requested"] = N0
        res["K_sample_requested"] = K0
        res["N_sample"] = N0
        res["K_sample"] = K0
        return res
    end
    SH = _binary64_harmonic(s, l, m, a * ω; method = "jacobi")
    Ysol = _generic_isem_y_solution(s, l, m, a, ω; lambda = SH.lambda, check_radii = () -> _orbit_check_radii(KG_master), arena)

    # Resolve the polar harmonic band independently of the radial grid.
    K_band = min(max(K0, nextpow(2, l + abs(k) + 1)), Kmax)
    N = N0
    K = K_band
    KG_samp = _cached_generic_sample!(cache, KG_master, N, K)
    radii = KG_samp["r"]
    phase_extent = abs(ω) * (maximum(KG_samp["rs"]) - minimum(KG_samp["rs"]))
    # Build a checked table only when it replaces at least as many direct Y calls.
    # The three independent self-check calls count towards this work comparison.
    table_calls = GridSampling._generic_y_initial_points(Float64(phase_extent)) +
        length(GridSampling.YINTERP_CHECK_FRACTIONS)
    y_attempted = length(radii) >= table_calls
    ycheck = y_attempted ? GridSampling._checked_generic_y_table(
        Ysol, Float64(minimum(radii)), Float64(maximum(radii)), Float64(phase_extent)) :
        (table=nothing, points=0, doublings=0, fallback=false, self_check_error=NaN)
    ytab = ycheck.table
    Ysamp = if ytab !== nothing
        GridSampling.y_sample_from_table(Ysol, ytab, KG_samp, s == -2 ? "Binc" : "Cinc")
    elseif s == -2
        threaded_sampling ? GridSampling.y_sample_m2_isem_threaded(Ysol, KG_samp) : GridSampling.y_sample_m2_isem(Ysol, KG_samp)
    else
        threaded_sampling ? GridSampling.y_sample_p2_isem_threaded(Ysol, KG_samp) : GridSampling.y_sample_p2_isem(Ysol, KG_samp)
    end
    SHsamp = threaded_sampling ? GridSampling.swsh_sample_threaded(SH, KG_samp) : GridSampling.swsh_sample(SH, KG_samp)
    lambda = Float64((Ysamp["params"]).lambda)   # some SpinWeightedSpheroidalHarmonics versions return an Int at a = 0
    integral = s == -2 ? _generic_m2_integral_cached!(cache, KG_master, Ysamp, SHsamp, ω, m, n, k, N, K) : _generic_p2_integral_cached!(cache, KG_master, Ysamp, SHsamp, ω, lambda, m, n, k, N, K)
    hf = s == 2 ? horizon_factor(ω, a, m) : 0.0
    energy = s == -2 ? abs2(integral) / (4.0pi * ω^2) : hf * abs2(integral)
    flux_scale = max(max_flux, eps(Float64))
    effective_sample_tol = min(sample_tol, 3.0 * sqrt(tol))
    min_stop_N = _radial_phase_min_sample(KG_master, ω, m, n,
        _eccentric_fourier_min_sample(min(max(4N0, 256), Nmax), Nmax, n), Nmax)
    min_stop_K = K_band

    while N < Nmax || K < Kmax
        # Coarse radial grids can alias; assess polar suspicion after the n-aware floor.
        need_K = N >= min_stop_N && max_flux > 100 * eps(Float64) &&
            K < _suspect_min_sample(min_stop_K, Kmax, abs(energy) / flux_scale, 256, 512, 512)
        N2 = min(2N, Nmax)
        K2 = need_K ? min(2K, Kmax) : K
        (N2 == N && K2 == K) && break
        next_sample = _cached_generic_sample!(cache, KG_master, N2, K2)
        if !y_attempted && N2 - N >= table_calls
            ycheck = GridSampling._checked_generic_y_table(
                Ysol, Float64(minimum(radii)), Float64(maximum(radii)), Float64(phase_extent))
            ytab = ycheck.table
            y_attempted = true
        end
        next_Ysamp = if ytab !== nothing
            GridSampling.refine_generic_y_sample_from_table(
                Ysol, ytab, Ysamp, next_sample, s == -2 ? "Binc" : "Cinc")
        else
            threaded_sampling ? GridSampling.refine_generic_y_sample_threaded(Ysol, Ysamp, next_sample) :
                GridSampling.refine_generic_y_sample(Ysol, Ysamp, next_sample)
        end
        next_SHsamp = threaded_sampling ? GridSampling.refine_generic_swsh_sample_threaded(SH, SHsamp, next_sample) : GridSampling.refine_generic_swsh_sample(SH, SHsamp, next_sample)
        lambda = Float64((next_Ysamp["params"]).lambda)
        integral2 = if K2 == K && N2 == 2N
            # Old nodes retain half their weight; evaluate only the inserted radial nodes.
            0.5 * integral + (s == -2 ?
                _generic_m2_integral_cached!(cache, KG_master, next_Ysamp, next_SHsamp, ω, m, n, k, N2, K2; new_only=true) :
                _generic_p2_integral_cached!(cache, KG_master, next_Ysamp, next_SHsamp, ω, lambda, m, n, k, N2, K2; new_only=true))
        else
            s == -2 ? _generic_m2_integral_cached!(cache, KG_master, next_Ysamp, next_SHsamp, ω, m, n, k, N2, K2) :
                _generic_p2_integral_cached!(cache, KG_master, next_Ysamp, next_SHsamp, ω, lambda, m, n, k, N2, K2)
        end
        energy2 = s == -2 ? abs2(integral2) / (4.0pi * ω^2) : hf * abs2(integral2)
        N = N2
        K = K2
        excess = abs(energy2) / flux_scale
        factor = excess <= 1.0 ? 1.0 : min(sqrt(excess), 50.0)
        low_flux_cutoff = _low_flux_cutoff(max_flux, tol)
        relE = _relative_energy_change(energy2, energy)
        previous_energy = energy
        KG_samp = next_sample
        Ysamp = next_Ysamp
        SHsamp = next_SHsamp
        integral = integral2
        energy = energy2
        significant_for_alias = abs(energy2) > low_flux_cutoff
        allow_stop = (N2 >= min_stop_N && K2 >= min_stop_K) || !significant_for_alias
        has_flux_reference = max_flux > 100 * eps(Float64)
        # a mode is negligible only when two consecutive refinement levels are below the floor
        low_flux_done = mode_abs_floor > 0.0 && abs(energy2) < mode_abs_floor && abs(previous_energy) < mode_abs_floor
        suspect_min_N = has_flux_reference && !low_flux_done ? _suspect_min_sample(min_stop_N, Nmax, excess, 1024, 2048, 4096) : min_stop_N
        suspect_min_K = min_stop_K
        suspect_needs_extra = has_flux_reference && !low_flux_done && (N2 < suspect_min_N || K2 < suspect_min_K)
        if relE == 0.0
            if allow_stop && !suspect_needs_extra
                break
            end
            continue
        end
        if allow_stop && !suspect_needs_extra && (factor * relE <= effective_sample_tol || (abs(energy2) < low_flux_cutoff && abs(previous_energy) < low_flux_cutoff) || low_flux_done)
                break
        end
    end

    carter_factor = _carter_factor(KG_samp, m, ω)
    res = Dict(
        "Amplitude" => integral,
        "omega" => ω,
        "EnergyFlux" => energy,
        "AngularMomentumFlux" => s == -2 ? m * abs2(integral) / (4.0pi * ω^3) : hf * m * abs2(integral) / ω,
        "CarterConstantFlux" => s == -2 ? abs2(integral) * (carter_factor + k * ϒθ) / (2.0pi * ω^3) : 2 * hf * abs2(integral) * (carter_factor + k * ϒθ) / ω,
        "Trajectory" => KG_samp,
        "YSolution" => Ysamp,
        "SWSH" => SHsamp,
        "N_sample_requested" => N0,
        "K_sample_requested" => K0,
        "N_sample" => N,
        "K_sample" => K,
        "YInterpolationPoints" => ycheck.points,
        "YInterpolationDoublings" => ycheck.doublings,
        "YInterpolationFallback" => ycheck.fallback,
        "YInterpolationSelfCheckError" => ycheck.self_check_error,
        "YInterpolationDeferred" => !y_attempted,
    )
    return res
end

const GENERIC_LEVIN_LOCAL_MIN_LEVEL = 3
const GENERIC_LEVIN_LOCAL_BUDGET_FRACTION = 0.1
const GENERIC_LEVIN_TOL_MULTIPLIER = 3.0

# Generic-orbit mode flux with adaptive Levin quadrature in the radial phase (bisection of qr segments) and
# Clenshaw-Curtis quadrature in the polar phase; stops when the energy flux converges or all leaves are low-flux.
function generic_mode_flux_from_master_cached_adaptive_levin!(cache::GenericM2FluxCache, KG_master::Dict, s::Int, l::Int, m::Int, n::Int, k::Int;
        sample_tol::Float64 = DEFAULT_ADAPTIVE_LEVIN_TOL0,
        tol::Float64 = 1e-8,
        max_flux::Float64 = 1.0,
        mode_abs_floor::Float64 = 1e-16,
        threaded_sampling::Bool = false,
        confirm_low_flux::Bool = false,
        local_r_intervals::Int = DEFAULT_ADAPTIVE_LEVIN_LOCAL_N,
        local_theta_intervals::Int = DEFAULT_ADAPTIVE_LEVIN_LOCAL_N,
        min_depth::Int = DEFAULT_ADAPTIVE_LEVIN_MIN_DEPTH,
        max_depth::Int = 8,
        depth_tol_max::Float64 = DEFAULT_ADAPTIVE_LEVIN_TOL_MAX,
        arena = nothing)
    _check_mode_geometry(cache, KG_master)
    sample_tol = min(sample_tol, GENERIC_LEVIN_TOL_MULTIPLIER * sqrt(tol))
    if !(s == -2 || s == 2)
        error("Spin weight s must be either 2 or -2.")
    end
    local_r_intervals >= 1 || throw(ArgumentError("local_r_intervals must be positive"))
    local_theta_intervals >= 1 || throw(ArgumentError("local_theta_intervals must be positive"))
    max_depth >= 0 || throw(ArgumentError("max_depth must be nonnegative"))

    Frequencies = KG_master["Frequencies"]
    Γ = Frequencies["ϒt"]
    ϒr = Frequencies["ϒr"]
    ϒθ = Frequencies["ϒθ"]
    ϒφ = Frequencies["ϒϕ"]
    a = KG_master["a"]
    ω = (m * ϒφ + n * ϒr + k * ϒθ) / Γ
    if _skip_radiative_mode(s, a, m, ω)
        res = _zero_radiative_mode(ω, KG_master; reason = s == -2 ? "infinity_static_frequency" : "horizon_static_frequency")
        res["N_sample_requested"] = local_r_intervals + 1
        effective_local_theta_intervals = _generic_adaptive_effective_theta_intervals(local_theta_intervals, k, l)
        res["K_sample_requested"] = effective_local_theta_intervals + 1
        res["N_sample"] = local_r_intervals + 1
        res["K_sample"] = effective_local_theta_intervals + 1
        res["Quadrature"] = "adaptive_levin_radial_theta_cc"
        return res
    end

    nr = local_r_intervals + 1
    effective_local_theta_intervals = _generic_adaptive_effective_theta_intervals(local_theta_intervals, k, l)
    nt = effective_local_theta_intervals + 1
    SH = _binary64_harmonic(s, l, m, a * ω; method = "jacobi")
    Ysol = _generic_isem_y_solution(s, l, m, a, ω; lambda = SH.lambda, check_radii = () -> _orbit_check_radii(KG_master), arena)
    root_key = GenericAdaptiveLevin2DKey(0, 0, 0, 0)
    sh_cache = Dict{NTuple{3, Int}, Any}()
    two_wave = _y_two_wave(Ysol, s, l, m, a, ω; r_low = _orbit_periapsis(KG_master))
    root = _generic_adaptive_segment_amplitude!(cache, KG_master, Ysol, SH, s, a, ω, m, n, k, root_key, nr, nt; threaded_sampling = threaded_sampling, sh_cache = sh_cache, two_wave = two_wave)
    segment_evaluations = 1
    # As in the eccentric route: a low-flux verdict needs two consecutive radial levels below the floor,
    # the later at least min_depth, since the root segment can miss a narrow radial burst.
    leaves = GenericAdaptiveLevin2DLeaf[GenericAdaptiveLevin2DLeaf(root_key, root, true)]
    previous_total = root
    split_count = 0
    stop_reason = "max_depth"
    last_relerr = Inf
    while true
        new_leaves = GenericAdaptiveLevin2DLeaf[]
        changed = false
        for leaf in leaves
            if !leaf.active || leaf.key.level_r >= max_depth
                push!(new_leaves, leaf)
                continue
            end
            child_amp = zero(ComplexF64)
            children = GenericAdaptiveLevin2DLeaf[]
            leaf_energy = abs(_generic_adaptive_energy_from_amp(leaf.amp, s, a, m, ω))
            for child in _generic_adaptive_radial_children(leaf.key)
                amp = _generic_adaptive_segment_amplitude!(cache, KG_master, Ysol, SH, s, a, ω, m, n, k, child, nr, nt; threaded_sampling = threaded_sampling, sh_cache = sh_cache, two_wave = two_wave)
                segment_evaluations += 1
                child_amp += amp
                child_energy = abs(_generic_adaptive_energy_from_amp(amp, s, a, m, ω))
                low_flux = mode_abs_floor > 0.0 && child.level_r >= min_depth &&
                    child_energy < mode_abs_floor && leaf_energy < mode_abs_floor
                push!(children, GenericAdaptiveLevin2DLeaf(child, amp, !low_flux))
            end
            child_level = leaf.key.level_r + 1
            local_ok = child_level >= max(min_depth, GENERIC_LEVIN_LOCAL_MIN_LEVEL) &&
                abs(child_amp - leaf.amp) <= GENERIC_LEVIN_LOCAL_BUDGET_FRACTION * sample_tol *
                    abs(previous_total) * 2.0^(-child_level)
            for child in children
                push!(new_leaves, local_ok ? GenericAdaptiveLevin2DLeaf(child.key, child.amp, false) : child)
            end
            changed = true
            split_count += 1
        end

        current_total = sum(leaf.amp for leaf in new_leaves; init = 0.0 + 0.0im)
        current_energy = abs(_generic_adaptive_energy_from_amp(current_total, s, a, m, ω))
        previous_energy = abs(_generic_adaptive_energy_from_amp(previous_total, s, a, m, ω))
        leaves = new_leaves
        level = maximum((leaf.key.level_r for leaf in leaves); init = 0)
        if mode_abs_floor > 0.0 && level >= min_depth &&
                current_energy < mode_abs_floor && previous_energy < mode_abs_floor
            stop_reason = "low_flux"
            break
        elseif !changed
            stop_reason = "inactive_or_max_depth"
            break
        else
            scale = max(min(current_energy, previous_energy), mode_abs_floor, eps(Float64))
            last_relerr = abs(current_energy - previous_energy) / scale
            current_depth = maximum((leaf.key.level_r for leaf in leaves); init = 0)
            current_tol = _adaptive_levin_depth_tol(current_depth, sample_tol, min_depth, max_depth, depth_tol_max)
            if current_depth >= min_depth && last_relerr < current_tol
                stop_reason = "global_converged"
                break
            end
        end
        if count(leaf -> leaf.active, leaves) == 0
            stop_reason = "all_low_flux"
            break
        end
        previous_total = current_total
    end

    amp = sum(leaf.amp for leaf in leaves; init = 0.0 + 0.0im)
    max_leaf_depth = maximum((leaf.key.level_r for leaf in leaves); init = 0)
    carter_factor = _carter_factor(KG_master, m, ω)
    res = _generic_adaptive_levin_result(amp, KG_master, Ysol, SH, s, a, m, ω, ϒθ, k, carter_factor)
    res["N_sample_requested"] = nr
    res["K_sample_requested"] = nt
    res["N_sample"] = local_r_intervals * 2^max_leaf_depth + 1
    res["K_sample"] = nt
    res["Quadrature"] = "adaptive_levin_radial_theta_cc"
    res["AdaptiveLevin"] = true
    res["AdaptiveLevinLocalRIntervals"] = local_r_intervals
    res["AdaptiveLevinLocalThetaIntervals"] = effective_local_theta_intervals
    res["AdaptiveLevinRequestedLocalThetaIntervals"] = local_theta_intervals
    res["AdaptiveLevinTol0"] = sample_tol
    res["AdaptiveLevinMinDepth"] = min_depth
    res["AdaptiveLevinAlpha"] = _adaptive_levin_depth_alpha(sample_tol, min_depth, max_depth, depth_tol_max)
    res["AdaptiveLevinAlphaMode"] = "derived"
    res["AdaptiveLevinTolMax"] = depth_tol_max
    res["AdaptiveLevinMaxDepth"] = max_depth
    res["AdaptiveLevinMaxLeafDepth"] = max_leaf_depth
    res["AdaptiveLevinEffectiveRIntervals"] = local_r_intervals * 2^max_leaf_depth
    res["AdaptiveLevinEffectiveThetaIntervals"] = effective_local_theta_intervals
    res["AdaptiveLevinAcceptedSegments"] = length(leaves)
    res["AdaptiveLevinSegmentEvaluations"] = segment_evaluations
    res["AdaptiveLevinSplitCount"] = split_count
    res["AdaptiveLevinRelErr"] = last_relerr
    res["AdaptiveLevinStopReason"] = stop_reason
    res["AdaptiveLevinUnconverged"] = stop_reason == "inactive_or_max_depth" &&
        any(leaf -> leaf.active && leaf.key.level_r >= max_depth, leaves)
    return res
end

function _generic_adaptive_levin_result(amp::ComplexF64, KG_master::Dict, Ysol, SH, s::Int, a, m::Int, ω, ϒθ, k::Int, carter_factor::Float64)
    if s == -2
        return Dict(
            "Amplitude" => amp,
            "omega" => ω,
            "EnergyFlux" => abs2(amp) / (4.0pi * ω^2),
            "AngularMomentumFlux" => m * abs2(amp) / (4.0pi * ω^3),
            "CarterConstantFlux" => abs2(amp) * (carter_factor + k * ϒθ) / (2.0pi * ω^3),
            "Trajectory" => KG_master,
            "YSolution" => Ysol,
            "SWSH" => SH,
        )
    elseif s == 2
        hf = horizon_factor(ω, a, m)
        return Dict(
            "Amplitude" => amp,
            "omega" => ω,
            "EnergyFlux" => hf * abs2(amp),
            "AngularMomentumFlux" => hf * m * abs2(amp) / ω,
            "CarterConstantFlux" => 2 * hf * abs2(amp) * (carter_factor + k * ϒθ) / ω,
            "Trajectory" => KG_master,
            "YSolution" => Ysol,
            "SWSH" => SH,
        )
    else
        error("Spin weight s must be either 2 or -2.")
    end
end

function convolution_integral_generic_levin_isem(KG_master::Dict, s, l, m, n, k, N_sample::Int64, K_sample::Int64; Nmax::Int = DEFAULT_LEVIN_NMAX, Kmax::Int = DEFAULT_LEVIN_KMAX, tol = 1e-8, sample_tol::Float64 = 1e-3, max_flux = 1.0, mode_abs_floor::Float64 = 1e-16, threaded_sampling::Bool = false, cache = nothing, adaptive_local_r_intervals::Int = DEFAULT_ADAPTIVE_LEVIN_LOCAL_N, adaptive_local_theta_intervals::Int = DEFAULT_ADAPTIVE_LEVIN_LOCAL_N, adaptive_min_depth::Int = DEFAULT_ADAPTIVE_LEVIN_MIN_DEPTH, adaptive_max_depth::Int = 8, adaptive_tol_max::Float64 = DEFAULT_ADAPTIVE_LEVIN_TOL_MAX)
    _check_mode_geometry(cache, KG_master)
    levin_cache = cache isa GenericM2FluxCache ? cache : GenericFluxCache()
    return generic_mode_flux_from_master_cached_adaptive_levin!(
        levin_cache, KG_master, s, l, m, n, k; sample_tol = sample_tol, tol = tol, max_flux = max_flux,
        mode_abs_floor = mode_abs_floor, threaded_sampling = threaded_sampling,
        local_r_intervals = adaptive_local_r_intervals, local_theta_intervals = adaptive_local_theta_intervals,
        min_depth = adaptive_min_depth, max_depth = adaptive_max_depth, depth_tol_max = adaptive_tol_max,
    )
end

function generic_mode_flux_from_master(KG_master::Dict, s::Int, l::Int, m::Int, n::Int, k::Int; N0::Int = 64, K0::Int = 16, Nmax::Int = 2^14, Kmax::Int = 2^12, sample_tol::Float64 = 1e-3, tol::Float64 = 1e-8, max_flux::Float64 = 1.0, mode_abs_floor::Float64 = 1e-16, threaded_sampling::Bool = false, cache=nothing, geometry_owner=nothing)
    # A call without a submission gets a fresh mode cache owned by this call (released with it).
    cache = cache === nothing ? GenericM2FluxCache() : _submission_public_cache(cache, geometry_owner, :generic)
    return generic_mode_flux_from_master_cached!(cache, KG_master, s, l, m, n, k;
        N0=N0, K0=K0, Nmax=Nmax, Kmax=Kmax, sample_tol=sample_tol, tol=tol,
        max_flux=max_flux, mode_abs_floor=mode_abs_floor,
        threaded_sampling=threaded_sampling)
end

# Trapezoidal rules on [0, pi] (1D) and [0, pi]^2 (2D) with uniform grids.
function trapezoidal_1d_integral(f::Vector{<:Number})
    M = length(f)
    M < 2 && return 0.0
    Δq = π / (M - 1)
    weight = ones(Float64, M)
    weight[1] = weight[end] = 0.5
    return sum(f .* weight) * Δq
end

function cheb_nodes_and_D(n::Int)
    # Chebyshev extremal nodes on reference interval [-1, 1]
    x_ref = [cos(π * k / (n - 1)) for k in 0:n-1]
    
    # Construct Chebyshev differentiation matrix
    D_ref = zeros(Float64, n, n)
    for i in 1:n, j in 1:n
        if i != j
            # Weight factors (2 for endpoints, 1 otherwise)
            c_i = (i == 1 || i == n) ? 2.0 : 1.0
            c_j = (j == 1 || j == n) ? 2.0 : 1.0
            # Off-diagonal elements (standard Chebyshev differentiation formula)
            D_ref[i,j] = (-1)^(i+j) * c_i / (c_j * (x_ref[i] - x_ref[j]))
        end
    end
    # Diagonal elements enforce row sum = 0 (property of differentiation matrices)
    for i in 1:n
        D_ref[i,i] = -sum(D_ref[i,:])
    end
    return x_ref, D_ref
end

function levin_1d_integral(f_vals::Vector{<:Number}, gprime_vals::Vector{<:Number}, g0::Number, gπ::Number)
    k = length(f_vals)
    @assert length(gprime_vals) == k "gprime length must match f ($(length(gprime_vals)) ≠ $k)"
    
    # Fixed integration interval [0, π]
    a, b = 0.0, π
    scale = 2.0 / (b - a)  # Scaling factor for differentiation matrix
    
    # Generate Chebyshev nodes (reference [-1,1] and physical [0,π]) and differentiation matrix
    x_ref, D_ref = cheb_nodes_and_D(k)
    x_phys = (b - a) * (x_ref .+ 1.0) ./ 2.0 .+ a  # Map [-1,1] → [0,π]
    D = scale * D_ref  # Physical-space differentiation matrix
    
    # Prepare complex-valued inputs for numerical stability
    rhs = convert(Vector{ComplexF64}, f_vals)
    gprime_hat = convert(Vector{ComplexF64}, gprime_vals)
    
    # Construct system matrix: A = D + i·diag(g') (core of Levin method)
    A = D .+ 1im .* Diagonal(gprime_hat)
    
    # Solve linear system using pivoted QR decomposition (numerically robust)
    F = qr(A, Val(true))  # Pivoted QR factorization
    R = F.R               # Upper triangular factor
    piv = F.p             # Pivot indices
    diagR = abs.(diag(R)) # Magnitudes of diagonal elements (singularity measure)
    Anorm = maximum(diagR)# Estimate of matrix norm
    tol_sing = Anorm * 1e-12  # Singularity tolerance
    
    # Compute solution p(x) at Chebyshev nodes
    pvals = zeros(ComplexF64, k)
    if !all(diagR .< tol_sing)
        l = count(≥(tol_sing), diagR)  # Number of significant singular values
        y = F.Q[:, 1:l]' * rhs          # Project RHS onto significant subspace
        ytop = R[1:l, 1:l] \ y          # Solve reduced system
        colp = zeros(ComplexF64, k)
        colp[piv[1:l]] = ytop           # Map solution back to original indices
        pvals .= colp
    end

    # Identify boundary indices using physical coordinates (most reliable method)
    idx_x0 = findmin(x_phys)[2]  # Index of x=0 in physical nodes
    idx_xπ = findmax(x_phys)[2]  # Index of x=π in physical nodes

    # Core integral result from Levin's method: p(b)e^{ig(b)} - p(a)e^{ig(a)}
    term_b = pvals[idx_xπ] * exp(1im * gπ)
    term_a = pvals[idx_x0] * exp(1im * g0)
    return term_b - term_a
end

function _diff_matrix_arbitrary_nodes(x::AbstractVector{<:Real})
    n = length(x)
    D = zeros(Float64, n, n)
    w = ones(Float64, n)
    @inbounds for j in 1:n
        prod = 1.0
        xj = x[j]
        for k in 1:n
            k == j && continue
            prod *= xj - x[k]
        end
        w[j] = 1.0 / prod
    end
    @inbounds for i in 1:n
        xi = x[i]
        rowsum = 0.0
        for j in 1:n
            i == j && continue
            Dij = w[j] / (w[i] * (xi - x[j]))
            D[i, j] = Dij
            rowsum += Dij
        end
        D[i, i] = -rowsum
    end
    return D
end

# Piecewise (local) Levin quadrature: the Chebyshev nodes on [0, π] are sorted ascending and split into short
# overlapping segments, each with its own differentiation matrix; factors cache the QR solve per phase.
# The first `rank` columns of the Q of a QR factorization: the same values as F.Q[:, 1:rank], whose generic AbstractQ
# indexing took 50 of the 60 us of a 16-node Levin phase factorization. Matrix(F.Q) applies the reflectors with
# zunmqr, which for at most UNM2R_MAX reflectors runs its unblocked zunm2r but first allocates a 75 kB blocked
# workspace (half of the remaining time, in allocation and GC); zunm2r is called directly there (bitwise the same Q
# in 500 random 2 - 32 node checks).
const UNM2R_MAX = 32

function _q_matrix(F::LinearAlgebra.QRPivoted{ComplexF64, Matrix{ComplexF64}})
    A = F.factors
    τ = F.τ
    n = size(A, 1)
    (n == size(A, 2) && n <= UNM2R_MAX) || return Matrix(F.Q)
    C = Matrix{ComplexF64}(I, n, n)
    work = Vector{ComplexF64}(undef, n)
    info = Ref{LinearAlgebra.BlasInt}(0)
    ccall((LinearAlgebra.BLAS.@blasfunc(zunm2r_), LinearAlgebra.libblastrampoline), Cvoid,
        (Ref{UInt8}, Ref{UInt8}, Ref{LinearAlgebra.BlasInt}, Ref{LinearAlgebra.BlasInt}, Ref{LinearAlgebra.BlasInt},
            Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt}, Ptr{ComplexF64}, Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt},
            Ptr{ComplexF64}, Ref{LinearAlgebra.BlasInt}, Clong, Clong),
        'L', 'N', n, n, length(τ), A, stride(A, 2), τ, C, stride(C, 2), work, info, 1, 1)
    info[] == 0 || throw(LinearAlgebra.LAPACKException(info[]))
    return C
end
_q_matrix(F) = Matrix(F.Q)

_q_columns(F, rank::Int) = _q_matrix(F)[:, 1:rank]

struct Levin1DLocalSegmentPlan
    idx::UnitRange{Int}
    D::Matrix{Float64}
end

struct Levin1DLocalPlan
    perm::Vector{Int}
    x::Vector{Float64}
    segments::Vector{Levin1DLocalSegmentPlan}
end

struct Levin1DLocalSegmentFactor
    idx::UnitRange{Int}
    qadj::Matrix{ComplexF64}
    r::Matrix{ComplexF64}
    piv::Vector{Int}
    rank::Int
    n::Int
    exp_left::ComplexF64
    exp_right::ComplexF64
end

struct Levin1DLocalPhaseFactor
    perm::Vector{Int}
    segments::Vector{Levin1DLocalSegmentFactor}
end

const DEFAULT_LEVIN_LOCAL_ORDER = 8
const DEFAULT_LEVIN_NMAX = 2^12
const DEFAULT_LEVIN_KMAX = 2^9
const DEFAULT_ADAPTIVE_LEVIN_LOCAL_N = 16
const DEFAULT_ADAPTIVE_LEVIN_TOL0 = 1e-6
const DEFAULT_ADAPTIVE_LEVIN_MIN_DEPTH = 2
const DEFAULT_ADAPTIVE_LEVIN_TOL_MAX = 1e-2

# Nodes (Chebyshev points of [0, pi], sorted), their permutation and the segments of local_order points with their
# differentiation matrices: O(n^2), built where it is used.
function _levin_1d_local_plan(n::Int, local_order::Int)
    p = min(max(local_order, 4), n)
    x_ref = [cos(π * k / (n - 1)) for k in 0:n-1]
    x_phys = π .* (x_ref .+ 1.0) ./ 2.0
    perm = sortperm(x_phys)
    x = Float64.(x_phys[perm])
    segments = Levin1DLocalSegmentPlan[]
    start = 1
    while start < n
        stop = min(start + p - 1, n)
        if 0 < n - stop < 3
            stop = n
        end
        idx = start:stop
        push!(segments, Levin1DLocalSegmentPlan(idx, _diff_matrix_arbitrary_nodes(collect(x[idx]))))
        stop == n && break
        start = stop
    end
    return Levin1DLocalPlan(perm, x, segments)
end

function _levin_1d_local_segment(f_vals::Vector{<:Number}, gprime_vals::Vector{<:Number}, g_left::Number, g_right::Number, x::Vector{Float64}, D::Matrix{Float64} = _diff_matrix_arbitrary_nodes(x))
    n = length(f_vals)
    n <= 1 && return zero(ComplexF64)
    A = D .+ 1im .* Diagonal(convert(Vector{ComplexF64}, gprime_vals))
    rhs = convert(Vector{ComplexF64}, f_vals)
    F = qr(A, Val(true))
    R = F.R
    piv = F.p
    diagR = abs.(diag(R))
    Anorm = maximum(diagR)
    tol_sing = Anorm * 1e-12
    pvals = zeros(ComplexF64, n)
    if !all(diagR .< tol_sing)
        rank = count(≥(tol_sing), diagR)
        y = _q_columns(F, rank)' * rhs
        sol = R[1:rank, 1:rank] \ y
        pvals[piv[1:rank]] .= sol
    end
    return pvals[end] * exp(1im * g_right) - pvals[1] * exp(1im * g_left)
end

function _cheby_phase_nodes_pi(n::Int)
    n <= 1 && return zeros(Float64, n)
    return [π * (cos(π * k / (n - 1)) + 1.0) / 2.0 for k in 0:n-1]
end

@inline function _radial_phase_nodes(KG_samp::Dict)
    return haskey(KG_samp, "qr") ? KG_samp["qr"] : _cheby_phase_nodes_pi(length(KG_samp["Δtr"]))
end

function _radial_phase_vector(KG_samp::Dict, omega, m, n)
    qr = _radial_phase_nodes(KG_samp)
    return omega .* KG_samp["Δtr"] .- m .* KG_samp["Δφr"] .+ n .* qr
end

function _radial_phase_derivative_vector(KG_samp::Dict, omega, m, n)
    return omega .* KG_samp["dtr"] .- m .* KG_samp["dφr"] .+ n
end

function _cached_eccentric_radial_phase!(cache::EccentricFluxCache, KG_samp::Dict, m::Int, n::Int, omega)
    key = (KG_samp["N_sample"]::Int, m, n, _omega_key(omega))
    return get!(cache.phase_vectors, key) do
        (rphase = _radial_phase_vector(KG_samp, omega, m, n),
         drphase = _radial_phase_derivative_vector(KG_samp, omega, m, n))
    end
end

function _eccentric_radial_phase(KG_samp::Dict, cache, m::Int, n::Int, omega)
    return cache isa EccentricFluxCache ? _cached_eccentric_radial_phase!(cache, KG_samp, m, n, omega) :
        (rphase = _radial_phase_vector(KG_samp, omega, m, n),
         drphase = _radial_phase_derivative_vector(KG_samp, omega, m, n))
end

function _polar_phase_vector(KG_samp::Dict, omega, m, k)
    qθ = _cheby_phase_nodes_pi(length(KG_samp["Δtθ"]))
    return omega .* KG_samp["Δtθ"] .- m .* KG_samp["Δφθ"] .+ k .* qθ
end

function levin_1d_integral_local_phase(f_vals::Vector{<:Number}, gprime_vals::Vector{<:Number}, g_vals::Vector{<:Number}; local_order::Int = DEFAULT_LEVIN_LOCAL_ORDER)
    n = length(f_vals)
    @assert length(gprime_vals) == n "gprime length must match f ($(length(gprime_vals)) ≠ $n)"
    @assert length(g_vals) == n "phase length must match f ($(length(g_vals)) ≠ $n)"
    # g_vals follow the Chebyshev node order, which starts at q = π.
    n <= 2 && return levin_1d_integral(f_vals, gprime_vals, g_vals[end], g_vals[1])
    plan = _levin_1d_local_plan(n, local_order)
    x = plan.x
    f = collect(f_vals[plan.perm])
    gp = collect(gprime_vals[plan.perm])
    g = ComplexF64.(g_vals[plan.perm])
    total = zero(ComplexF64)
    for segment in plan.segments
        idx = segment.idx
        total += _levin_1d_local_segment(collect(f[idx]), collect(gp[idx]), g[first(idx)], g[last(idx)], collect(x[idx]), segment.D)
    end
    return total
end

function _levin_1d_local_phase_factor(gprime_vals::Vector{<:Number}, g_vals::Vector{<:Number}; local_order::Int = DEFAULT_LEVIN_LOCAL_ORDER)
    n = length(gprime_vals)
    @assert length(g_vals) == n "phase length must match gprime"
    plan = _levin_1d_local_plan(n, local_order)
    gp = Vector{ComplexF64}(undef, n)
    g = Vector{ComplexF64}(undef, n)
    @inbounds for i in 1:n
        src = plan.perm[i]
        gp[i] = gprime_vals[src]
        g[i] = g_vals[src]
    end
    factors = Levin1DLocalSegmentFactor[]
    sizehint!(factors, length(plan.segments))
    for segment in plan.segments
        idx = segment.idx
        A = segment.D .+ 1im .* Diagonal(@view gp[idx])
        F = qr(A, Val(true))
        piv = F.p
        diagR = abs.(diag(F.factors))
        Anorm = maximum(diagR)
        tol_sing = Anorm * 1e-12
        rank = all(diagR .< tol_sing) ? 0 : count(≥(tol_sing), diagR)
        qadj = rank == 0 ? zeros(ComplexF64, 0, length(idx)) : Matrix(_q_columns(F, rank)')
        r = rank == 0 ? zeros(ComplexF64, 0, 0) : triu!(F.factors[1:rank, 1:rank])
        push!(factors, Levin1DLocalSegmentFactor(idx, qadj, r, collect(piv), rank, length(idx), exp(1im * g[first(idx)]), exp(1im * g[last(idx)])))
    end
    return Levin1DLocalPhaseFactor(plan.perm, factors)
end

function _levin_1d_local_phase_factor_from_values(g_vals::Vector{<:Number}; local_order::Int = DEFAULT_LEVIN_LOCAL_ORDER)
    n = length(g_vals)
    plan = _levin_1d_local_plan(n, local_order)
    g = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        g[i] = real(g_vals[plan.perm[i]])
    end
    factors = Levin1DLocalSegmentFactor[]
    sizehint!(factors, length(plan.segments))
    for segment in plan.segments
        idx = segment.idx
        gp = segment.D * collect(@view g[idx])
        A = segment.D .+ 1im .* Diagonal(ComplexF64.(gp))
        F = qr(A, Val(true))
        # R from the factors directly (F.R took a third of this factorization); the same values
        piv = F.p
        diagR = abs.(diag(F.factors))
        Anorm = maximum(diagR)
        tol_sing = Anorm * 1e-12
        rank = all(diagR .< tol_sing) ? 0 : count(≥(tol_sing), diagR)
        qadj = rank == 0 ? zeros(ComplexF64, 0, length(idx)) : Matrix(_q_columns(F, rank)')
        r = rank == 0 ? zeros(ComplexF64, 0, 0) : triu!(F.factors[1:rank, 1:rank])
        push!(factors, Levin1DLocalSegmentFactor(idx, qadj, r, collect(piv), rank, length(idx), exp(1im * g[first(idx)]), exp(1im * g[last(idx)])))
    end
    return Levin1DLocalPhaseFactor(plan.perm, factors)
end

function _levin_1d_columns_factored(F::AbstractMatrix{<:Number}, factor::Levin1DLocalPhaseFactor)
    nr, nc = size(F)
    Fp = F[factor.perm, :]
    total = zeros(ComplexF64, nc)
    for segment in factor.segments
        segment.rank == 0 && continue
        Y = segment.qadj * @view Fp[segment.idx, :]
        Sol = UpperTriangular(segment.r) \ Y
        @inbounds for row in 1:segment.rank
            pidx = segment.piv[row]
            if pidx == 1
                @views total .-= Sol[row, :] .* segment.exp_left
            elseif pidx == segment.n
                @views total .+= Sol[row, :] .* segment.exp_right
            end
        end
    end
    return total
end

function _levin_1d_integral_local_phase_factored(f_vals::Vector{<:Number}, factor::Levin1DLocalPhaseFactor)
    n = length(factor.perm)
    f = Vector{ComplexF64}(undef, n)
    @inbounds for i in 1:n
        f[i] = f_vals[factor.perm[i]]
    end
    total = zero(ComplexF64)
    for segment in factor.segments
        segment.rank == 0 && continue
        y = segment.qadj * @view f[segment.idx]
        sol = segment.r \ y
        @inbounds for row in 1:segment.rank
            pidx = segment.piv[row]
            if pidx == 1
                total -= sol[row] * segment.exp_left
            elseif pidx == segment.n
                total += sol[row] * segment.exp_right
            end
        end
    end
    return total
end

"""
    convolution_integral_circular_equatorial_isem(a, p, s, l, m; x = 1.0, trajectory = nothing)

Closed-form flux of the (s, l, m) mode of a circular equatorial orbit (x = ±1) using the ISEM radial solution.
Returns a `Dict` with "Amplitude", "omega", "EnergyFlux", "AngularMomentumFlux", "CarterConstantFlux" (always 0),
"Trajectory", "YSolution" and "SWSH"; a mode whose frequency is static at the relevant boundary is returned as a
zero-flux `Dict` with "SkippedMode" => true. `trajectory` supplies a precomputed `kerr_geo_orbit` result for the
same (a, p, 0, x) and is checked against those parameters.
"""
function convolution_integral_circular_equatorial_isem(a, p, s, l, m; x=1.0, trajectory=nothing)
    KG = _submission_public_trajectory(a, p, 0.0, x, trajectory)
    E = KG["Energy"]
    Lz = KG["AngularMomentum"]
    Γ = KG["Frequencies"]["ϒt"]
    ϒφ = KG["Frequencies"]["ϒϕ"]
    ω = m * ϒφ / Γ
    if _skip_radiative_mode(s, a, m, ω)
        return _zero_radiative_mode(ω, KG; reason = s == -2 ? "infinity_static_frequency" : "horizon_static_frequency")
    end

    r = p
    θ = π / 2
    r2 = r^2
    Δ = r2 - 2r + a^2
    rp = 1.0 + sqrt(1.0 - a^2)
    rm = 1.0 - sqrt(1.0 - a^2)

    c = a * ω
    SH = _binary64_harmonic(s, l, m, c)
    Y_soln = _isem_y_solution(s, l, m, a, ω; lambda = SH.lambda)
    Y, Yp, X, _ = Y_soln.Y_solution(r)
    A = Y_soln.mode.lambda
    S0, S1 = value_and_theta_derivative(SH, θ, 0.0)
    S2 = s == -2 ? (m^2 + c^2 + 2 - 2c*m - A) * S0 : (m^2 + c^2 - 2 - 2c*m - A) * S0

    ρ = -1.0 / r
    ρbar = -1.0 / r
    sinθ = sin(θ)

    if s == -2
        L1 = -m + c
        L2 = -m + c
        L2p = -2.0
        L2S = S1 + L2 * S0
        L1Sp = S2 + L1 * S1
        L1L2S = L1Sp + L2p * S0 + L2 * S1 + L1 * L2 * S0
        L1pL2pS = -r * L1L2S + 3im * a * L1 * S0 + 2im * a * S1 - 1im * a * L2 * S0
        rs = rstar_from_r(a, r)
        log_term = log((r - rp)/(r - rm))
        phase = exp(im*ω*rs - im*a*m*log_term/(2*sqrt(1 - a^2)))

        Wnn = ρbar * L1pL2pS * r2 * Y * phase / 2.0
        term_A = L2S + im*a*sinθ*(ρ - ρbar)*S0
        term_B = 2Y + r*Yp
        term_C = L2S*(ρ + ρbar)*r*Y
        Wnmbar = (-r * ρbar * (term_A * term_B + term_C) / ρ) * phase
        term_D = X / (2*sqrt(r2 + a^2))
        term_E = (Y + 2r*Yp) * phase
        term_F = ρ*r*(2Y + r*Yp) * phase
        Wmbarmbar = S0 * ρbar * (term_D + term_E + term_F) / ρ
        N = (E * (r2 + a^2) - a * Lz) / Δ
        Mbar = im * sinθ * (a*E - Lz / (sinθ^2))
        J = Wnn*N^2 + Wnmbar*N*Mbar + Wmbarmbar*Mbar^2
        integral = 4im * π * ω * J / (GridSampling._isem_gsn_incidence_amplitude(Y_soln) * Γ)
        return Dict(
            "Amplitude" => integral,
            "omega" => ω,
            "EnergyFlux" => abs2(integral)/(4.0pi*ω^2),
            "AngularMomentumFlux" => m * abs2(integral) / (4.0pi * ω^3),
            "CarterConstantFlux" => 0.0,
            "Trajectory" => KG,
            "YSolution" => Y_soln,
            "SWSH" => SH
        )
    elseif s == 2
        L1 = m - c
        L2 = m - c
        L2p = -2.0
        L2S = S1 + L2 * S0
        L1Sp = S2 + L1 * S1
        L1L2S = L1Sp + L2p * S0 + L2 * S1 + L1 * L2 * S0
        L1pL2pS = -r * L1L2S + 3im * a * L1 * S0 + 2im * a * S1 - 1im * a * L2 * S0
        rs = rstar_from_r(a, r)
        log_term = log((r - rp)/(r - rm))
        phase = exp(-(im*ω*rs - im*a*m*log_term/(2*sqrt(1 - a^2))))

        Wll = 2.0 * ρbar * L1pL2pS * r2 * Y * phase
        term_A = L2S + im*a*sinθ*(ρ - ρbar)*S0
        term_B = 2.0 * Y + r*Yp
        term_C = L2S*(ρ + ρbar)*r*Y
        Wlm = 4.0 * (r * ρbar * (term_A * term_B + term_C) / ρ) * phase
        Wmm = 2.0 * S0 * ρbar * (X / sqrt(r^2 + a^2) + 2 * phase * (Y + 2 * r * Y * ρ + r * Yp * (2 + r * ρ))) / ρ
        L = (E * (r2 + a^2) - a * Lz) / Δ
        M = - im * sinθ * (a*E - Lz / (sinθ^2))
        J = Wll*L^2 + Wlm*L*M + Wmm*M^2
        κ, η, factor = GridSampling._plus2_source_factors(a, m, ω, A, rp)
        ϵ0 = sqrt(1 - a^2) / (4 * rp)
        energy_factor = ω / (κ * (2 * rp)^3 * (κ^2 + 4 * ϵ0^2) * 64pi)
        integral = - im * π * factor * J * η / (κ * GridSampling._isem_gsn_incidence_amplitude(Y_soln) * Γ)
        return Dict(
            "Amplitude" => integral,
            "omega" => ω,
            "EnergyFlux" => abs2(integral) * energy_factor,
            "AngularMomentumFlux" => abs2(integral) * energy_factor * m / ω,
            "CarterConstantFlux" => 0.0,
            "Trajectory" => KG,
            "YSolution" => Y_soln,
            "SWSH" => SH
        )
    else
        error("Spin weight s must be either 2 or -2.")
    end
end

# Standalone entry point that builds the dense eccentric master itself; the mode-summation path calls the
# `KG_sample::Dict` method directly.
function convolution_integral_eccentric_trapezoidal_isem(a, p, e, s, l, m, n, N_sample; x=1.0, Nmax::Int = 2^14, cache=nothing, trajectory=nothing, geometry_owner=nothing, kwargs...)
    route = _submission_public_route(a, p, e, x, cache, trajectory, geometry_owner)
    KG_sample = route.master
    KG_sample === nothing && (KG_sample = kerr_geo_eccentric_sample_dense(route.KG, Nmax))
    return convolution_integral_eccentric_trapezoidal_isem(KG_sample, s, l, m, n, N_sample; Nmax = Nmax, cache=route.cache, kwargs...)
end

function _eccentric_flux_from_sample(KG_samp::Dict, Ysamp::Dict, SH, s, a, ω, m, n)
    if s == 2
        S0, S1 = value_and_theta_derivative(SH, π/2, 0.0)
        S2 = (m^2 + (a * ω)^2 - 2 - 2 * a * ω * m - SH.lambda) * S0
        integral = GridSampling._eccentric_integral_sample_p2_fast(
            KG_samp, Ysamp, (S0, S1, S2), n)
        hf = horizon_factor(ω, a, m)
        return Dict(
            "Amplitude" => integral,
            "omega" => ω,
            "EnergyFlux" => hf * abs2(integral),
            "AngularMomentumFlux" => hf * m * abs2(integral) / ω,
            "CarterConstantFlux" => 0.0,
            "Trajectory" => KG_samp,
            "YSolution" => Ysamp,
            "SWSH" => SH
        )
    elseif s == -2
        S0, S1 = value_and_theta_derivative(SH, π/2, 0.0)
        S2 = (m^2 + (a * ω)^2 + 2 - 2 * a * ω * m - SH.lambda) * S0
        integral = GridSampling._eccentric_integral_sample_m2_fast(
            KG_samp, Ysamp, (S0, S1, S2), n)
        return Dict(
            "Amplitude" => integral,
            "omega" => ω,
            "EnergyFlux" => abs2(integral) / (4.0pi * ω^2),
            "AngularMomentumFlux" => m * abs2(integral) / (4.0pi * ω^3),
            "CarterConstantFlux" => 0.0,
            "Trajectory" => KG_samp,
            "YSolution" => Ysamp,
            "SWSH" => SH
        )
    else
        error("Spin weight s must be either 2 or -2.")
    end
end

@inline function _omega_key(ω)
    return reinterpret(UInt64, Float64(ω))
end

function _internal_radial_phase(KG_samp::Dict, s::Int, a, ω, m)
    r = KG_samp["r"]
    rs = KG_samp["rs"]
    κ = sqrt(1.0 - a^2)
    rp = 1.0 + κ
    rm = 1.0 - κ
    log_term = log.((r .- rp) ./ (r .- rm))
    ψ = ω .* rs .- a .* m .* log_term ./ (2.0κ)
    return (phase_values = ψ, phase_factor = exp.(1im .* ψ))
end

struct AdaptiveEccentricLevinLeaf
    level::Int
    bin::Int
    amp::ComplexF64
    active::Bool
    tail::Float64
end

# Resolution of a segment's samples on its Chebyshev-Lobatto nodes x_k = cos(pi k / (n - 1)): the last two
# Chebyshev coefficients over the largest one. Small when the n nodes resolve the function on the segment;
# Inf (unresolved) for fewer than 4 nodes or non-finite samples.
# cospi(j k / N) for the segment sizes n = N + 1 <= CHEB_TAIL_TABLE_MAX (the cospi calls were most of _cheb_tail)
const CHEB_TAIL_TABLE_MAX = 33
const CHEB_TAIL_COS = Tuple([cospi(j * k / (n - 1)) for j in 0:n-1, k in 0:n-1] for n in 4:CHEB_TAIL_TABLE_MAX)

function _cheb_tail(v::AbstractVector)
    n = length(v)
    n < 4 && return Inf
    all(isfinite, v) || return Inf
    N = n - 1
    cmax = 0.0
    tail = 0.0
    table = n <= CHEB_TAIL_TABLE_MAX ? CHEB_TAIL_COS[n - 3] : nothing
    for j in 0:N
        c = zero(ComplexF64)
        if table === nothing
            for k in 0:N
                w = (k == 0 || k == N) ? 0.5 : 1.0
                c += w * v[k+1] * cospi(j * k / N)
            end
        else
            @inbounds for k in 0:N
                w = (k == 0 || k == N) ? 0.5 : 1.0
                c += w * v[k+1] * table[j+1, k+1]
            end
        end
        c = abs(c) * ((j == 0 || j == N) ? 1.0 : 2.0) / N
        cmax = max(cmax, c)
        j >= N - 1 && (tail += c)
    end
    return cmax > 0 ? tail / cmax : 0.0
end

_cheb_tail(vs::Vararg{AbstractVector}) = maximum(_cheb_tail(v) for v in vs)

@inline function _adaptive_levin_depth_alpha(tol0::Float64, min_depth::Int, max_depth::Int, tol_max::Float64)
    if !(tol0 > 0.0) || !(tol_max > tol0) || max_depth <= min_depth
        return 0.0
    end
    return log2(tol_max / tol0) / max(1, max_depth - min_depth)
end

@inline function _adaptive_levin_depth_tol(depth::Int, tol0::Float64, min_depth::Int, max_depth::Int, tol_max::Float64)
    alpha = _adaptive_levin_depth_alpha(tol0, min_depth, max_depth, tol_max)
    d = max(depth - min_depth, 0)
    return min(tol_max, max(tol0, tol0 * 2.0^(alpha * d)))
end

function _cached_adaptive_eccentric_segment_bundle!(cache, KG::Dict, local_n::Int, level::Int, bin::Int)
    if cache isa EccentricFluxCache
        return get!(cache.adaptive_levin_segments, (local_n, level, bin)) do
            build = function()
                nbin = 2^level
                qlo = π * bin / nbin
                qhi = π * (bin + 1) / nbin
                eccentric_segment_sample_bundle_cheby(KG, qlo, qhi, local_n)
            end
            owner = cache.geometry_owner
            owner === nothing && return build()
            _submission_geometry_lookup!(owner, :adaptive_segments, (local_n, level, bin), owner.master) do
                KG["Trajectory"] === owner.master["Trajectory"] &&
                    KG["Frequencies"] === owner.master["Frequencies"] ||
                    throw(ArgumentError("Adaptive segment belongs to another orbit"))
                build()
            end
        end
    end
    nbin = 2^level
    qlo = π * bin / nbin
    qhi = π * (bin + 1) / nbin
    return eccentric_segment_sample_bundle_cheby(KG, qlo, qhi, local_n)
end

function _adaptive_eccentric_factored_segment(bundle::Dict, Ysamp::Dict, SH, s::Int, a, ω, m::Int, n::Int)
    KG_samp = bundle["sample"]
    if s == -2
        S0, S1 = value_and_theta_derivative(SH, π/2, 0.0)
        S2 = (m^2 + (a * ω)^2 + 2 - 2 * a * ω * m - SH.lambda) * S0
        return integrand_eccentric_factored_segment_cheby_m2(KG_samp, bundle["geometry"], bundle["phase_basis"], Ysamp, (S0, S1, S2), m, n, a, ω)
    elseif s == 2
        S0, S1 = value_and_theta_derivative(SH, π/2, 0.0)
        S2 = (m^2 + (a * ω)^2 - 2 - 2 * a * ω * m - SH.lambda) * S0
        Jp, Jm, _, _, _, prefactor = integrand_eccentric_sample_cheby_p2(KG_samp, Ysamp, (S0, S1, S2), n)
        phase = _eccentric_radial_phase(KG_samp, nothing, m, n, ω)
        internal = _internal_radial_phase(KG_samp, s, a, ω, m)
        return (
            smooth_p = ComplexF64.(Jp ./ internal.phase_factor), smooth_m = ComplexF64.(Jm ./ internal.phase_factor),
            phase_p = ComplexF64.(phase.rphase .+ internal.phase_values),
            phase_m = ComplexF64.(.-phase.rphase .+ internal.phase_values), prefactor = ComplexF64(prefactor),
        )
    else
        error("Spin weight s must be either 2 or -2.")
    end
end

# Phase factorizations of an adaptive Levin segment. The phases depend on (s, m, n) and the segment only, so the
# l walk of one (s, m, n) builds them once (they took about two thirds of a segment's cost at e = 0.95): the walk
# sets its own dictionary on each of its mode caches (`walk_factors`, one task per walk, no lock); without it (a
# mode computed on its own) they are built per mode.
function _cached_levin_phase_factors!(build, cache, key::NTuple{7, Int})
    factors = cache isa EccentricFluxCache ? cache.walk_factors : nothing
    factors === nothing && return build()
    return _walk_factors_get!(build, factors, key)
end

# Phase factorizations shared by the modes of one l walk computed on several tasks: each key is built once, by the
# first task that needs it, outside the lock; the others wait for it (and build it themselves if that build fails).
mutable struct _FactorBuild
    done::Threads.Event
    value::Any
    failed::Bool
end
struct _SharedFactors
    lock::ReentrantLock
    dict::Dict{Any, Any}
    pending::Dict{Any, _FactorBuild}
end
_SharedFactors() = _SharedFactors(ReentrantLock(), Dict{Any, Any}(), Dict{Any, _FactorBuild}())

_walk_factors_get!(build, factors::Dict, key) = get!(build, factors, key)
function _walk_factors_get!(build, factors::_SharedFactors, key)
    while true
        found = false
        mine = nothing
        pending = nothing
        value = lock(factors.lock) do
            if haskey(factors.dict, key)
                found = true
                return factors.dict[key]
            end
            pending = get(factors.pending, key, nothing)
            pending === nothing && (mine = factors.pending[key] = _FactorBuild(Threads.Event(), nothing, false))
            return nothing
        end
        found && return value
        if mine === nothing
            wait(pending.done)
            pending.failed || return pending.value
            continue
        end
        try
            value = build()
        catch caught
            absorbable(caught) || rethrow()
            lock(factors.lock) do
                delete!(factors.pending, key)
            end
            mine.failed = true
            notify(mine.done)
            rethrow()
        end
        lock(factors.lock) do
            factors.dict[key] = value
            delete!(factors.pending, key)
        end
        mine.value = value
        notify(mine.done)
        return value
    end
end

# Y of s = -2 IN split into its two waves at large r, Y = e^{-i phi} (A_in R_in + A_out R_out) / r^2 with the
# Teukolsky series at infinity and the route's Teukolsky amplitudes (phi as in the Y definition). Y_out varies
# slowly; Y_in carries e^{-2 i omega r*}. A single Levin phase leaves that factor in the "smooth" part, and at
# e = 0.95 the adaptive refinement split the apoapsis half of the orbit down to its deepest level (about 200
# leaves per tenth of the radial phase against 1 or 2 near periapsis).
struct YTwoWave{O, F, C}
    m::Int
    a::Float64
    omega::Float64
    A_in::ComplexF64
    A_out::ComplexF64
    in_series::ISEM.RadialFunctions.TeukolskyInfinityInSeries
    out_series::O
    conversion::F
    tolerance::Float64
    chains::C
end

const TWO_WAVE_TOL = 1e-12

# The two Teukolsky infinity solutions over the whole orbit when Y is an RstarYSolution: its series (cin, cout) at
# r >= r_series, from where they reach TWO_WAVE_TOL, and inward Taylor chains of R_in and R_out started from them at r_series
# down to r_low (the periapsis). The 40-term series above stop near r = 15 at omega = 5.2, and below them the
# segments took the direct Y, whose in wave the out phase leaves unresolved: at (a, p, e) = (0.9, 3.9, 0.95),
# (l, m, n) = (11, 10, 1410) refinement went to level 8 around r = 4.5 - 15 alone. The chains agree with the series
# at r = 8 - 16 and with the near-horizon Teukolsky chain Y at r = 2 - 4 to 3e-14; the converted Y differs by 6e-11
# at r = 6 (its X -> Y conversion amplifies the rounding of X there). nothing if a chain cannot be built.
function _y_two_wave_chains(Yf, m::Int, lambda, r_low)
    Yf isa ISEM.RadialFunctions.RstarYSolution || return nothing
    (r_low isa Real && isfinite(r_low)) || return nothing
    RF = ISEM.RadialFunctions
    a, ω = Yf.a, Yf.omega
    # the first of the Y function's scan radii from its r_two on where the series reach TWO_WAVE_TOL (r_two itself only
    # meets the looser tolerance of the converted Y)
    i = findfirst(r -> r >= Yf.r_two &&
        RF._infinity_solutions(-2, a, ω, ComplexF64(r), Yf.cin, Yf.cout)[5] <= TWO_WAVE_TOL, RF.TWO_WAVE_RADII)
    i === nothing && return nothing
    r_series = Float64(RF.TWO_WAVE_RADII[i])
    # a little below the periapsis, so that its rounded sample radii stay inside
    r_low = Float64(r_low) - 1e-8 * (Float64(r_low) - (1 + sqrt(1 - a^2)))
    r_low < r_series || return (cin = Yf.cin, cout = Yf.cout, r_series = r_series, r_low = r_series,
        chain_in = nothing, chain_out = nothing)
    Rin, dRin, Rout, dRout, _ = RF._infinity_solutions(-2, a, ω, ComplexF64(r_series), Yf.cin, Yf.cout)
    NHT = RF.NearHorizonTeukolsky
    # high l and omega need many patches (640 at (l, m, n) = (80, 80, 5730) on the C02 orbit, from r = 80)
    chain_in = NHT.teukolsky_taylor_chain_inward(-2, m, a, ω, lambda, r_series, Rin, dRin, r_low; max_patches = TWO_WAVE_MAX_PATCHES)
    chain_in === nothing && return nothing
    chain_out = NHT.teukolsky_taylor_chain_inward(-2, m, a, ω, lambda, r_series, Rout, dRout, r_low; max_patches = TWO_WAVE_MAX_PATCHES)
    chain_out === nothing && return nothing
    # Below a turning point (omega^2 under the potential: high l, low omega) the two infinity solutions grow apart from
    # Y and cancel in it ((12, 3, 150): (|Y_in| + |Y_out|) / |Y| = 6e5 at r = 10, 2e29 at r = 2, where the split Y was
    # off by 3e-7 and 8e16), and so do the two waves' integrals. The chains serve down to the last radius, scanning
    # inward, where |Y_in| + |Y_out| stays within TWO_WAVE_CANCELLATION times the largest |Y| of the last
    # TWO_WAVE_CANCELLATION_WINDOW scanned radii (a sustained growth, not a near-node of Y where two comparable waves
    # interfere) and, at every TWO_WAVE_CHECK_EVERY-th radius, their Y agrees with the route's Y to the latter's
    # conversion error (max(1e-9, 10 eps (2 omega r)^4), see RstarYSolution); below it the segments take the direct Y,
    # which is not oscillatory there.
    A_in, A_out = Yf.incidence, Yf.reflection
    κ = sqrt(1 - a^2)
    rp, rm = 1 + κ, 1 - κ
    r_ok = r_series
    recent = zeros(TWO_WAVE_CANCELLATION_WINDOW)
    for i in 1:TWO_WAVE_CANCELLATION_SCAN
        r = r_series * (r_low / r_series)^(i / TWO_WAVE_CANCELLATION_SCAN)
        R1, _ = NHT.teukolsky_taylor_state(chain_in, r)
        R2, _ = NHT.teukolsky_taylor_state(chain_out, r)
        recent[mod1(i, TWO_WAVE_CANCELLATION_WINDOW)] = abs(A_in * R1 + A_out * R2) / r^2
        (abs(A_in * R1) + abs(A_out * R2)) / r^2 <= TWO_WAVE_CANCELLATION * maximum(recent) || break
        if i % TWO_WAVE_CHECK_EVERY == 0
            ψ = ω * rstar_from_r(a, r) - a * m / (rp - rm) * log((r - rp) / (r - rm))
            Ysplit = cis(-ψ) * (A_in * R1 + A_out * R2) / r^2
            abs(Ysplit / Yf(r)[1] - 1) <= max(1e-9, 10 * eps(Float64) * (2ω * r)^4) || break
        end
        r_ok = r
    end
    return (cin = Yf.cin, cout = Yf.cout, r_series = r_series, r_low = r_ok, chain_in = chain_in, chain_out = chain_out)
end

const TWO_WAVE_CANCELLATION = 10.0
const TWO_WAVE_CANCELLATION_SCAN = 64
const TWO_WAVE_CANCELLATION_WINDOW = 4
const TWO_WAVE_CHECK_EVERY = 8
const TWO_WAVE_MAX_PATCHES = 4096

function _y_two_wave(Ysol, s::Int, l::Int, m::Int, a, ω; r_low = nothing)
    (s == -2 && ω isa Real && ω > 0) || return nothing
    Ysol isa ISEM.YRadialFunction || return nothing
    A_in = ComplexF64(Ysol.incidence_amplitude)
    A_out = ComplexF64(Ysol.reflection_amplitude)
    (isfinite(A_in) && isfinite(A_out)) || return nothing
    lambda = Ysol.mode.lambda
    params = ISEM.gsn_parameters(s, l, m, a, ω; lambda = lambda)
    RF = ISEM.RadialFunctions
    return YTwoWave(m, Float64(a), Float64(ω), A_in, A_out,
        RF.teukolsky_infinity_in_series(s, m, a, ω, lambda),
        RF.teukolsky_infinity_series(params, 40, TWO_WAVE_TOL),
        ISEM.TeukolskyTransformation._GSN_to_Y_coeffs_minus2_in(m, a, ω, lambda), TWO_WAVE_TOL,
        _y_two_wave_chains(Ysol.Y_solution, m, real(lambda), r_low))
end

# (R_in, R_in', R_out, R_out') at r from the chains/series of w.chains, or nothing outside their range or tolerance.
@inline function _y_two_wave_pairs(c, a, ω, r)
    if r >= c.r_series
        Rin, dRin, Rout, dRout, err = ISEM.RadialFunctions._infinity_solutions(-2, a, ω, ComplexF64(r), c.cin, c.cout)
        err <= TWO_WAVE_TOL || return nothing
        return Rin, dRin, Rout, dRout
    end
    r >= c.r_low || return nothing
    NHT = ISEM.RadialFunctions.NearHorizonTeukolsky
    Rin, dRin = NHT.teukolsky_taylor_state(c.chain_in, r)
    Rout, dRout = NHT.teukolsky_taylor_state(c.chain_out, r)
    return Rin, dRin, Rout, dRout
end

# Samples of the two waves (dicts like y_sample_m2_isem's, with the given Binc) on the segment, or nothing if a
# series misses its tolerance at any point.
function _y_two_wave_samples(w::YTwoWave, KG_samp::Dict, Binc)
    r_vals = KG_samp["r"]
    N = length(r_vals)
    Yi = Vector{ComplexF64}(undef, N); Ypi = similar(Yi); Xi = similar(Yi)
    Yo = similar(Yi); Ypo = similar(Yi); Xo = similar(Yi)
    a, ω, m = w.a, w.omega, w.m
    κ = sqrt(1 - a^2)
    rp, rm = 1 + κ, 1 - κ
    @inbounds for i in 1:N
        r = r_vals[i]
        rs = rstar_from_r(a, r)
        if w.chains === nothing
            out = w.out_series(r)
            out === nothing && return nothing
            Rin, dRin, err = w.in_series(r, rs)
            err <= w.tolerance || return nothing
            Rout, dRout = out[1], out[2]
        else
            pairs = _y_two_wave_pairs(w.chains, a, ω, r)
            pairs === nothing && return nothing
            Rin, dRin, Rout, dRout = pairs
        end
        phase = ω * rs - a * m / (rp - rm) * log((r - rp) / (r - rm))
        e = exp(-im * phase)
        Δ = r^2 - 2r + a^2
        K = (r^2 + a^2) * ω - a * m
        F11, F12, F21, F22 = w.conversion(r, rs)
        det = F11 * F22 - F12 * F21
        for (A, R, dR, Yv, Ypv, Xv) in ((w.A_in, Rin, dRin, Yi, Ypi, Xi), (w.A_out, Rout, dRout, Yo, Ypo, Xo))
            Y = e * A * R / r^2
            Yp = e * A * (dR / r^2 - 2R / r^3 - im * K / Δ * R / r^2)
            Yv[i] = Y
            Ypv[i] = Yp
            Xv[i] = (F22 * Y - F12 * Yp) / det
        end
    end
    return (in = Dict("Y" => Yi, "Yp" => Ypi, "X" => Xi, "Binc" => Binc),
        out = Dict("Y" => Yo, "Yp" => Ypo, "X" => Xo, "Binc" => Binc))
end

function _adaptive_eccentric_segment_amplitude!(cache, KG::Dict, Ysol, SH, s::Int, a, ω, m::Int, n::Int, local_n::Int, level::Int, bin::Int; threaded_sampling::Bool = false, two_wave = nothing)
    bundle = _cached_adaptive_eccentric_segment_bundle!(cache, KG, local_n, level, bin)
    KG_samp = bundle["sample"]
    if two_wave isa EccentricP2Mode
        return _p2_segment_amplitude!(cache, bundle, two_wave, Ysol, a, ω, m, n, local_n, level, bin)
    elseif two_wave !== nothing
        res = _two_wave_segment_amplitude!(cache, bundle, two_wave, Ysol, SH, s, a, ω, m, n, local_n, level, bin)
        res === nothing || return res
    end
    Ysamp = if s == 2
        threaded_sampling ? GridSampling.y_sample_p2_isem_threaded(Ysol, KG_samp) : y_sample_p2_isem(Ysol, KG_samp)
    else
        threaded_sampling ? GridSampling.y_sample_m2_isem_threaded(Ysol, KG_samp) : y_sample_m2_isem(Ysol, KG_samp)
    end
    factored = _adaptive_eccentric_factored_segment(bundle, Ysamp, SH, s, a, ω, m, n)
    jac = (π / 2^level) / π
    factor_p, factor_m = _cached_levin_phase_factors!(cache, (s, m, n, local_n, level, bin, 0)) do
        (_levin_1d_local_phase_factor_from_values(factored.phase_p; local_order = local_n),
            _levin_1d_local_phase_factor_from_values(factored.phase_m; local_order = local_n))
    end
    amp = ComplexF64((
        _levin_1d_integral_local_phase_factored(jac .* factored.smooth_p, factor_p) +
        _levin_1d_integral_local_phase_factored(jac .* factored.smooth_m, factor_m)
    ) * factored.prefactor)
    return amp, _cheb_tail(factored.smooth_p, factored.smooth_m, factored.phase_p, factored.phase_m)
end

# Mode constants of the fused s = +2 segment kernel (integrand_eccentric_sample_cheby_p2 and the s = 2 branch of
# _adaptive_eccentric_factored_segment): S at theta = pi/2, the angular combinations and the amplitude prefactor.
struct EccentricP2Mode
    S0::Float64
    L2S::Float64
    L1L2S::Float64
    term2::ComplexF64
    term4::ComplexF64
    term5::ComplexF64
    Mp::ComplexF64
    E::Float64
    Lz::Float64
    prefactor::ComplexF64
end

function _eccentric_p2_mode(KG::Dict, Ysol, SH, a, ω, m::Int, n::Int)
    S0, S1 = value_and_theta_derivative(SH, π/2, 0.0)
    S2 = (m^2 + (a * ω)^2 - 2 - 2 * a * ω * m - SH.lambda) * S0
    λ = Ysol.mode.lambda
    E = KG["Energy"]
    Lz = KG["AngularMomentum"]
    rp = 1.0 + sqrt(1.0 - a^2)
    L1 = m - a*ω
    L2 = m - a*ω
    L2p = -2.0
    L2S = S1 + L2 * S0
    L1Sp = S2 + L1 * S1
    L1L2S = L1Sp + L2p * S0 + L2 * S1 + L1 * L2 * S0
    term2 = 3im * a * L1 * S0
    term4 = 2im * a * S1
    term5 = -1im * a * L2 * S0
    term_M = - im * (a*E - Lz)
    κ, η, factor = GridSampling._plus2_source_factors(a, m, ω, λ, rp)
    qt0, qr0, _, qφ0 = KG["InitialPhases"]
    Δtr_func, _, Δφr_func, _ = KG["CrossFunction"]
    Xi = m*(Δφr_func(qr0) - qφ0) - ω*(Δtr_func(qr0) - qt0) - n*qr0
    Cinc = GridSampling._isem_gsn_incidence_amplitude(Ysol)
    prefactor = - im * π * factor * η * exp(im * Xi) / (KG["Frequencies"]["ϒt"] * Cinc * κ)
    return EccentricP2Mode(Float64(S0), Float64(L2S), Float64(L1L2S), ComplexF64(term2), ComplexF64(term4), ComplexF64(term5),
        ComplexF64(term_M), Float64(E), Float64(Lz), ComplexF64(prefactor))
end

# s = +2 segment: integrand_eccentric_sample_cheby_p2 and the s = 2 factorization of _adaptive_eccentric_factored_segment
# per node, in the same operation order, on the bundle's typed vectors, with Y evaluated behind a function barrier.
function _p2_segment_amplitude!(cache, bundle, c::EccentricP2Mode, Ysol, a, ω, m::Int, n::Int, local_n::Int, level::Int, bin::Int)
    k = bundle["kernel"]::GridSampling.EccentricSegmentKernel
    return _p2_segment_amplitude!(cache, k, Ysol.Y_solution, c, a, ω, m, n, local_n, level, bin)
end

function _p2_segment_amplitude!(cache, k::GridSampling.EccentricSegmentKernel, Yfun::F, c::EccentricP2Mode, a, ω, m::Int, n::Int, local_n::Int, level::Int, bin::Int) where {F}
    N = length(k.r)
    smooth_p = Vector{ComplexF64}(undef, N); smooth_m = similar(smooth_p); phase_p = similar(smooth_p); phase_m = similar(smooth_p)
    κ = sqrt(1.0 - a^2)
    L1L2S, L2S, S0 = c.L1L2S, c.L2S, c.S0
    term2, term3, term4, term5 = c.term2, 0.0, c.term4, c.term5
    Mp = c.Mp
    Mm = c.Mp
    Mp_sq = Mp .^ 2
    Mm_sq = Mm .^ 2
    E, Lz = c.E, c.Lz
    @inbounds for i in 1:N
        r = k.r[i]
        rs = k.rs[i]
        log_term = k.log_term[i]
        Y, Yp, X, _ = Yfun(r)
        ρ = -1.0 / r
        ρbar = -1.0 / r
        inv_ρ = -r
        L1pL2pS = inv_ρ * L1L2S + term2 + term3 + term4 + term5
        phase = exp(- im * ω * rs + im * a * m * log_term / (2 * sqrt(1 - a ^2)))
        Wll = 2.0 * ρbar * L1pL2pS * (r ^ 2) * Y * phase
        term_A = L2S + im * a * (ρ - ρbar) * S0
        term_B = 2Y + r * Yp
        term_C = L2S * (ρ + ρbar) * r * Y
        Wlm = 4.0 * (r * ρbar * (term_A * term_B + term_C) / ρ) * phase
        term_D = X / (2 * sqrt(r ^ 2 + a^2))
        term_E = (Y + 2r * Yp) * phase
        term_F = ρ * r * (2Y + r * Yp) * phase
        Wmm = 4.0 * S0 * ρbar * (term_D + term_E + term_F) / ρ
        Δ = r ^ 2 - 2 * r + a ^ 2
        numerator_L = E * (r ^ 2 + a ^ 2) - a * Lz
        urp = k.ur_fwd[i]
        urm = -urp
        Lp = (numerator_L - urp) / Δ
        Lm = (numerator_L - urm) / Δ
        Jp = (Wll * Lp ^ 2 + Wlm * Lp * Mp + Wmm * Mp_sq) / (2.0pi)
        Jm = (Wll * Lm ^ 2 + Wlm * Lm * Mm + Wmm * Mm_sq) / (2.0pi)
        ψ = ω * rs - a * m * log_term / (2.0κ)
        pf = exp(1im * ψ)
        smooth_p[i] = Jp / pf
        smooth_m[i] = Jm / pf
        rphase = ω * k.Δtr[i] - m * k.Δφr[i] + n * k.qr[i]
        phase_p[i] = rphase + ψ
        phase_m[i] = -rphase + ψ
    end
    jac = (π / 2^level) / π
    factor_p, factor_m = _cached_levin_phase_factors!(cache, (2, m, n, local_n, level, bin, 0)) do
        (_levin_1d_local_phase_factor_from_values(phase_p; local_order = local_n),
            _levin_1d_local_phase_factor_from_values(phase_m; local_order = local_n))
    end
    amp = ComplexF64((
        _levin_1d_integral_local_phase_factored(jac .* smooth_p, factor_p) +
        _levin_1d_integral_local_phase_factored(jac .* smooth_m, factor_m)
    ) * c.prefactor)
    return amp, _cheb_tail(smooth_p, smooth_m, phase_p, phase_m)
end

# Mode constants of the fused s = -2 two-wave segment kernel: the angular combinations of
# integrand_eccentric_factored_segment_cheby_m2 (S at theta = pi/2) and the amplitude prefactor, which depend on the
# mode only, so a segment no longer evaluates S or the orbit's cross functions.
struct TwoWaveM2{W}
    w::W
    S0::Float64
    L2S::Float64
    L1L2S::Float64
    t1::ComplexF64
    t2::ComplexF64
    t3::ComplexF64
    prefactor::ComplexF64
    m::Int
    n::Int
end

function _two_wave_m2(w::YTwoWave, KG::Dict, Ysol, SH, a, ω, m::Int, n::Int)
    S0, S1 = value_and_theta_derivative(SH, π/2, 0.0)
    S2 = (m^2 + (a * ω)^2 + 2 - 2 * a * ω * m - SH.lambda) * S0
    L1 = -m + a * ω
    L2 = L1
    L2p = -2.0
    L2S = S1 + L2 * S0
    L1Sp = S2 + L1 * S1
    L1L2S = L1Sp + L2p * S0 + L2 * S1 + L1 * L2 * S0
    qt0, qr0, _, qφ0 = KG["InitialPhases"]
    Δtr, _, Δφr, _ = KG["CrossFunction"]
    Xi = m * (Δφr(qr0) - qφ0) - ω * (Δtr(qr0) - qt0) - n * qr0
    Binc = GridSampling._isem_gsn_incidence_amplitude(Ysol)
    prefactor = 4im * pi * ω * exp(1im * Xi) / (KG["Frequencies"]["ϒt"] * Binc)
    return TwoWaveM2(w, Float64(S0), Float64(L2S), Float64(L1L2S), ComplexF64(3im * a * L1 * S0), ComplexF64(2im * a * S1),
        ComplexF64(1im * a * L2 * S0), ComplexF64(prefactor), m, n)
end

# s = -2 two-wave segment: the per-node arithmetic of _y_two_wave_samples and of
# integrand_eccentric_factored_segment_cheby_m2 for both waves, fused on the bundle's typed vectors (no Dict, no broadcast
# temporaries), in the same operation order. Most of the cost of a segment was dictionary traffic and temporaries.
function _two_wave_segment_amplitude!(cache, bundle, c::TwoWaveM2, Ysol, SH, s::Int, a, ω, m::Int, n::Int, local_n::Int, level::Int, bin::Int)
    k = bundle["kernel"]::GridSampling.EccentricSegmentKernel
    w = c.w
    N = length(k.r)
    out_p = Vector{ComplexF64}(undef, N); out_m = similar(out_p); in_p = similar(out_p); in_m = similar(out_p)
    phase_p = similar(out_p); phase_m = similar(out_p); in_phase_p = similar(out_p); in_phase_m = similar(out_p)
    κ = sqrt(1 - a^2)
    rp, rm = 1 + κ, 1 - κ
    Mbar = k.Mbar
    Mbar2 = Mbar ^ 2
    @inbounds for i in 1:N
        r = k.r[i]
        rs = rstar_from_r(a, r)
        if w.chains === nothing
            out = w.out_series(r)
            out === nothing && return nothing
            Rin, dRin, err = w.in_series(r, rs)
            err <= w.tolerance || return nothing
            Rout, dRout = out[1], out[2]
        else
            pairs = _y_two_wave_pairs(w.chains, a, ω, r)
            pairs === nothing && return nothing
            Rin, dRin, Rout, dRout = pairs
        end
        phase = ω * rs - a * m / (rp - rm) * log((r - rp) / (r - rm))
        e = exp(-im * phase)
        Δ = r^2 - 2r + a^2
        K = (r^2 + a^2) * ω - a * m
        F11, F12, F21, F22 = w.conversion(r, rs)
        det = F11 * F22 - F12 * F21
        ρ = k.rho[i]
        L1pL2pS = k.inv_rho[i] * c.L1L2S + c.t1 + c.t2 - c.t3
        ipv = m * k.internal_m[i] + n * k.internal_n[i]
        ipf = exp(1im * ipv)
        epv = m * k.external_m[i] + n * k.external_n[i]
        Np, Nm = k.Np[i], k.Nm[i]
        r2, sq = k.r2[i], k.sqrt_r2a2[i]
        for wave in 1:2
            A, R, dR = wave == 1 ? (w.A_out, Rout, dRout) : (w.A_in, Rin, dRin)
            Y = e * A * R / r^2
            Yp = e * A * (dR / r^2 - 2R / r^3 - im * K / Δ * R / r^2)
            X = (F22 * Y - F12 * Yp) / det
            Wnn = ρ * L1pL2pS * r2 * Y / 2.0
            Wnmbar = -r * (c.L2S * (2 * Y + r * Yp) + c.L2S * (2 * ρ) * r * Y)
            Wmm = c.S0 * (X / (2 * sq) / ipf + (Y + 2 * r * Yp) + ρ * r * (2 * Y + r * Yp))
            Jp = (Wnn * (Np ^ 2) + Wnmbar * Np * Mbar + Wmm * Mbar2) / (2.0pi)
            Jm = (Wnn * (Nm ^ 2) + Wnmbar * Nm * Mbar + Wmm * Mbar2) / (2.0pi)
            if wave == 1
                out_p[i] = Jp; out_m[i] = Jm
            else
                rot = exp(2im * (ω * k.rs[i]))
                in_p[i] = Jp * rot; in_m[i] = Jm * rot
            end
        end
        phase_p[i] = epv + ipv
        phase_m[i] = -epv + ipv
        shift = 2ω * k.rs[i]
        in_phase_p[i] = phase_p[i] - shift
        in_phase_m[i] = phase_m[i] - shift
    end
    jac = (π / 2^level) / π
    factor_p, factor_m = _cached_levin_phase_factors!(cache, (s, m, n, local_n, level, bin, 0)) do
        (_levin_1d_local_phase_factor_from_values(phase_p; local_order = local_n),
            _levin_1d_local_phase_factor_from_values(phase_m; local_order = local_n))
    end
    in_factor_p, in_factor_m = _cached_levin_phase_factors!(cache, (s, m, n, local_n, level, bin, 1)) do
        (_levin_1d_local_phase_factor_from_values(in_phase_p; local_order = local_n),
            _levin_1d_local_phase_factor_from_values(in_phase_m; local_order = local_n))
    end
    amp = ComplexF64((
        _levin_1d_integral_local_phase_factored(jac .* out_p, factor_p) +
        _levin_1d_integral_local_phase_factored(jac .* out_m, factor_m) +
        _levin_1d_integral_local_phase_factored(jac .* in_p, in_factor_p) +
        _levin_1d_integral_local_phase_factored(jac .* in_m, in_factor_m)
    ) * c.prefactor)
    return amp, _cheb_tail(out_p, out_m, in_p, in_m, phase_p, phase_m)
end

# The "EnergyFlux" of _adaptive_eccentric_levin_result, without building the result.
@inline _adaptive_eccentric_levin_energy(amp::ComplexF64, s::Int, a, ω, m::Int) =
    s == 2 ? horizon_factor(ω, a, m) * abs2(amp) : s == -2 ? abs2(amp) / (4.0pi * ω^2) :
    error("Spin weight s must be either 2 or -2.")

function _adaptive_eccentric_levin_result(amp::ComplexF64, KG_sample::Dict, Ysol, SH, s::Int, a, ω, m::Int)
    if s == 2
        hf = horizon_factor(ω, a, m)
        return Dict(
            "Amplitude" => amp,
            "omega" => ω,
            "EnergyFlux" => hf * abs2(amp),
            "AngularMomentumFlux" => hf * m * abs2(amp) / ω,
            "CarterConstantFlux" => 0.0,
            "Trajectory" => KG_sample,
            "YSolution" => Ysol,
            "SWSH" => SH,
        )
    elseif s == -2
        return Dict(
            "Amplitude" => amp,
            "omega" => ω,
            "EnergyFlux" => abs2(amp) / (4.0pi * ω^2),
            "AngularMomentumFlux" => m * abs2(amp) / (4.0pi * ω^3),
            "CarterConstantFlux" => 0.0,
            "Trajectory" => KG_sample,
            "YSolution" => Ysol,
            "SWSH" => SH,
        )
    else
        error("Spin weight s must be either 2 or -2.")
    end
end

function convolution_integral_eccentric_adaptive_levin_isem(KG_sample::Dict, s, l, m, n;
        tol = 1e-8,
        tol0::Float64 = DEFAULT_ADAPTIVE_LEVIN_TOL0,
        sample_tol = nothing,
        local_n::Int = DEFAULT_ADAPTIVE_LEVIN_LOCAL_N,
        min_depth::Int = DEFAULT_ADAPTIVE_LEVIN_MIN_DEPTH,
        depth_tol_max::Float64 = DEFAULT_ADAPTIVE_LEVIN_TOL_MAX,
        max_depth::Int = 8,
        mode_abs_floor::Float64 = 1e-16,
        energy_abs_tol::Float64 = 0.0,
        threaded_sampling::Bool = false,
        cache = nothing,
        arena = nothing)
    _check_mode_geometry(cache, KG_sample)
    local_n >= 2 || throw(ArgumentError("local_n must be at least 2"))
    max_depth >= 0 || throw(ArgumentError("max_depth must be nonnegative"))
    adaptive_tol0 = sample_tol === nothing ? tol0 : Float64(sample_tol)
    Frequencies = KG_sample["Frequencies"]
    Γ = Frequencies["ϒt"]
    ϒr = Frequencies["ϒr"]
    ϒφ = Frequencies["ϒϕ"]
    a = KG_sample["a"]
    ω = (m * ϒφ + n * ϒr) / Γ
    if _skip_radiative_mode(s, a, m, ω)
        res = _zero_radiative_mode(ω, KG_sample; reason = s == -2 ? "infinity_static_frequency" : "horizon_static_frequency")
        res["N_sample_requested"] = local_n
        res["N_sample"] = local_n
        res["Quadrature"] = "adaptive_levin"
        res["AdaptiveLevin"] = true
        res["AdaptiveLevinMaxDepth"] = max_depth
        res["AdaptiveLevinMaxLeafDepth"] = 0
        res["AdaptiveLevinEffectiveIntervals"] = local_n
        return res
    end

    KG = haskey(KG_sample, "Energy") ? KG_sample : _kg_from_presampled_master(KG_sample)
    levin_cache = cache isa EccentricFluxCache ? cache : EccentricFluxCache()
    SH = _binary64_harmonic(s, l, m, a * ω; method = "jacobi")
    Ysol = _isem_y_solution(s, l, m, a, ω; lambda = SH.lambda, check_radii = () -> _orbit_check_radii(KG_sample), arena)
    two_wave = _y_two_wave(Ysol, s, l, m, a, ω; r_low = _orbit_periapsis(KG_sample))
    two_wave === nothing || (two_wave = _two_wave_m2(two_wave, KG, Ysol, SH, a, ω, m, n))
    # s = +2: the fused kernel's mode constants travel in the same slot
    s == 2 && !threaded_sampling && (two_wave = _eccentric_p2_mode(KG, Ysol, SH, a, ω, m, n))

    segment_evaluations = 0
    root, root_tail = _adaptive_eccentric_segment_amplitude!(levin_cache, KG, Ysol, SH, s, a, ω, m, n, local_n, 0, 0; threaded_sampling = threaded_sampling, two_wave = two_wave)
    segment_evaluations += 1
    # A low-flux verdict needs two consecutive refinement levels below the floor, the later at least
    # min_depth: the single-segment root (and the first split) can miss a narrow periapsis burst of a
    # high-eccentricity orbit and come out orders of magnitude too small.
    leaves = AdaptiveEccentricLevinLeaf[AdaptiveEccentricLevinLeaf(0, 0, root, true, root_tail)]
    previous_total = root
    split_count = 0
    passed_once = false
    stop_reason = "max_depth"
    while true
        new_leaves = AdaptiveEccentricLevinLeaf[]
        changed = false
        for leaf in leaves
            if !leaf.active || leaf.level >= max_depth
                push!(new_leaves, leaf)
                continue
            end
            child_level = leaf.level + 1
            left_bin = 2 * leaf.bin
            right_bin = left_bin + 1
            left, left_tail = _adaptive_eccentric_segment_amplitude!(levin_cache, KG, Ysol, SH, s, a, ω, m, n, local_n, child_level, left_bin; threaded_sampling = threaded_sampling, two_wave = two_wave)
            right, right_tail = _adaptive_eccentric_segment_amplitude!(levin_cache, KG, Ysol, SH, s, a, ω, m, n, local_n, child_level, right_bin; threaded_sampling = threaded_sampling, two_wave = two_wave)
            segment_evaluations += 2
            child_amp = left + right
            child_energy = abs(_adaptive_eccentric_levin_energy(child_amp, s, a, ω, m))
            leaf_energy = abs(_adaptive_eccentric_levin_energy(leaf.amp, s, a, ω, m))
            low_flux = mode_abs_floor > 0.0 && child_level >= min_depth &&
                child_energy < mode_abs_floor && leaf_energy < mode_abs_floor
            push!(new_leaves, AdaptiveEccentricLevinLeaf(child_level, left_bin, left, !low_flux, left_tail))
            push!(new_leaves, AdaptiveEccentricLevinLeaf(child_level, right_bin, right, !low_flux, right_tail))
            changed = true
            split_count += 1
        end

        current_total = sum(leaf.amp for leaf in new_leaves; init = 0.0 + 0.0im)
        current_energy = abs(_adaptive_eccentric_levin_energy(current_total, s, a, ω, m))
        previous_energy = abs(_adaptive_eccentric_levin_energy(previous_total, s, a, ω, m))
        leaves = new_leaves
        level = maximum((leaf.level for leaf in leaves); init = 0)

        if mode_abs_floor > 0.0 && level >= min_depth &&
                current_energy < mode_abs_floor && previous_energy < mode_abs_floor
            stop_reason = "low_flux"
            break
        elseif !changed
            stop_reason = "inactive_or_max_depth"
            break
        else
            scale = max(min(current_energy, previous_energy), mode_abs_floor, eps(Float64))
            global_relerr = abs(current_energy - previous_energy) / scale
            current_depth = maximum((leaf.level for leaf in leaves); init = 0)
            current_tol = _adaptive_levin_depth_tol(current_depth, adaptive_tol0, min_depth, max_depth, depth_tol_max)
            if current_depth >= min_depth && global_relerr < current_tol &&
                    (energy_abs_tol <= 0.0 || abs(current_energy - previous_energy) <= energy_abs_tol)
                # Under-resolved levels can agree by chance: at (0.9, 8, 0.95, 1) (l, m, n) = (12, -11, 208) levels 1
                # and 2 gave 2.1e-13 against a true 1.3e-34 (1.5e-8 of E_inf). A passing level is accepted at once when
                # every active segment resolves its samples (Chebyshev tail <= tol), else a second passing level is
                # required. Over the 27,678 Levin modes of (0.9, 8, 0.95, 1) up to n = 400 the single level saved 42%
                # of the segment evaluations (442 s -> 271-319 s for the sum) and moved E_inf by 3e-11 relative.
                worst_tail = maximum((leaf.tail for leaf in leaves if leaf.active); init = 0.0)
                (passed_once || worst_tail <= tol) && (stop_reason = "global_converged"; break)
                passed_once = true
            else
                passed_once = false
            end
        end

        if count(leaf -> leaf.active, leaves) == 0
            stop_reason = "all_low_flux"
            break
        end
        previous_total = current_total
    end

    amp = sum(leaf.amp for leaf in leaves; init = 0.0 + 0.0im)
    res = _adaptive_eccentric_levin_result(amp, KG_sample, Ysol, SH, s, a, ω, m)
    res["N_sample_requested"] = local_n
    max_leaf_depth = maximum((leaf.level for leaf in leaves); init = 0)
    res["N_sample"] = local_n * 2^max_leaf_depth
    res["Quadrature"] = "adaptive_levin"
    res["AdaptiveLevin"] = true
    res["AdaptiveLevinLocalN"] = local_n
    res["AdaptiveLevinTol0"] = adaptive_tol0
    res["AdaptiveLevinMinDepth"] = min_depth
    res["AdaptiveLevinAlpha"] = _adaptive_levin_depth_alpha(adaptive_tol0, min_depth, max_depth, depth_tol_max)
    res["AdaptiveLevinAlphaMode"] = "derived"
    res["AdaptiveLevinTolMax"] = depth_tol_max
    res["AdaptiveLevinMaxDepth"] = max_depth
    res["AdaptiveLevinMaxLeafDepth"] = max_leaf_depth
    res["AdaptiveLevinEffectiveIntervals"] = local_n * 2^max_leaf_depth
    res["AdaptiveLevinAcceptedSegments"] = length(leaves)
    res["AdaptiveLevinSegmentEvaluations"] = segment_evaluations
    res["AdaptiveLevinSplitCount"] = split_count
    res["AdaptiveLevinStopReason"] = stop_reason
    # "inactive_or_max_depth" ends the refinement without a convergence or low-flux verdict; when an active leaf sits
    # at max_depth the returned amplitude is not converged (metadata only, the value is unchanged)
    res["AdaptiveLevinUnconverged"] = stop_reason == "inactive_or_max_depth" &&
        any(leaf -> leaf.active && leaf.level >= max_depth, leaves)
    return res
end

# Semi-latus rectum from which the eccentric trapezoid always refines to the phase-resolving grid (see below).
const ALIAS_GUARD_P = 40.0

function convolution_integral_eccentric_trapezoidal_isem(KG_sample::Dict, s, l, m, n, N_sample::Int64; Nmax::Int = 2^14, tol = 1e-8, sample_tol::Float64 = 1e-3, max_flux = 1.0, mode_abs_floor::Float64 = 1e-16, threaded_sampling::Bool = false, cache = nothing, arena = nothing)
    _check_mode_geometry(cache, KG_sample)
    ispow2(N_sample) || throw(ArgumentError("N_sample must be a power of 2"))
    ispow2(Nmax) || throw(ArgumentError("Nmax must be a power of 2"))
    N_sample <= Nmax || throw(ArgumentError("N_sample must not exceed Nmax"))
    Frequencies = KG_sample["Frequencies"]
    Γ = Frequencies["ϒt"]
    ϒr = Frequencies["ϒr"]
    ϒφ = Frequencies["ϒϕ"]
    a = KG_sample["a"]
    ω = (m * ϒφ + n * ϒr) / Γ
    if _skip_radiative_mode(s, a, m, ω)
        res = _zero_radiative_mode(ω, KG_sample; reason = s == -2 ? "infinity_static_frequency" : "horizon_static_frequency")
        res["N_sample_requested"] = N_sample
        res["N_sample"] = N_sample
        return res
    end
    SH = _binary64_harmonic(s, l, m, a * ω; method = "jacobi")
    Ysol = _isem_y_solution(s, l, m, a, ω; lambda = SH.lambda, check_radii = () -> _orbit_check_radii(KG_sample), arena)

    N = N_sample
    KG_samp = cache isa EccentricFluxCache ? _cached_eccentric_sample!(cache, KG_sample, N) : subsample_eccentric_sample(KG_sample, N)
    Ysamp = if s == 2
        threaded_sampling ? GridSampling.y_sample_p2_isem_threaded(Ysol, KG_samp) : y_sample_p2_isem(Ysol, KG_samp)
    else
        threaded_sampling ? GridSampling.y_sample_m2_isem_threaded(Ysol, KG_samp) : y_sample_m2_isem(Ysol, KG_samp)
    end
    res = _eccentric_flux_from_sample(KG_samp, Ysamp, SH, s, a, ω, m, n)
    flux_scale = max(Float64(max_flux), eps(Float64))
    effective_sample_tol = min(sample_tol, 3.0 * sqrt(Float64(tol)))
    min_stop_N = _radial_phase_min_sample(KG_sample, ω, m, n,
        _eccentric_fourier_min_sample(min(max(4N_sample, 256), Nmax), Nmax, n), Nmax)
    # Checked radial Y table, as for generic orbits: built only once a refinement inserts at least as
    # many radii as the table and its three independent self-check calls cost.
    r_master = KG_sample["r"]
    rs_master = KG_sample["rs"]
    y_phase_extent = Float64(abs(ω) * (maximum(rs_master) - minimum(rs_master)))
    y_table_calls = GridSampling._generic_y_initial_points(y_phase_extent) + length(GridSampling.YINTERP_CHECK_FRACTIONS)
    y_attempted = false
    ycheck = (table = nothing, points = 0, doublings = 0, fallback = false, self_check_error = NaN)

    while N < Nmax
        N2 = min(2N, Nmax)
        KG_samp2 = cache isa EccentricFluxCache ? _cached_eccentric_sample!(cache, KG_sample, N2) : subsample_eccentric_sample(KG_sample, N2)
        if !y_attempted && N2 - N >= y_table_calls
            ycheck = GridSampling._checked_generic_y_table(
                Ysol, Float64(minimum(r_master)), Float64(maximum(r_master)), y_phase_extent)
            y_attempted = true
        end
        Ysamp2 = if ycheck.table !== nothing
            GridSampling.refine_generic_y_sample_from_table(Ysol, ycheck.table, Ysamp, KG_samp2, s == -2 ? "Binc" : "Cinc")
        else
            threaded_sampling ? GridSampling.refine_generic_y_sample_threaded(Ysol, Ysamp, KG_samp2) : refine_eccentric_y_sample(Ysol, Ysamp, KG_sample, N)
        end
        res2 = _eccentric_flux_from_sample(KG_samp2, Ysamp2, SH, s, a, ω, m, n)
        low_flux_cutoff = _low_flux_cutoff(Float64(max_flux), Float64(tol))
        relE = _relative_energy_change(res2["EnergyFlux"], res["EnergyFlux"])
        excess = abs(res2["EnergyFlux"]) / flux_scale
        factor = excess <= 1.0 ? 1.0 : min(sqrt(excess), 50.0)
        # For p >= ALIAS_GUARD_P every stop needs the grid that resolves the radial phase, also for a mode below the
        # low-flux cutoff: on a coarser grid a counter-rotating high-n mode aliases to ~ the cutoff (at
        # (a, p, e) = (0.574, 90.2, 0.816) the (n, m, l) = (116, -16, 17) mode came out 1e-17 instead of 6e-44), and
        # thousands of such modes added 30..75 tol to the total. Below p = 40 the guard changed no sampled total by
        # more than 4e-9 and cost 1.5x..2.4x, so there such a mode may still stop early.
        significant_for_alias = abs(res2["EnergyFlux"]) > low_flux_cutoff
        allow_stop = (N2 >= min_stop_N) || (!significant_for_alias && Float64(KG_sample["p"]) < ALIAS_GUARD_P)
        # a mode is negligible only when two consecutive refinement levels are below the floor
        low_flux_done = mode_abs_floor > 0.0 && abs(res2["EnergyFlux"]) < mode_abs_floor && abs(res["EnergyFlux"]) < mode_abs_floor
        has_flux_reference = Float64(max_flux) > 100 * eps(Float64)
        suspect_min_N = has_flux_reference && !low_flux_done ? _suspect_min_sample(min_stop_N, Nmax, excess, 1024, 2048, 4096) : min_stop_N
        suspect_needs_extra = has_flux_reference && !low_flux_done && N2 < suspect_min_N
        if relE == 0.0
            N = N2
            KG_samp = KG_samp2
            Ysamp = Ysamp2
            res = res2
            if allow_stop && !suspect_needs_extra
                break
            end
            continue
        end
        if allow_stop && !suspect_needs_extra && (factor * relE <= effective_sample_tol || (abs(res2["EnergyFlux"]) < low_flux_cutoff && abs(res["EnergyFlux"]) < low_flux_cutoff) || low_flux_done)
            N = N2
            res = res2
            break
        end
        N = N2
        KG_samp = KG_samp2
        Ysamp = Ysamp2
        res = res2
    end

    res["N_sample_requested"] = N_sample
    res["N_sample"] = N
    res["YInterpolationPoints"] = ycheck.points
    res["YInterpolationDoublings"] = ycheck.doublings
    res["YInterpolationFallback"] = ycheck.fallback
    res["YInterpolationSelfCheckError"] = ycheck.self_check_error
    res["YInterpolationDeferred"] = !y_attempted
    return res
end

function convolution_integral_inclined_trapezoidal_isem(KG_sample::Dict, s, l, m, k, K_sample::Int64; kwargs...)
    F = KG_sample["Frequencies"]
    ω = (m * F["ϒϕ"] + k * F["ϒθ"]) / F["ϒt"]
    negligible = _negligible_low_frequency_mode(s, l, ω, F["ϒϕ"] / F["ϒt"], KG_sample["a"], KG_sample["p"], 0.0; bound = NEGLIGIBLE_FAILED_MODE_BOUND)
    return _with_coverage_retry(s, l, m, 0, k; omega = ω, Ωφ = F["ϒϕ"] / F["ϒt"], negligible_if_failed = negligible) do
        _inclined_trapezoidal_isem_once(KG_sample, s, l, m, k, K_sample; kwargs...)
    end
end

function _inclined_trapezoidal_isem_once(KG_sample::Dict, s, l, m, k, K_sample::Int64; Kmax::Int = 2^12, tol = 1e-8, sample_tol::Float64 = 1e-3, max_flux = 1.0, mode_abs_floor::Float64 = 1e-16, threaded_sampling::Bool = false, cache = nothing, arena = nothing)
    _check_mode_geometry(cache, KG_sample)
    ispow2(K_sample) || throw(ArgumentError("K_sample must be a power of 2"))
    ispow2(Kmax) || throw(ArgumentError("Kmax must be a power of 2"))
    K_sample <= Kmax || throw(ArgumentError("K_sample must not exceed Kmax"))
    K_interval = K_sample
    Frequencies = KG_sample["Frequencies"]
    Γ = Frequencies["ϒt"]
    a = KG_sample["a"]
    ω = (m * Frequencies["ϒϕ"] + k * Frequencies["ϒθ"]) / Γ
    if _skip_radiative_mode(s, a, m, ω)
        res = _zero_radiative_mode(ω, KG_sample; reason = s == -2 ? "infinity_static_frequency" : "horizon_static_frequency")
        res["K_sample_requested"] = K_sample
        res["K_sample"] = K_sample
        return res
    end
    if _negligible_low_frequency_mode(s, l, ω, Frequencies["ϒϕ"] / Γ, a, KG_sample["p"], 0.0)
        res = _zero_radiative_mode(ω, KG_sample; reason = "negligible_low_frequency")
        res["NearStaticOverflow"] = true
        res["K_sample_requested"] = K_sample
        res["K_sample"] = K_sample
        return res
    end
    ctx = try
        _inclined_trapezoidal_context(KG_sample, s, l, m, k, K_interval, cache; arena)
    catch err
        _near_static_overflow(err, ω, Frequencies["ϒϕ"] / Γ) || rethrow()
        res = _zero_radiative_mode(ω, KG_sample; reason = "near_static_overflow")
        res["NearStaticOverflow"] = true
        res["K_sample_requested"] = K_sample
        res["K_sample"] = K_sample
        return res
    end
    SHsamp = threaded_sampling ? GridSampling.swsh_sample_threaded(ctx.SH, ctx.KG_samp) : ctx.SHsamp
    res = _inclined_flux_from_sample(ctx.KG_samp, ctx.Ysol, ctx.Ydic, SHsamp, s, ctx.a, ctx.omega, m, k)
    flux_scale = max(Float64(max_flux), eps(Float64))
    effective_sample_tol = min(sample_tol, 3.0 * sqrt(Float64(tol)))
    min_stop_K = min(max(4K_sample, 64), Kmax)

    while K_interval < Kmax
        K2 = min(2 * K_interval, Kmax)
        next_sample = cache isa InclinedFluxCache ? _cached_inclined_sample!(cache, KG_sample, K2) : subsample_inclined_sample(KG_sample, K2)
        next_SHsamp = threaded_sampling ? GridSampling.refine_generic_swsh_sample_threaded(ctx.SH, SHsamp, next_sample) : refine_inclined_swsh_sample(ctx.SH, SHsamp, next_sample)
        res2 = _inclined_flux_from_sample(next_sample, ctx.Ysol, ctx.Ydic, next_SHsamp, s, ctx.a, ctx.omega, m, k)
        low_flux_cutoff = _low_flux_cutoff(Float64(max_flux), Float64(tol))
        relE = _relative_energy_change(res2["EnergyFlux"], res["EnergyFlux"])
        relL = _relative_energy_change(res2["AngularMomentumFlux"], res["AngularMomentumFlux"])
        relQ = _relative_energy_change(res2["CarterConstantFlux"], res["CarterConstantFlux"])
        rel = max(relE, relL, relQ)
        excess = abs(res2["EnergyFlux"]) / flux_scale
        factor = excess <= 1.0 ? 1.0 : min(sqrt(excess), 50.0)
        significant_for_alias = abs(res2["EnergyFlux"]) > low_flux_cutoff
        allow_stop = (K2 >= min_stop_K) || !significant_for_alias
        # a mode is negligible only when two consecutive refinement levels are below the floor
        low_flux_done = mode_abs_floor > 0.0 && abs(res2["EnergyFlux"]) < mode_abs_floor && abs(res["EnergyFlux"]) < mode_abs_floor
        has_flux_reference = Float64(max_flux) > 100 * eps(Float64)
        suspect_min_K = has_flux_reference && !low_flux_done ? _suspect_min_sample(min_stop_K, Kmax, excess, 256, 512, 512) : min_stop_K
        suspect_needs_extra = has_flux_reference && !low_flux_done && K2 < suspect_min_K
        if rel == 0.0
            K_interval = K2
            SHsamp = next_SHsamp
            ctx = (KG_samp = next_sample, Ysol = ctx.Ysol, Ydic = ctx.Ydic, SH = ctx.SH, SHsamp = SHsamp, omega = ctx.omega, a = ctx.a, m = ctx.m, Trajectory = ctx.Trajectory)
            res = res2
            if allow_stop && !suspect_needs_extra
                break
            end
            continue
        end
        if allow_stop && !suspect_needs_extra && (factor * rel <= effective_sample_tol || (abs(res2["EnergyFlux"]) < low_flux_cutoff && abs(res["EnergyFlux"]) < low_flux_cutoff) || low_flux_done)
            K_interval = K2
            res = res2
            break
        end
        K_interval = K2
        SHsamp = next_SHsamp
        ctx = (KG_samp = next_sample, Ysol = ctx.Ysol, Ydic = ctx.Ydic, SH = ctx.SH, SHsamp = SHsamp, omega = ctx.omega, a = ctx.a, m = ctx.m, Trajectory = ctx.Trajectory)
        res = res2
    end

    res["K_sample_requested"] = K_sample
    res["K_sample"] = K_interval
    return res
end

function convolution_integral_inclined_trapezoidal_isem(a, p, x, s, l, m, k, K_sample; Kmax::Int = 2^12, cache=nothing, trajectory=nothing, geometry_owner=nothing, kwargs...)
    route = _submission_public_route(a, p, 0.0, x, cache, trajectory, geometry_owner)
    KG_sample = route.master
    KG_sample === nothing && (KG_sample = kerr_geo_inclined_sample_dense(route.KG, x, Kmax))
    return convolution_integral_inclined_trapezoidal_isem(KG_sample, s, l, m, k, K_sample; Kmax = Kmax, cache=route.cache, kwargs...)
end

function convolution_integral_inclined_levin_isem(a, p, x, s, l, m, k, K_sample; cache=nothing, trajectory=nothing, geometry_owner=nothing)

    cache = _submission_public_cache(cache, geometry_owner, :inclined)
    KG = _submission_public_trajectory(a, p, 0.0, x, trajectory)
    _submission_public_master(cache, KG)

    Frequencies = KG["Frequencies"]
    Γ = Frequencies["ϒt"]
    ϒθ = Frequencies["ϒθ"]
    ϒφ = Frequencies["ϒϕ"]
    omega = (m * ϒφ + k * ϒθ) / Γ
    if _skip_radiative_mode(s, a, m, omega)
        result = _zero_radiative_mode(omega, KG; reason = s == -2 ? "infinity_static_frequency" : "horizon_static_frequency")
        return result
    end

    rsin = rstar_from_r(a, 1+sqrt(1-a^2)+1e-4)
    rsout = max(200.0, 10pi / abs(omega))
    KG_samp = _inclined_levin_owner_sample(cache, KG, K_sample, true)
    KG_trap = _inclined_levin_owner_sample(cache, KG, K_sample, false)
    carter_factor = _carter_factor(KG_trap, m, omega)

    result = if s == 2
        SH_p2 = _binary64_harmonic(s, l, m, a * omega; method = "jacobi")
        Yup_soln = _isem_y_solution(s, l, m, a, omega;
            lambda = SH_p2.lambda)
        Y, Yp, X, _ = Yup_soln.Y_solution(p)
        Yup = Dict("params" => (s=2, l=l, m=m, a=a, omega=omega, lambda=SH_p2.lambda),
            "Cinc" => GridSampling._isem_gsn_incidence_amplitude(Yup_soln),
            "Y" => Y,
            "Yp" => Yp,
            "X" => X)
        SH_p2_samp = swsh_sample(SH_p2, KG_samp)
        θphase = _polar_phase_vector(KG_samp, omega, m, k)
        Jp_up, Jm_up, dθphase_up, θphaseL_up, θphaseR_up, prefactor_up = integrand_inclined_sample_cheby(KG_samp, Yup, SH_p2_samp, k, 2)
        integralp_up = levin_1d_integral_local_phase(Jp_up, dθphase_up, θphase)
        integralm_up = levin_1d_integral_local_phase(Jm_up, -dθphase_up, -θphase)
        integral_up = (integralp_up + integralm_up) * prefactor_up
        hf = horizon_factor(omega, a, m)
        Dict(
            "Amplitude" => integral_up,
            "omega" => omega,
            "EnergyFlux" => hf * abs2(integral_up),
            "AngularMomentumFlux" => hf * m * abs2(integral_up) / omega,
            "CarterConstantFlux" => 2 * hf * abs2(integral_up) * (carter_factor + k * ϒθ) / omega,
            "Trajectory" => KG,
            "YSolution" => Yup_soln,
            "SWSH" => SH_p2
        )
    elseif s == -2
        SH_m2 = _binary64_harmonic(s, l, m, a * omega; method = "jacobi")
        Yin_soln = _isem_y_solution(s, l, m, a, omega;
            lambda = SH_m2.lambda)
        Y, Yp, X, _ = Yin_soln.Y_solution(p)
        Yin = Dict("params" => (s=-2, l=l, m=m, a=a, omega=omega, lambda=SH_m2.lambda),
            "Binc" => GridSampling._isem_gsn_incidence_amplitude(Yin_soln),
            "Y" => Y,
            "Yp" => Yp,
            "X" => X)
        SH_m2_samp = swsh_sample(SH_m2, KG_samp)
        θphase = _polar_phase_vector(KG_samp, omega, m, k)
        Jp_in, Jm_in, dθphase_in, θphaseL_in, θphaseR_in, prefactor_in = integrand_inclined_sample_cheby(KG_samp, Yin, SH_m2_samp, k, -2)
        integralp_in = levin_1d_integral_local_phase(Jp_in, dθphase_in, θphase)
        integralm_in = levin_1d_integral_local_phase(Jm_in, -dθphase_in, -θphase)
        integral_in = (integralp_in + integralm_in) * prefactor_in
        Dict(
            "Amplitude" => integral_in,
            "omega" => omega,
            "EnergyFlux" => abs2(integral_in)/(4.0pi*omega^2),
            "AngularMomentumFlux" => m * abs2(integral_in) / (4.0pi * omega^3),
            "CarterConstantFlux" => abs2(integral_in) * (carter_factor + k * ϒθ) / (2.0pi*omega^3),
            "Trajectory" => KG,
            "YSolution" => Yin_soln,
            "SWSH" => SH_m2
        )
    else
        error("Spin weight s must be either 2 or -2.")
    end
    return result
end

"""
    convolution_integral_trapezoidal_isem(a, p, e, x, s, l, m, n, k; N = 256, K = 64, Nmax = 2^14, Kmax = 2^12,
        tol = 1e-8, sample_tol = 1e-3, max_flux = 1.0, mode_abs_floor = 1e-16,
        threaded_sampling = false, cache = nothing, trajectory = nothing, geometry_owner = nothing)

Flux of the (s, l, m, n, k) mode of the bound Kerr geodesic (a, p, e, x) using the ISEM radial solution and
trapezoidal quadrature refined from (N, K) up to (Nmax, Kmax). Dispatches to the circular-equatorial, inclined,
eccentric or generic routine. Returns a `Dict` with "Amplitude", "omega", "EnergyFlux", "AngularMomentumFlux",
"CarterConstantFlux", "Trajectory", "YSolution" and "SWSH", plus sampling diagnostics for the sampled routines.
`cache`, `trajectory` and `geometry_owner` let a submission reuse a mode cache, a precomputed orbit and shared
orbit geometry across modes.
"""
function convolution_integral_trapezoidal_isem(a, p, e, x, s, l, m, n, k; N = 256, K = 64, Nmax::Int = 2^14, Kmax::Int = 2^12, tol = 1e-8, sample_tol::Float64 = 1e-3, max_flux = 1.0, mode_abs_floor::Float64 = 1e-16, threaded_sampling::Bool = false, cache=nothing, trajectory=nothing, geometry_owner=nothing)
    route = _submission_public_route(a, p, e, x, cache, trajectory, geometry_owner)
    KG = route.KG
    if m == 0 && n == 0 && k == 0
        return Dict("Amplitude" => 0.0 + 0.0im, "omega" => 0.0, "EnergyFlux" => 0.0, "AngularMomentumFlux" => 0.0, "CarterConstantFlux" => 0.0, "Trajectory" => KG, "YSolution" => nothing, "SWSH" => nothing)
    end
    shape = kerr_geo_orbit_shape(e, x)
    if shape === :circular
        if n != 0 || k != 0
            return Dict("Amplitude" => 0.0 + 0.0im, "omega" => nothing, "EnergyFlux" => 0.0, "AngularMomentumFlux" => 0.0, "CarterConstantFlux" => 0.0, "Trajectory" => KG, "YSolution" => nothing, "SWSH" => nothing)
        end
        return convolution_integral_circular_equatorial_isem(a, p, s, l, m; x, trajectory=isequal(e, 0.0) ? KG : nothing)
    elseif shape === :inclined
        if n != 0
            return Dict("Amplitude" => 0.0 + 0.0im, "omega" => nothing, "EnergyFlux" => 0.0, "AngularMomentumFlux" => 0.0, "CarterConstantFlux" => 0.0, "Trajectory" => KG, "YSolution" => nothing, "SWSH" => nothing)
        end
        # For 0 < |e| <= 1e-12 the orbit is rebuilt with e = 0; sharing the submission geometry
        # built for the raw e would use a different trajectory. Exact e = 0 shares the geometry.
        if !isequal(e, 0.0)
            return convolution_integral_inclined_trapezoidal_isem(a, p, x, s, l, m, k, K;
                Kmax=Kmax, tol=tol, sample_tol=sample_tol, max_flux=max_flux,
                mode_abs_floor=mode_abs_floor,
                threaded_sampling=threaded_sampling)
        end
        master = route.master
        master === nothing && (master = kerr_geo_inclined_sample_dense(KG, x, Kmax))
        return convolution_integral_inclined_trapezoidal_isem(master, s, l, m, k, K; Kmax = Kmax, tol = tol, sample_tol = sample_tol, max_flux = max_flux, mode_abs_floor = mode_abs_floor, threaded_sampling = threaded_sampling, cache=route.cache)
    elseif shape === :eccentric
        if k != 0
            return Dict("Amplitude" => 0.0 + 0.0im, "omega" => nothing, "EnergyFlux" => 0.0, "AngularMomentumFlux" => 0.0, "CarterConstantFlux" => 0.0, "Trajectory" => KG, "YSolution" => nothing, "SWSH" => nothing)
        end
        master = route.master
        master === nothing && (master = kerr_geo_eccentric_sample_dense(KG, Nmax))
        return convolution_integral_eccentric_trapezoidal_isem(master,
            s, l, m, n, N; Nmax = Nmax, tol = tol,
            sample_tol = sample_tol, max_flux = max_flux,
            mode_abs_floor = mode_abs_floor,
            threaded_sampling = threaded_sampling, cache=route.cache)
    else
        master = route.master
        master === nothing && (master = GridSampling.kerr_geo_generic_sample_dense(KG, Nmax, Kmax))
        return generic_mode_flux_from_master(master, s, l, m, n, k;
            N0 = N, K0 = K, Nmax = Nmax, Kmax = Kmax, tol = tol,
            sample_tol = sample_tol, max_flux = max_flux,
            mode_abs_floor = mode_abs_floor,
            threaded_sampling = threaded_sampling, cache=route.cache)
    end
end

"""
    convolution_integral_levin_isem(a, p, e, x, s, l, m, n, k; N = 256, K = 32, Nmax = DEFAULT_LEVIN_NMAX,
        Kmax = DEFAULT_LEVIN_KMAX, tol = 1e-8, sample_tol = 1e-3, max_flux = 1.0, mode_abs_floor = 1e-16, threaded_sampling = false, adaptive_local_n, adaptive_min_depth,
        adaptive_max_depth = 8, adaptive_tol_max, cache = nothing, trajectory = nothing, geometry_owner = nothing)

Flux of the (s, l, m, n, k) mode of the bound Kerr geodesic (a, p, e, x) using the ISEM radial solution and Levin
quadrature (adaptive segment refinement by default for the eccentric and generic routines). Dispatches to the
circular-equatorial, inclined, eccentric or generic routine and returns a `Dict` with the same flux entries as
`convolution_integral_trapezoidal_isem`, plus quadrature diagnostics where applicable. `cache`, `trajectory` and
`geometry_owner` let a submission reuse a mode cache, a precomputed orbit and shared orbit geometry across modes.
"""
function convolution_integral_levin_isem(a, p, e, x, s, l, m, n, k;
        N = 256,
        K = 32,
        Nmax::Int = DEFAULT_LEVIN_NMAX,
        Kmax::Int = DEFAULT_LEVIN_KMAX,
        tol = 1e-8,
        sample_tol::Float64 = 1e-3,
        max_flux = 1.0,
        mode_abs_floor::Float64 = 1e-16,
        threaded_sampling::Bool = false,
        adaptive_local_n::Int = DEFAULT_ADAPTIVE_LEVIN_LOCAL_N,
        adaptive_min_depth::Int = DEFAULT_ADAPTIVE_LEVIN_MIN_DEPTH,
        adaptive_max_depth::Int = 8,
        adaptive_tol_max::Float64 = DEFAULT_ADAPTIVE_LEVIN_TOL_MAX,
        cache=nothing, trajectory=nothing, geometry_owner=nothing)
    route = _submission_public_route(a, p, e, x, cache, trajectory, geometry_owner)
    KG = route.KG
    if m == 0 && n == 0 && k == 0
        return Dict("Amplitude" => 0.0 + 0.0im, "omega" => 0.0, "EnergyFlux" => 0.0, "AngularMomentumFlux" => 0.0, "CarterConstantFlux" => 0.0, "Trajectory" => KG, "YSolution" => nothing, "SWSH" => nothing)
    end
    shape = kerr_geo_orbit_shape(e, x)
    if shape === :circular
        if n != 0 || k != 0
            return Dict("Amplitude" => 0.0 + 0.0im, "omega" => nothing, "EnergyFlux" => 0.0, "AngularMomentumFlux" => 0.0, "CarterConstantFlux" => 0.0, "Trajectory" => KG, "YSolution" => nothing, "SWSH" => nothing)
        end
        return convolution_integral_circular_equatorial_isem(a, p, s, l, m; x, trajectory=isequal(e, 0.0) ? KG : nothing)
    elseif shape === :inclined
        if n != 0
            return Dict("Amplitude" => 0.0 + 0.0im, "omega" => nothing, "EnergyFlux" => 0.0, "AngularMomentumFlux" => 0.0, "CarterConstantFlux" => 0.0, "Trajectory" => KG, "YSolution" => nothing, "SWSH" => nothing)
        end
        if !isequal(e, 0.0)
            return convolution_integral_inclined_levin_isem(a, p, x, s, l, m, k, K)
        end
        return convolution_integral_inclined_levin_isem(a, p, x, s, l, m, k, K; cache=route.cache, trajectory=KG, geometry_owner=geometry_owner)
    elseif shape === :eccentric
        if k != 0
            return Dict("Amplitude" => 0.0 + 0.0im, "omega" => nothing, "EnergyFlux" => 0.0, "AngularMomentumFlux" => 0.0, "CarterConstantFlux" => 0.0, "Trajectory" => KG, "YSolution" => nothing, "SWSH" => nothing)
        end
        return convolution_integral_eccentric_adaptive_levin_isem(
            route.master === nothing ? KG : route.master, s, l, m, n; tol = tol, tol0 = sample_tol,
            local_n = adaptive_local_n, min_depth = adaptive_min_depth, max_depth = adaptive_max_depth,
            depth_tol_max = adaptive_tol_max, mode_abs_floor = mode_abs_floor,
            threaded_sampling = threaded_sampling, cache=route.cache,
        )
    else
        master = route.master
        master === nothing && (master = GridSampling.kerr_geo_generic_sample_dense(KG, Nmax, Kmax))
        return convolution_integral_generic_levin_isem(master, s, l, m, n, k, N, K; Nmax = Nmax, Kmax = Kmax, tol = tol, sample_tol = sample_tol, max_flux = max_flux, mode_abs_floor = mode_abs_floor, threaded_sampling = threaded_sampling, adaptive_local_r_intervals = adaptive_local_n, adaptive_local_theta_intervals = adaptive_local_n, adaptive_min_depth = adaptive_min_depth, adaptive_max_depth = adaptive_max_depth, adaptive_tol_max = adaptive_tol_max, cache=route.cache)
    end
end

end
