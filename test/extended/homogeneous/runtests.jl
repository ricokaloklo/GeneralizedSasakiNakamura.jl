# Homogeneous radial solutions: GSN_radial / Teukolsky_radial against package-independent references,
# plus invariants on parameter grids. Reference provenance: ../README.md, "Radial amplitudes".
#
# Conventions used below (package source, verified against the references in this file):
# * Teukolsky_radial(..., IN/UP) is normalized to unit Teukolsky transmission (UNIT_TEUKOLSKY_TRANS);
#   incidence/reflection are B_inc, B_ref (IN) and C_up, C_ref (UP), as ratios to the transmission
#   amplitude.
# * Exact conjugation symmetry of the Teukolsky equation on real r (src/ISEM/ISEM.jl
#   _conjugate_teukolsky_radial_function; ComplexFrequency.radial_route comment):
#       R_{s,l,m}(omega; r) = conj R_{s,l,-m}(-conj(omega); r),  lambda -> conj(lambda),
#   so the amplitude ratios map to their complex conjugates.
# * Spin reflection (src/GeneralizedSasakiNakamura.jl, `a < zero(a)` branches):
#       Teukolsky_radial(s,l,m,-a,omega) returns the (s,l,-m,a,omega) solution with mode relabelled,
#   so amplitudes are identical.

if !@isdefined(GSN)
    include(joinpath(@__DIR__, "..", "load_package.jl"))
end
include(joinpath(@__DIR__, "..", "common", "helpers.jl"))
include(data_file("radial_references.jl"))
include(data_file("complex_path_references.jl"))

const D = GSN.ISEM
const CF = GSN.ConversionFactors
const CPA = D.ComplexPathAmplitudes

dominant(x, y) = max(abs(x), abs(y))
branch_symbol(bc) = bc == IN ? :IN : :UP

"Teukolsky amplitude conversion (incidence factor, reflection factor) over the transmission factor."
function conversion_ratios(s, m, a, omega, lambda, bc)
    if bc == IN
        t = CF.Btrans(s, m, a, omega, lambda)
        return CF.Binc(s, m, a, omega, lambda) / t, CF.Bref(s, m, a, omega, lambda) / t
    else
        t = CF.Ctrans(s, m, a, omega, lambda)
        return CF.Cinc(s, m, a, omega, lambda) / t, CF.Cref(s, m, a, omega, lambda) / t
    end
end

const SUPERRADIANT_TOL = 1e-12
is_threshold(a, m, omega) = isreal(omega) && abs(omega - m * a / (2 * kerr_rplus(a))) < SUPERRADIANT_TOL

@testset "homogeneous" begin

# ---------------------------------------------------------------------------------------------------
# 1. Independent references: G1-G10 (strong damping), 24 QNM-root/off-root Float64 points, 39 real and
#    weakly damped validation points (s = -2). 4 amplitudes, lambda and the amplitude Wronskian per point.
#    Tolerances: dominant units, 1e-9 unless the row records a wider class (data/radial_references.jl).
# ---------------------------------------------------------------------------------------------------
@testset "independent references: public Teukolsky_radial" begin
    for p in level_subset(STRONG_DAMPING_POINTS, 6)
        @testset "$(p.id)" begin
            Rin = Teukolsky_radial(p.s, p.l, p.m, p.a, p.omega, IN)
            Rup = Teukolsky_radial(p.s, p.l, p.m, p.a, p.omega, UP)
            values = (teukolsky_ratios(Rin)..., teukolsky_ratios(Rup)...)
            refs = (p.binc, p.bref, p.cup, p.cref)
            scales = (dominant(p.binc, p.bref), dominant(p.binc, p.bref),
                dominant(p.cup, p.cref), dominant(p.cup, p.cref))
            for j in 1:4
                @test all(isfinite, (values[j],))
                @test scaled_err(values[j], refs[j], scales[j]) <= p.tol[j]
                # Non-suppressed amplitudes must also be right relative to themselves.
                if abs(refs[j]) >= 0.1 * scales[j]
                    @test relerr(values[j], refs[j]) <= 10 * p.tol[j]
                end
            end
            @test Rin.normalization_convention == UNIT_TEUKOLSKY_TRANS
            @test Rup.normalization_convention == UNIT_TEUKOLSKY_TRANS
            @test Rin.boundary_condition == IN && Rup.boundary_condition == UP
            # Angular eigenvalue: independent Leaver/spectral value (input lambda error is a few ulp).
            lam_ref = p.lam !== nothing ? p.lam :
                p.E - 2 * p.a * p.m * p.omega + p.a^2 * p.omega^2 - p.s * (p.s + 1)
            @test abs(Rin.mode.lambda - lam_ref) <= 1e-12 * max(1, abs(lam_ref))
            @test isapprox(Rin.mode.lambda, Rup.mode.lambda; rtol=1e-14)
            # Amplitude Wronskian C_up (4ikr+ + 2s kappa) = 2i omega B_inc: first on the references (checks the
            # convention used by these tests), then on the package values.
            if abs(p.binc) > 1e-6 * scales[1] && abs(p.cup) > 1e-6 * scales[3]
                lr, rr = amplitude_wronskian_sides(p.s, p.m, p.a, p.omega, p.binc, p.cup)
                @test abs(lr - rr) <= 1e-12 * max(abs(lr), abs(rr))
                lv, rv = amplitude_wronskian_sides(p.s, p.m, p.a, p.omega, values[1], values[3])
                @test abs(lv - rv) <= 1e-8 * max(abs(lv), abs(rv))
            end
        end
    end
end

# ---------------------------------------------------------------------------------------------------
# 2. The same points through the direct route, with its own error report (amplitude_errors).
#    Coverage rule (from measured errors at these points):
#    * complex omega, non-suppressed amplitude: actual relative error <= 2 x reported
#      (known under-reports x1.12-1.32);
#    * real omega: <= 100 x reported (measured under-reports up to x51 at omega = 1);
#    * incidence at a QNM root (`_at` points, value ~0): reported >= 0.5, i.e. "no digits" is reported.
# ---------------------------------------------------------------------------------------------------
@testset "independent references: direct route and reported errors" begin
    for p in level_subset(STRONG_DAMPING_POINTS, 6), (bi, branch) in ((1, :IN), (2, :UP))
        @testset "$(p.id) $(branch)" begin
            route = D.radial_route(p.s, p.l, p.m, p.a, p.omega, branch)
            R = D.teukolsky_radial_function(route)
            values = teukolsky_ratios(R)
            errors = D.Matching.amplitude_errors(route)
            refs = branch == :IN ? (p.binc, p.bref) : (p.cup, p.cref)
            scale = dominant(refs...)
            @test all(isfinite, errors)   # no Inf reports
            for j in 1:2
                jj = 2 * (bi - 1) + j
                @test scaled_err(values[j], refs[j], scale) <= p.tol[jj]
                actual = relerr(values[j], refs[j])
                suppressed = abs(refs[j]) < 1e-6 * scale
                if endswith(p.id, "_at_f64") && j == 1
                    # at a QNM root the incidence is rounding noise and its reported error must say so: e.g.
                    # Q_a09_m2_n0_at_f64 IN reports 0.87 on the Mac and 0.21 on Windows (T-004)
                    @test errors[j] >= 0.1
                elseif !suppressed
                    factor = isreal(p.omega) ? 100.0 : 2.0
                    @test actual <= factor * errors[j] + 1e-14
                end
            end
        end
    end
end

# ---------------------------------------------------------------------------------------------------
# 3. Independent (id, branch) Teukolsky references on the s = -2..2 grid: amplitudes in dominant units and
#    R(5), R(10) relative. R tolerance class from the measured package error (meas_R5, meas_R10):
#    <= 1e-8 -> 1e-6;  <= 1e-5 -> 1e-4 (R(r) floor at real/weak damping);
#    larger -> @test_broken (R(r) past the dominant/subdominant crossover at strong damping).
# ---------------------------------------------------------------------------------------------------
GRID_BY_ID = Dict(g.id => g for g in GRID_POINTS)
# Amplitude cells with measured errors above 2e-10 (strong damping, a >= 0.9): wider tolerances.
GRID_AMPLITUDE_EXCEPTIONS = Dict((142, "IN") => 2e-8, (178, "UP") => 2e-8, (159, "UP") => 2e-8,
    (72, "IN") => 5e-9, (72, "UP") => 5e-9, (157, "UP") => 5e-9)
TWO_WAVE_CELLS = (12, 22, 32, 52, 62, 82, 92, 108, 122, 138, 152, 168, 178)

# Cell 32 is limited by the accuracy of its matched reflection amplitude.
two_wave_tolerance(id) = id == 32 ? 1e-5 : 1e-7

@testset "independent grid references (896-bit)" begin
    for ref in level_subset(GRID_REFERENCES, 7)
        g = GRID_BY_ID[ref.id]
        bc = ref.branch == "IN" ? IN : UP
        @testset "grid$(ref.id) $(ref.branch) (s=$(g.s), l=$(g.l), m=$(g.m), a=$(g.a), omega=$(g.omega))" begin
            R = Teukolsky_radial(g.s, g.l, g.m, g.a, g.omega, bc)
            inc, refl = teukolsky_ratios(R)
            scale = dominant(ref.incidence, ref.reflection)
            tol = get(GRID_AMPLITUDE_EXCEPTIONS, (ref.id, ref.branch), 1e-9)
            @test scaled_err(inc, ref.incidence, scale) <= tol
            @test scaled_err(refl, ref.reflection, scale) <= tol
            for (rr, refR, meas) in ((5.0, ref.R5, ref.meas_R5), (10.0, ref.R10, ref.meas_R10))
                value = R(rr) / R.transmission_amplitude
                err = relerr(value, refR)
                if ref.branch == "IN" && ref.id in TWO_WAVE_CELLS
                    @test err <= two_wave_tolerance(ref.id)
                elseif isnan(meas) && abs(imag(g.omega)) >= 1
                    # Not measured, and in the strong-damping crossover regime: no class to assert.
                    @test_skip err <= 1e-6
                elseif isnan(meas) || meas <= 1e-8
                    @test err <= 1e-6
                elseif meas <= 1e-5
                    @test err <= 1e-4
                else
                    @test_broken err <= 1e-6   # strong-damping radial crossover
                end
            end
        end
    end
end

# ---------------------------------------------------------------------------------------------------
# 4. Real-axis cells at strong damping: independent lambda (Leaver CF + spectral, dps 160),
#    B_inc / B_ref, and R(r)/B_trans on r in {1.5..20}. R classes as in 3.
# ---------------------------------------------------------------------------------------------------
@testset "independent real-axis cells (cloud)" begin
    for c in level_subset(CLOUD_CELLS, 4)
        @testset "cell$(c.id) $(c.branch)" begin
            bc = c.branch == "IN" ? IN : UP
            R = Teukolsky_radial(c.s, c.l, c.m, c.a, c.omega, bc)
            @test abs(R.mode.lambda - c.lambda) <= 1e-11 * max(1, abs(c.lambda))
            inc, refl = teukolsky_ratios(R)
            scale = dominant(c.binc, c.bref)
            @test scaled_err(inc, c.binc, scale) <= 1e-9
            @test scaled_err(refl, c.bref, scale) <= 1e-9
            for point in c.R
                r_plus = kerr_rplus(c.a)
                point.r > r_plus || continue
                err = relerr(R(point.r) / R.transmission_amplitude, point.R)
                if c.branch == "IN" && c.id in TWO_WAVE_CELLS && point.r >= 4
                    @test err <= two_wave_tolerance(c.id)
                elseif c.branch == "IN" && c.id in (32, 62, 108, 138, 178) && point.r == 3
                    @test err <= two_wave_tolerance(c.id)
                elseif c.branch == "IN" && c.id in (12, 22, 52, 92) && point.r == 3
                    # The horizon series already resolves these inner points.
                    @test err <= 1e-8
                elseif isnan(point.meas)
                    @test_skip err <= 1e-6   # not measured (strong-damping crossover regime)
                elseif point.meas <= 1e-8
                    @test err <= 1e-6
                elseif point.meas <= 1e-5
                    @test err <= 1e-4
                else
                    @test_broken err <= 1e-6   # strong-damping radial crossover
                end
            end
        end
    end
end

# The derivatives were obtained by horizon Frobenius and real-radius Taylor
# continuation. The 256- and 384-bit evaluations round to the same values.
@testset "Two-wave evaluation of strongly damped IN modes" begin
    complex_frequency = D.ComplexFrequency
    derivatives = (
        (12, (165345.96161347796 + 734581.6715394882im, 1.021526187334748e26 - 3.7885957089079135e24im)),
        (52, (297.7886772276532 - 693.4837756564677im, -1.1769585693530836e22 - 7.780225467100065e21im)),
    )
    for (id, derivative_references) in derivatives
        c = only(c for c in CLOUD_CELLS if c.id == id && c.branch == "IN")
        route = D.radial_route(c.s, c.l, c.m, c.a, c.omega, :IN)
        x_solution = GSN_radial(c.s, c.l, c.m, c.a, c.omega, IN; method="ISEM")
        r_solution = Teukolsky_radial(c.s, c.l, c.m, c.a, c.omega, IN; method="ISEM")
        legacy = complex_frequency._with(route; state_evaluator=route.state_evaluator.inner)
        legacy_x = D.gsn_radial_function(legacy)
        legacy_r = D.teukolsky_radial_function(legacy)
        @test teukolsky_ratios(r_solution) == teukolsky_ratios(legacy_r)
        radii = [10.0, 3.0, 4.0]
        rstars = rstar_from_r.(c.a, radii)
        batch_x, batch_dx, _ = x_solution.GSN_solution(rstars)
        @test x_solution.GSN_solution(rstars[2]) == legacy_x.GSN_solution(rstars[2])
        @test r_solution.Teukolsky_solution(3.0) == legacy_r.Teukolsky_solution(3.0)
        for (r, derivative_reference) in zip((4.0, 10.0), derivative_references)
            reference = only(point.R for point in c.R if point.r == r)
            index = findfirst(==(r), radii)
            rstar = rstars[index]
            R, Rp, _, _ = r_solution.Teukolsky_solution(r)
            @test relerr(R, reference) < 1e-9
            @test relerr(Rp, derivative_reference) < 1e-9
            # Check the GSN value and r* derivative with a wide conversion of
            # the reference pair. The Float64 inverse can lose digits for s=-2.
            expected_x, expected_dx = setprecision(BigFloat, 128) do
                matrix = GSN.Solutions.Teukolsky_radial_function_from_Sasaki_Nakamura_function_conversion_matrix(
                    c.s, c.m, BigFloat(c.a), Complex{BigFloat}(c.omega), Complex{BigFloat}(c.lambda), BigFloat(r))
                matrix \ (route.teukolsky_transmission .* [reference, derivative_reference])
            end
            X, dX, _ = x_solution.GSN_solution(rstar)
            @test relerr(X, expected_x) < 1e-8
            @test relerr(dX, expected_dx) < 1e-8
            @test relerr(batch_x[index], X) < 1e-10
            @test relerr(batch_dx[index], dX) < 1e-10
        end
    end
end

@testset "Inward continuation across the complex IN crossover" begin
    c = only(c for c in CLOUD_CELLS if c.id == 32 && c.branch == "IN")
    radial = Teukolsky_radial(c.s, c.l, c.m, c.a, c.omega, IN; method="ISEM")
    # Horizon Frobenius and Taylor continuation agree at 512 and 640 bits.
    # The points span the approach to the crossover and the overlap with the
    # direct infinity series. The matched reflection limits the outer accuracy.
    references = (
        (3.12, -1.9690401090660955e-6 - 3.1176511823307655e-6im, 8.05381701886353e-5 - 1.8330216228945054e-5im, 4e-6),
        (2.7, 0.00034997130461960875 - 0.0006348145863551442im, -0.00828865583618524 + 0.00681490440450035im, 1e-8),
        (3.0, -1.3209308528760184e-5 - 8.512173340068626e-6im, 0.00012425713481355505 + 0.00014704781882836753im, 1e-6),
        (3.4, 0.00011357786815695862 + 1.853371270161088e-5im, 0.001260045896482723 + 0.0007002478915568857im, 4e-6),
        (4.0, -0.06652812504697667 + 0.044593316113665106im, -0.8444411003656438 + 0.20527716021007705im, 4e-6),
    )
    x_state = radial.GSN_solution.GSN_solution
    rstars = [rstar_from_r(c.a, ref[1]) for ref in references]
    batch_x, batch_dx, _ = x_state(rstars)
    for (i, (r, R_ref, Rp_ref, tolerance)) in enumerate(references)
        R, Rp, _, _ = radial.Teukolsky_solution(r)
        @test relerr(R, R_ref) < tolerance
        @test relerr(Rp, Rp_ref) < tolerance
        X_ref, dX_ref = setprecision(BigFloat, 128) do
            matrix = GSN.Solutions.Teukolsky_radial_function_from_Sasaki_Nakamura_function_conversion_matrix(
                c.s, c.m, BigFloat(c.a), Complex{BigFloat}(c.omega), Complex{BigFloat}(c.lambda), BigFloat(r))
            transmission = CF.Btrans(c.s, c.m, BigFloat(c.a), Complex{BigFloat}(c.omega), Complex{BigFloat}(c.lambda))
            matrix \ (transmission .* [R_ref, Rp_ref])
        end
        X, dX, _ = x_state(rstars[i])
        @test relerr(X, X_ref) < 4e-6
        @test relerr(dX, dX_ref) < 4e-6
        @test relerr(batch_x[i], X) < 1e-10
        @test relerr(batch_dx[i], dX) < 1e-10
    end
end

@testset "Horizon continuation for strongly damped UP modes" begin
    a, omega = 0.99, 2.0 - 5.0im
    radial = Teukolsky_radial(-2, 2, 2, a, omega, UP; method="ISEM")
    # Matched reference amplitudes with separate horizon Frobenius and Taylor
    # states, checked at 768 and 896 bits and against the stored outer values.
    references = (
        (1.625, 1.8766291337613285e-8 + 7.165300622005944e-10im,
            2.7092912049576176e-7 - 2.4283878171432665e-7im),
        (1.3553736876935694, 1.958059825550837 + 0.41849088907544646im,
            -222.99098045723358 - 120.95317417159656im),
        (1.3553763984436553, 1.957455441185944 + 0.41816310095237014im,
            -222.9257213202968 - 120.88994617949201im),
        (1.3856804927708946, 0.0470825666398969 - 0.04838577117528024im,
            -6.354960921135759 + 3.524904529203957im),
        (1.75, 3.3261161549707006e-7 + 2.6538446541947103e-6im,
            -1.9276077408980067e-5 + 0.00010654933719802642im),
    )
    x_state = radial.GSN_solution.GSN_solution
    rstars = [rstar_from_r(a, ref[1]) for ref in references]
    batch_x, batch_dx, _ = x_state(rstars)
    for (i, (r, R_ref, Rp_ref)) in enumerate(references)
        R, Rp, _, _ = radial.Teukolsky_solution(r)
        @test relerr(R, R_ref) < 5e-8
        @test relerr(Rp, Rp_ref) < 5e-8
        X_ref, dX_ref = setprecision(BigFloat, 128) do
            a_wide, omega_wide = BigFloat(a), Complex{BigFloat}(omega)
            lambda = Complex{BigFloat}(radial.mode.lambda)
            matrix = GSN.Solutions.Teukolsky_radial_function_from_Sasaki_Nakamura_function_conversion_matrix(
                -2, 2, a_wide, omega_wide, lambda, BigFloat(r))
            transmission = CF.Ctrans(-2, 2, a_wide, omega_wide, lambda)
            matrix \ (transmission .* [R_ref, Rp_ref])
        end
        X, dX, _ = x_state(rstars[i])
        @test relerr(X, X_ref) < 5e-8
        @test relerr(dX, dX_ref) < 5e-8
        @test relerr(batch_x[i], X) < 1e-9
        @test relerr(batch_dx[i], dX) < 1e-9
    end

    spike_radius = 1.3856804927708946
    @test D.ComplexFrequency._teukolsky_horizon_state(radial.Teukolsky_solution.pair_value, spike_radius) === nothing
    ref = only(row for row in GRID_REFERENCES if row.id == 32 && row.branch == "UP")
    @test relerr(radial(5.0), ref.R5) < 1e-11
    @test relerr(radial(10.0), ref.R10) < 1e-11

    # Positive spin weight formerly selected an unconverged series at the same radius.
    plus = Teukolsky_radial(2, 3, 0, a, omega, UP; method="ISEM")
    R, Rp, _, _ = plus.Teukolsky_solution(spike_radius)
    @test relerr(R, -5.895769452361513e10 + 2.0800316304956238e10im) < 1e-4
    @test relerr(Rp, 8.177821057530055e12 + 7.331743351867299e10im) < 1e-4
end

# ---------------------------------------------------------------------------------------------------
# 5. Invariants on the 180-point validation grid (s = -2..2, l = 2..4, a in {0, 1e-4, .3, .7, .9, .99},
#    real omega 0.05..3, complex omega down to Im = -5, both signs of Re omega).
# ---------------------------------------------------------------------------------------------------
function check_radial_invariants(s, l, m, a, omega; wronskian_radii=(4.0, 6.0, 10.0, 20.0))
    threshold = is_threshold(a, m, omega)
    Rin = Teukolsky_radial(s, l, m, a, omega, IN)
    Rup = Teukolsky_radial(s, l, m, a, omega, UP)
    for R in (Rin, Rup)
        @test R.normalization_convention == UNIT_TEUKOLSKY_TRANS
        @test isapprox(R.transmission_amplitude, 1; atol=1e-12)
        @test all(isfinite, (R.incidence_amplitude, R.reflection_amplitude))
        @test isapprox(R.mode.lambda, Rin.mode.lambda; rtol=1e-14)
    end
    binc, bref = teukolsky_ratios(Rin)
    cup, cref = teukolsky_ratios(Rup)
    # GSN <-> Teukolsky amplitude conversion (ConversionFactors) on the separately built GSN function.
    for (R, bc) in ((Rin, IN), (Rup, UP))
        X = GSN_radial(s, l, m, a, omega, bc)
        @test X.method == "ISEM"
        @test X.normalization_convention == UNIT_GSN_TRANS
        @test X.boundary_condition == bc
        @test isapprox(X.mode.lambda, R.mode.lambda; rtol=1e-14)
        fi, fr = conversion_ratios(s, m, a, omega, X.mode.lambda, bc)
        ti, tr = teukolsky_ratios(R)
        scale = dominant(ti, tr)
        @test abs(fi * X.incidence_amplitude / X.transmission_amplitude - ti) <= 1e-10 * scale
        @test abs(fr * X.reflection_amplitude / X.transmission_amplitude - tr) <= 1e-10 * scale
        for rs in (-20.0, 0.0, 30.0)
            @test isfinite(X(rs))
        end
    end
    # Amplitude Wronskian identity (see helpers.jl).
    if !threshold && abs(binc) > 1e-6 * dominant(binc, bref) && abs(cup) > 1e-6 * dominant(cup, cref)
        lhs, rhs = amplitude_wronskian_sides(s, m, a, omega, binc, cup)
        @test abs(lhs - rhs) <= 1e-8 * max(abs(lhs), abs(rhs))
    end
    # Radial Wronskian Delta^(s+1)(Rin Rup' - Rup Rin') = 2 i omega B_inc (unit transmissions), constant in r.
    # Only real or weakly damped omega: R(r) at strong damping is not certified. Tolerance 1e-5: R(r) floor
    # up to 4.5e-7 at real omega (grid id7).
    if !threshold && abs(imag(omega)) <= 0.1
        expected = 2im * omega * binc
        for r in wronskian_radii
            W = radial_wronskian(Rin, Rup, s, a, r) / (Rin.transmission_amplitude * Rup.transmission_amplitude)
            @test abs(W - expected) <= 1e-5 * abs(expected)
        end
    end
    # Conjugation symmetry (m, omega) -> (-m, -conj(omega)): exact for default calls.
    if !threshold && !is_threshold(a, -m, -conj(omega))
        for (R, bc) in ((Rin, IN), (Rup, UP))
            P = Teukolsky_radial(s, l, -m, a, -conj(omega), bc)
            pi_, pr = teukolsky_ratios(P)
            ti, tr = teukolsky_ratios(R)
            scale = dominant(ti, tr)
            # Exact for the direct route; 1e-11 allows the separately evaluated ConversionFactors.
            @test abs(pi_ - conj(ti)) <= 1e-11 * scale
            @test abs(pr - conj(tr)) <= 1e-11 * scale
            @test isapprox(P.mode.lambda, conj(R.mode.lambda); rtol=1e-13)
            if abs(imag(omega)) <= 0.1
                v1 = R(6.0) / R.transmission_amplitude
                v2 = P(6.0) / P.transmission_amplitude
                @test abs(v2 - conj(v1)) <= 1e-10 * abs(v1)
            end
        end
    end
    # Spin reflection (a, m) -> (-a, -m): the same solution, relabelled.
    if a > 0
        for (R, bc) in ((Rin, IN), (Rup, UP))
            N = Teukolsky_radial(s, l, -m, -a, omega, bc)
            @test N.mode.a == -a && N.mode.m == -m
            @test N.incidence_amplitude == R.incidence_amplitude
            @test N.reflection_amplitude == R.reflection_amplitude
        end
    end
    return nothing
end

@testset "invariants on the 180-point grid" begin
    for g in level_subset(GRID_POINTS, 9)
        @testset "grid$(g.id) (s=$(g.s), l=$(g.l), m=$(g.m), a=$(g.a), omega=$(g.omega))" begin
            check_radial_invariants(g.s, g.l, g.m, g.a, g.omega)
        end
    end
end

# ---------------------------------------------------------------------------------------------------
# 6. Cartesian sweep (full level): s = -2..2 x (l, m) x a x omega, invariants only.
# ---------------------------------------------------------------------------------------------------
SWEEP_LM = ((2, 2), (2, -1), (3, 0), (3, 3), (4, -2))
SWEEP_A = (0.0, 0.5, 0.9, 0.99)
SWEEP_OMEGA = (0.1, 0.8, 2.0, 0.6 - 0.2im, 1.5 - 0.8im, -0.4 - 0.3im)

@testset "invariant sweep" begin
    # 600 cases; ~10 radial constructions each. quick: every 29th, full: every 4th, extended: all.
    cases = [(s, l, m, a, w) for s in -2:2 for (l, m) in SWEEP_LM if l >= abs(s)
             for a in SWEEP_A for w in SWEEP_OMEGA]
    stride = GSN_TEST_LEVEL === :quick ? 29 : GSN_TEST_LEVEL === :full ? 4 : 1
    cases = cases[1:stride:end]
    for (s, l, m, a, w) in cases
        @testset "sweep (s=$s, l=$l, m=$m, a=$a, omega=$w)" begin
            check_radial_invariants(s, l, m, a, w; wronskian_radii=(5.0, 12.0))
        end
    end
end

# ---------------------------------------------------------------------------------------------------
# 7. Near-horizon normalization of X_in: X_in(r*) e^{i p r*} -> X_trans as r* -> -inf, p = omega - m Omega_H.
#    At r* = -40, r - r_+ ~ exp(-40 (r_+ - r_-) / (2 r_+)) <= 6e-8 for a <= 0.7; tolerance 1e-4.
# ---------------------------------------------------------------------------------------------------
@testset "IN normalization at the horizon" begin
    for s in (-2, 0, 2), (l, m) in ((2, 2), (3, -1)), a in (0.0, 0.7), w in (0.3, 1.2)
        l >= abs(s) || continue
        X = GSN_radial(s, l, m, a, w, IN)
        p = w - m * a / (2 * kerr_rplus(a))
        rs = -40.0
        @test isapprox(X(rs) * exp(1im * p * rs), X.transmission_amplitude; rtol=1e-4)
    end
end

# ---------------------------------------------------------------------------------------------------
# 8. OUT / DOWN against the IN/UP formulas, and finite solutions. At real omega they are solved directly since
#    0.10, so the check compares two independent solutions: measured 1.3e-12 for (-2, 2, 2, 0.7, 0.5), rtol 1e-11
#    (complex omega: section 8a'' against 256-bit references).
# ---------------------------------------------------------------------------------------------------
@testset "OUT and DOWN boundary conditions" begin
    for (s, l, m, a, w) in ((-2, 2, 2, 0.7, 0.5), (0, 2, 0, 0.9, 0.25))
        rtol = 1e-11
        Xin = GSN_radial(s, l, m, a, w, IN)
        Xup = GSN_radial(s, l, m, a, w, UP)
        Xdown = GSN_radial(s, l, m, a, w, DOWN)
        Xout = GSN_radial(s, l, m, a, w, OUT)
        Bt, Bi, Br = Xin.transmission_amplitude, Xin.incidence_amplitude, Xin.reflection_amplitude
        Ct, Ci, Cr = Xup.transmission_amplitude, Xup.incidence_amplitude, Xup.reflection_amplitude
        @test Xdown.boundary_condition == DOWN && Xout.boundary_condition == OUT
        @test Xdown.transmission_amplitude == 1 && Xout.transmission_amplitude == 1
        @test isapprox(Xdown.incidence_amplitude, Bt / Bi - Br * Cr / (Bi * Ct); rtol)
        @test isapprox(Xdown.reflection_amplitude, -Br * Ci / (Bi * Ct); rtol)
        @test isapprox(Xout.incidence_amplitude, Ct / Ci - Br * Cr / (Bt * Ci); rtol)
        @test isapprox(Xout.reflection_amplitude, -Bi * Cr / (Bt * Ci); rtol)
        for rs in (-10.0, 5.0, 40.0)
            @test isfinite(Xdown(rs)) && isfinite(Xout(rs))
        end
        Rdown = Teukolsky_radial(s, l, m, a, w, DOWN)
        Rout = Teukolsky_radial(s, l, m, a, w, OUT)
        @test Rdown.boundary_condition == DOWN && Rout.boundary_condition == OUT
        @test isfinite(Rdown(8.0)) && isfinite(Rout(8.0))
    end
end

# ---------------------------------------------------------------------------------------------------
# 8a'. OUT and DOWN solved directly at real frequency (0.10): marched from their own end (OUT from the
#      horizon, DOWN from infinity) and matched to the pair of the other end, by ISEM, the ODE methods and
#      the exact-extremal solver. They must agree with the IN + UP combination of the same method.
#      Measured (2026-11-20): ISEM <= 3e-13, linear <= 2.5e-12, Riccati <= 2.3e-10 (X), |a| = 1 <= 2e-13.
# ---------------------------------------------------------------------------------------------------
@testset "OUT and DOWN solved directly" begin
    combined(Xin, Xup, bc) = begin
        Bt, Bi, Br = Xin.transmission_amplitude, Xin.incidence_amplitude, Xin.reflection_amplitude
        Ct, Ci, Cr = Xup.transmission_amplitude, Xup.incidence_amplitude, Xup.reflection_amplitude
        bc == DOWN ?
            (Bt / Bi - Br * Cr / (Bi * Ct), -Br * Ci / (Bi * Ct), rs -> (Xin(rs) - Br / Ct * Xup(rs)) / Bi) :
            (Ct / Ci - Br * Cr / (Bt * Ci), -Bi * Cr / (Bt * Ci), rs -> (Xup(rs) - Cr / Bt * Xin(rs)) / Ci)
    end
    direct(X) = !(X.numerical_GSN_solution isa NamedTuple && haskey(X.numerical_GSN_solution, :fundamental_solutions))
    for (s, l, m, a, w, method, rtol) in (
            (-2, 2, 2, 0.5, 0.3, "ISEM", 1e-11), (2, 3, 1, 0.9, 0.3, "ISEM", 1e-11), (0, 2, 2, 0.0, -0.7, "ISEM", 1e-11),
            (-2, 2, 2, 0.7, 0.3, "linear", 1e-10), (2, 3, 1, 0.7, 0.3, "linear", 1e-10),
            (-2, 2, 2, 0.7, 0.3, "Riccati", 1e-8),
            (2, 2, 2, 1.0, 0.3, "auto", 1e-10), (-2, 3, -1, 1.0, 0.3, "auto", 1e-10))
        Xin = quietly(() -> GSN_radial(s, l, m, a, w, IN; method))
        Xup = quietly(() -> GSN_radial(s, l, m, a, w, UP; method))
        for bc in (DOWN, OUT)
            X = quietly(() -> GSN_radial(s, l, m, a, w, bc; method))
            incidence, reflection, Xc = combined(Xin, Xup, bc)
            @test X.boundary_condition == bc && X.transmission_amplitude == 1
            @test direct(X)
            @test isapprox(X.incidence_amplitude, incidence; rtol)
            @test isapprox(X.reflection_amplitude, reflection; rtol)
            for rs in (-20.0, 0.0, 30.0)
                @test isapprox(X(rs), Xc(rs); rtol=10rtol)
            end
        end
    end
end

# ---------------------------------------------------------------------------------------------------
# 8a''. OUT and DOWN solved directly at complex frequency (two-ray rational route, 0.10), against the IN + UP
#       combination of 256-bit IN and UP solutions (arbitrary-precision route), rounded to binary64; X at r* = 0
#       (DOWN) and r* = -20 (OUT), where neither solution decays far. The direct solution is used only where its own
#       amplitude error estimate is below 1e-10 (ISEM.Matching.COMPLEX_PATH_LOSS_TARGET), hence rtol 1e-10.
#       Measured (2026-11-21): amplitudes <= 6.3e-12, X <= 5.4e-12.
# ---------------------------------------------------------------------------------------------------
@testset "OUT and DOWN solved directly at complex frequency" begin
    direct(X) = !(X.numerical_GSN_solution isa NamedTuple && haskey(X.numerical_GSN_solution, :fundamental_solutions))
    references = (
        ((-2, 3, -1, 0.5, -0.5 - 0.2im), DOWN, -10.104697274233542 - 31.65913639680126im,
            -0.5527831440093058 - 22.963925216230894im, 0.0, -11.891780431894635 - 1.1974481040579958im),
        ((-2, 3, -1, 0.5, -0.5 - 0.2im), OUT, -0.2986780487204966 - 26.141704179800758im,
            -6.1940576664596785 - 2.841823720177228im, -20.0, 0.009313722725102723 + 0.01577329507689442im),
        ((0, 2, 2, 0.0, 0.3 - 0.3im), DOWN, -9.758902662915576 - 15.756037349015854im,
            -11.651572688305354 - 12.725796196321808im, 0.0, 1.414258773972255 - 8.190255807729542im),
        ((0, 2, 2, 0.0, 0.3 - 0.3im), OUT, -9.758902662915576 - 15.756037349015854im,
            -8.00961838327562 - 1.7153470166661953im, -20.0, 0.002380137136585338 + 0.0006925769705820043im),
        ((2, 2, 2, 0.9, 0.1 - 0.02im), DOWN, 149.31146931992956 - 168.60443720138056im,
            44.55063388567382 - 100.68530014369146im, 0.0, -96.78222100673077 + 41.43292971748596im),
        ((2, 2, 2, 0.9, 0.1 - 0.02im), OUT, -126.71675007066918 - 543.7656921500678im,
            -295.56880717447945 + 487.82961850101736im, -20.0, -0.2942105061318409 - 0.603645418418611im),
        ((2, 3, -1, 0.9, 0.7 + 0.2im), DOWN, -0.05316595351631181 + 0.20664911029749614im,
            -0.04459982452621409 + 0.0747309647057942im, 0.0, -0.23021351400661383 - 0.19587420198229988im),
        ((2, 3, -1, 0.9, 0.7 + 0.2im), OUT, 0.1340511553367643 + 0.2625101953655431im,
            0.10468523355488787 + 0.06537599867194573im, -20.0, 7.935634869360414 - 54.037870812071425im),
    )
    for ((s, l, m, a, w), bc, incidence, reflection, rs, value) in references
        X = GSN_radial(s, l, m, a, w, bc)
        @test X.boundary_condition == bc && X.transmission_amplitude == 1
        @test direct(X)
        @test isapprox(X.incidence_amplitude, incidence; rtol=1e-10)
        @test isapprox(X.reflection_amplitude, reflection; rtol=1e-10)
        @test isapprox(X(rs), value; rtol=1e-10)
        R = Teukolsky_radial(s, l, m, a, w, bc)
        @test R.boundary_condition == bc && isfinite(R(8.0))
    end
end

# ---------------------------------------------------------------------------------------------------
# 8b. Superradiant threshold omega = m Omega_H (non-extremal): ISEM builds UP with the logarithmic
#     horizon companion, so the amplitudes are threshold-log connection coefficients. Check the
#     solutions through the Teukolsky Wronskian Delta^(s+1) (R_in R_up' - R_up R_in'), which must be
#     constant in r, down to r_+ + 1e-4.
# ---------------------------------------------------------------------------------------------------
@testset "superradiant threshold" begin
    for (s, l, m, a) in ((-2, 2, 2, 0.7), (-2, 3, 1, 0.9), (2, 2, 2, 0.5))
        w = m * a / (2 * kerr_rplus(a))
        Rin = Teukolsky_radial(s, l, m, a, w, IN)
        Rup = Teukolsky_radial(s, l, m, a, w, UP)
        for R in (Rin, Rup)
            @test R.normalization_convention == UNIT_TEUKOLSKY_TRANS
            @test all(isfinite, (R.transmission_amplitude, R.incidence_amplitude, R.reflection_amplitude))
            @test isfinite(R(8.0))
        end
        rp = kerr_rplus(a)
        wronskian(r) = begin
            Ri, dRi = Rin.Teukolsky_solution(r)[1:2]
            Ru, dRu = Rup.Teukolsky_solution(r)[1:2]
            (r^2 - 2r + a^2)^(s + 1) * (Ri * dRu - Ru * dRi)
        end
        reference = wronskian(8.0)
        # Near the horizon the coefficient evaluation error (~1e-12 in dR/dr) grows like
        # 1/(r - r_+); a missing log term would give O(1e-2) or larger.
        for r in (rp + 1e-4, rp + 1e-3, rp + 0.03, 3.0, 30.0)
            tol = r - rp < 0.01 ? 1e-6 : 1e-10
            @test abs(wronskian(r) - reference) <= tol * abs(reference)
        end
    end
end

# ---------------------------------------------------------------------------------------------------
# 9. Exactly static frequency: exact hypergeometric solutions, method "static".
# ---------------------------------------------------------------------------------------------------
@testset "static frequency" begin
    for s in (-2, -1, 0, 1, 2), (l, m) in ((2, 0), (2, 2), (3, -1)), a in (0.0, 0.5, 0.9)
        l >= abs(s) || continue
        for bc in (IN, UP), w in (0.0, -0.0)
            R = Teukolsky_radial(s, l, m, a, w, bc)
            @test R.mode.omega == 0
            @test R.mode.lambda == GSN.SpinWeightedSpheroidalHarmonics.spin_weighted_spherical_eigenvalue(s, l, m)
            X = GSN_radial(s, l, m, a, w, bc)
            @test X.method == "static"
            @test isfinite(R(6.0))
            @test isfinite(X(5.0))
        end
    end
    # Terminating regularized hypergeometric polynomials, including their derivatives.
    for (s, l, coefficient, power) in ((1, 2, 1.5, 3), (2, 3, 3.75, 5)),
        a in (0.0, 0.5, 0.9), r in (3.0, 6.0, 20.0)
        gamma = sqrt(1-a^2)
        R = Teukolsky_radial(s, l, 0, a, 0.0, IN)
        value, derivative = R.Teukolsky_solution(r)
        @test value ≈ coefficient*(r-1)/gamma^power rtol=2e-13
        @test derivative ≈ coefficient/gamma^power rtol=2e-13
    end
end

# ---------------------------------------------------------------------------------------------------
# 10. Exact-extremal Kerr (a = +-1): finite ISEM solutions; synchronous omega = m Omega_H = m/2 is a
#     branch point and must raise DomainError (src/Homogeneous/ExtremalRadial.jl _require_nonsynchronous).
# ---------------------------------------------------------------------------------------------------
@testset "exact extremal" begin
    X = GSN_radial(-2, 2, 2, 1.0, 0.3, IN, -40.0, 60.0; method="ISEM", tolerance=1.0e-10)
    @test X.method == "ISEM"
    @test all(isfinite, X.GSN_solution(0.0))
    for (s, l, m, w) in ((-2, 2, 2, 0.3), (-2, 2, 1, 0.8), (0, 2, 0, 0.5), (2, 3, 3, 1.0))
        for bc in (IN, UP)
            Xe = GSN_radial(s, l, m, 1.0, w, bc)
            @test Xe.method == "ISEM"
            @test all(isfinite, (Xe.transmission_amplitude, Xe.incidence_amplitude))
            @test isfinite(Xe(0.0))
            Re = Teukolsky_radial(s, l, m, 1.0, w, bc)
            @test isfinite(Re(5.0))
        end
    end
    for (m, w) in ((1, 0.5), (2, 1.0), (3, 1.5))
        @test_throws DomainError GSN_radial(-2, 3, m, 1.0, w, IN; method="ISEM")
        @test_throws DomainError GSN_radial(-2, 3, m, 1.0, w, UP)
    end
    @test r_from_rstar(-1.0, rstar_from_r(-1.0, 2.0)) ≈ 2.0
    @test r_from_rstar(1.0, rstar_from_r(1.0, 3.5)) ≈ 3.5
end

# ---------------------------------------------------------------------------------------------------
# 10b. Exact-extremal horizon in binary64: closed-form leading amplitudes N_in, N_out (against the Richardson limit
#      of the Teukolsky-converted branch, at 384 bits for |delta| = 0.3 and 512 bits at h = 1e-14 |delta| for small
#      detuning), the GSN horizon recurrence against itself at 256 bits (same rounded r), W[X_in, X_out]/eta = alpha/eta(1),
#      Taylor1 over Complex{Dual}, and no default-precision BigFloat in the default a = +-1 solves (results unchanged
#      at an 8-bit default; this does not see explicit setprecision blocks, which the source and allocation audit
#      under dev/ checks).
# ---------------------------------------------------------------------------------------------------
@testset "exact extremal horizon in binary64" begin
    ER = GSN.ExtremalRadial
    for sigma in (1.0, -1.0), s in -2:2
        (sigma < 0 && abs(s) == 2) && continue
        m = 2; w = (sigma * m + 0.3) / 2
        lam = GSN.SpinWeightedSpheroidalHarmonics.spin_weighted_spheroidal_eigenvalue(s, 2, m, sigma * w)
        for branch in (:ingoing, :outgoing)
            closed = ER.extremal_horizon_closed_normalization(s, m, sigma, w, lam, branch)
            reference = ER.extremal_horizon_normalization(s, m, sigma, w, lam, branch; precision_bits=384).value
            @test abs(closed - reference) <= 1e-13 * abs(reference)
        end
        default = ER.extremal_horizon_normalization(s, m, sigma, w, lam, :ingoing)
        @test default.precision_bits == 53 && default.drift == 0 &&
            default.value == ER.extremal_horizon_closed_normalization(s, m, sigma, w, lam, :ingoing)
    end
    for s in (-2, 2), d in (0.01, 0.001), branch in (:ingoing, :outgoing)
        w = (2 + d) / 2
        lam = GSN.SpinWeightedSpheroidalHarmonics.spin_weighted_spheroidal_eigenvalue(s, 2, 2, w)
        closed = ER.extremal_horizon_closed_normalization(s, 2, 1.0, w, lam, branch)
        reference = setprecision(BigFloat, 512) do
            h = BigFloat(d) * big"1e-14"
            q(h) = ER._normalization_sample(s, 2, big(1.0), Complex{BigFloat}(w), Complex{BigFloat}(lam), h, branch, 48)
            q1, q2, q4 = q(h), q(h / 2), q(h / 4)
            ComplexF64((4(2q4 - q2) - (2q2 - q1)) / 3)
        end
        @test abs(closed - reference) <= 1e-14 * abs(reference)
    end
    for s in (-2, 2), branch in (:ingoing, :outgoing), d in (0.5, 0.05, 0.01, 0.002), lam in (2.0, 50.0, 120.0, 250.0)
        w = (2 + d) / 2
        r = 1 + d / 32
        state = ER.extremal_gsn_horizon_state(s, 2, 1.0, w, lam, r, branch)
        reference = setprecision(BigFloat, 256) do
            ER.extremal_gsn_horizon_state(s, 2, big(1.0), big(w), big(lam), big(r), branch; order=80)
        end
        @test all(abs.(state .- reference) .<= 1e-13 .* abs.(reference))
    end
    for (s, l, m, w) in ((-2, 2, 2, 1.25), (-1, 2, 1, 0.3), (2, 3, 3, 1.0))
        lam = GSN.SpinWeightedSpheroidalHarmonics.spin_weighted_spheroidal_eigenvalue(s, l, m, w)
        alpha = im * (2w - m)
        eta1 = GSN.Transformation.eta(s, m, 1.0, w, lam, 1.0)
        for h in (abs(alpha) / 32, abs(alpha) / 64)
            xin = ER.extremal_gsn_horizon_state(s, m, 1.0, w, lam, 1 + h, :ingoing)
            xout = ER.extremal_gsn_horizon_state(s, m, 1.0, w, lam, 1 + h, :outgoing)
            wronskian = (xin[1] * xout[2] - xout[1] * xin[2]) / GSN.Transformation.eta(s, m, 1.0, w, lam, 1 + h)
            @test wronskian ≈ alpha / eta1 rtol=1e-13
        end
    end
    T = GSN.ExtremalRadial.TaylorSeries
    D = GSN.Transformation.ForwardDiff.Dual{Nothing}
    z = complex(D(0.3, 1.0), D(-0.2, 0.5))
    t = T.Taylor1(typeof(z), 6) + z
    q = (t * t) / (1 + t)
    @test GSN.Transformation.ForwardDiff.value(real(T.getcoeff(q, 0))) ≈ real((0.3 - 0.2im)^2 / (1.3 - 0.2im)) rtol=1e-15
    @test GSN.Transformation.ForwardDiff.partials(real(T.getcoeff(q, 0)))[1] ≈ real((1.0 + 0.5im) * (0.3 - 0.2im) * (2.3 - 0.2im) / (1.3 - 0.2im)^2) rtol=1e-14
    root = sqrt(1 + t)
    @test all(abs(GSN.Transformation.ForwardDiff.value(real(c))) + abs(GSN.Transformation.ForwardDiff.value(imag(c))) <= 1e-15 for c in (root * root - (1 + t)).coeffs)
    calls = (() -> GSN_radial(-2, 2, 2, 1.0, 0.3, IN).incidence_amplitude,
        () -> GSN_radial(2, 3, 3, 1.0, 1.0, UP).incidence_amplitude,
        () -> ER.extremal_complex_path_amplitudes(-2, 2, 1.0, 0.9 - 0.3im,
            GSN.SpinWeightedSpheroidalHarmonics.spin_weighted_spheroidal_eigenvalue(-2, 2, 2, 0.9 - 0.3im)).incidence)
    # Default-precision BigFloat only (an explicit setprecision block would not change the result).
    for f in calls
        value = f()
        @test isfinite(value) && value === setprecision(() -> f(), BigFloat, 8)
    end
end

# ---------------------------------------------------------------------------------------------------
# 10c. Exact-extremal real-frequency solves start inside the region of use of the asymptotic horizon expansion,
#      h = min(0.15, |delta| / max(32, |P_0|)), summed to its smallest term: q = B_ref/B_inc against the
#      a = 1 - 1e-10 ISEM solution (an O(kappa) = 1.4e-5 limit). Before, the start 0.05 |delta|^0.7 with 49 terms
#      was off by 1e-4 at |delta| = 0.1 and by O(1) at 0.01.
# ---------------------------------------------------------------------------------------------------
@testset "exact extremal start against the a = 1 - 1e-10 limit" begin
    for (omega, tolerance) in ((0.7, 1e-8), (0.85, 1e-7), (0.95, 1e-6), (0.995, 5e-5))
        X = GSN_radial(-2, 2, 2, 1.0, omega, IN)
        L = GSN_radial(-2, 2, 2, 1 - 1e-10, omega, IN)
        q = X.reflection_amplitude / X.incidence_amplitude
        qlimit = L.reflection_amplitude / L.incidence_amplitude
        @test abs(q / qlimit - 1) <= tolerance
    end
end

# ---------------------------------------------------------------------------------------------------
# 11. Coordinates: r_from_rstar inverts rstar_from_r; r* is increasing in r.
# ---------------------------------------------------------------------------------------------------
@testset "tortoise coordinate" begin
    for a in (0.0, 0.3, 0.7, 0.9, 0.99, 0.999), r in (1.0001, 1.01, 1.5, 2.0, 3.0, 6.0, 20.0, 1e3, 1e5)
        rp = kerr_rplus(a)
        rr = rp * r + (r > 10 ? r : 0.0)   # points outside the horizon
        rr <= rp && continue
        rs = rstar_from_r(a, rr)
        @test isapprox(r_from_rstar(a, rs), rr; rtol=1e-10)
        @test rstar_from_r(a, rr * 1.001) > rs
    end
end

# ---------------------------------------------------------------------------------------------------
# 12. High frequency: the reflected amplitude from the complex path (ISEM.ComplexPathAmplitudes), standalone and
#     through the route (Matching._complex_path_reflection, taken where the route's |B_ref / B_inc| < 1e-6, or < 1e-2 at
#     horizon exponent r_+ k / kappa < 10), and Y at large r from the two infinity series
#     (RadialFunctions.RstarYSolution). The reflection is compared relative to itself; |dB_ref / B_inc| <= 1e-30 counts as exact (it moves R(r) at r = 1e4 by 1e-14), which is where the
#     Float64 path floor sits for B_ref / B_inc ~ 1e-60 - 1e-74 at omega = 10. Superradiant modes (k <= 0) keep the
#     route's value and are not tested here.
# ---------------------------------------------------------------------------------------------------
complex_path_ratio_ok(q, ref) = abs(q - ref) <= max(1e-8 * abs(ref), 1e-30)
is_superradiant(a, m, omega) = omega <= m * a / (2 * kerr_rplus(a))

@testset "complex path: 896-bit grid, real omega >= 1" begin
    for ref in GRID_REFERENCES
        g = GRID_BY_ID[ref.id]
        (isreal(g.omega) && real(g.omega) >= 1) || continue
        w = real(g.omega)
        bc = ref.branch == "IN" ? IN : UP
        @testset "grid$(ref.id) $(ref.branch)" begin
            R = Teukolsky_radial(g.s, g.l, g.m, g.a, w, bc)
            q_ref = ref.reflection / ref.incidence
            q = R.reflection_amplitude / R.incidence_amplitude
            if D.Matching._complex_path_ratio_small(abs(q_ref), g.m, g.a, w)
                res = CPA.complex_path_amplitudes(g.s, g.m, g.a, w, real(R.mode.lambda), Symbol(ref.branch))
                # 1.7e-9 at grid179 (2, 4, 4, 0.99, 3) IN with the path passing r_- at PASS_HEIGHT (2e-13 at the seed height,
                # which loses high-l and counter-rotating modes entirely); the route's own class below is 1e-8.
                @test abs(res.ratio - q_ref) <= 1e-8 * abs(q_ref)
                @test complex_path_ratio_ok(q, q_ref)
            else
                # Not switched: the matching's own class (section 3: 1e-9 in dominant units).
                @test abs(q - q_ref) <= max(1e-6 * abs(q_ref), 1e-10)
            end
        end
    end
end

@testset "complex path: BigFloat sweep (s = -2..2, a to 0.9999, omega to 20)" begin
    for ref in level_subset(COMPLEX_PATH_REFERENCES, 7)
        is_superradiant(ref.a, ref.m, ref.omega) && continue
        bc = ref.branch === :IN ? IN : UP
        @testset "s=$(ref.s) l=$(ref.l) m=$(ref.m) a=$(ref.a) omega=$(ref.omega) $(ref.branch)" begin
            R = Teukolsky_radial(ref.s, ref.l, ref.m, ref.a, ref.omega, bc)
            q_ref = ref.reflection / ref.incidence
            q = R.reflection_amplitude / R.incidence_amplitude
            @test isapprox(R.incidence_amplitude / R.transmission_amplitude, ref.incidence; rtol=1e-9)
            if D.Matching._complex_path_ratio_small(abs(q_ref), ref.m, ref.a, ref.omega)
                # The regime the route hands to the complex path: the method itself and the route's result.
                res = CPA.complex_path_amplitudes(ref.s, ref.m, ref.a, ref.omega, real(R.mode.lambda), ref.branch)
                @test complex_path_ratio_ok(res.ratio, q_ref)
                @test complex_path_ratio_ok(q, q_ref)
            else
                # Kept from the matching (reflection not small): its own accuracy class.
                @test abs(q - q_ref) <= max(1e-6 * abs(q_ref), 1e-10)
            end
        end
    end
end

# The path is taken only where the matching cancels (estimated reflection loss above COMPLEX_PATH_LOSS_TARGET): at
# high l and low omega the Teukolsky ratio is below COMPLEX_PATH_RATIO through the conversion factors alone, the GSN
# ratio is ~1 and the matched reflection is kept (good to 1.2e-12 against 256 bits at (-2, 6, 0, 0.9, 0.06)).
@testset "complex path: not taken where the matching does not cancel" begin
    route = D.Matching.match_route(D.gsn_coefficients(D.gsn_parameters(-2, 6, 0, 0.9, 0.06)), :IN)
    R = Teukolsky_radial(-2, 6, 0, 0.9, 0.06, IN)
    @test abs(R.reflection_amplitude / R.incidence_amplitude) < D.Matching.COMPLEX_PATH_RATIO
    @test D.Matching.amplitude_errors(route)[2] < D.Matching.COMPLEX_PATH_LOSS_TARGET
    @test !D.Matching._complex_path_switch(route)
    @test D.Matching._complex_path_reflection(route) === route
end

# R of a real-frequency IN solution at large r from the two Teukolsky series at infinity (B_inc R_in + B_ref R_out):
# the conversion from (X, X') left R_in of (-2, 2, 2, 0, 15) wrong by 2e-7 at r = 6 and 3e-5 at r = 20. References:
# the package's 256-bit arbitrary-precision route.
@testset "IN solution at large r from the two infinity series" begin
    R = Teukolsky_radial(-2, 2, 2, 0.0, 15.0, IN)
    for (r, value, derivative) in (
            (6.0, -1.7718229100260645 + 1.577881368372402im, 35.495195199330865 + 39.85766641226379im),
            (20.0, 0.260896781609612 - 1.2703981211043136im, -21.183289547937942 - 4.298841125770251im),
            (100.0, -0.08506339788486916 - 0.29554347010628756im, -4.52280833248401 + 1.3048255042723345im))
        @test R.Teukolsky_solution(r)[1] ≈ value rtol=1e-10
        @test R.Teukolsky_solution(r)[2] ≈ derivative rtol=1e-10
    end
end

@testset "complex path: exact extremal against the a = 1 - 1e-10 limit" begin
    for ref in COMPLEX_PATH_EXTREMAL_LIMITS
        lam = real(Teukolsky_radial(ref.s, ref.l, ref.m, 1.0, ref.omega, IN).mode.lambda)
        res = CPA.complex_path_amplitudes(ref.s, ref.m, 1.0, ref.omega, lam, ref.branch)
        @test abs(res.ratio - ref.ratio) <= 1e-4 * abs(ref.ratio)   # O(kappa) = 1.4e-5 from the limit
    end
    @test_throws DomainError CPA.complex_path_amplitudes(-2, 2, 1.0, 1.0, 0.0, :IN)   # omega = m / 2
end

@testset "complex path: Y at large r" begin
    for ref in COMPLEX_PATH_Y_REFERENCES
        y = Y_radial(-2, ref.l, ref.m, ref.a, ref.omega, IN)
        Y, dY = y.Y_solution(ref.r)
        @test abs(Y - ref.Y) <= 1e-10 * abs(ref.Y)
        @test abs(dY - ref.dY) <= 1e-10 * abs(ref.dY)
    end
end

@testset "complex path: threads" begin
    cases = [(-2, 2, 0.9, 3.0, :IN), (2, 3, 0.5, 4.0, :UP), (0, -2, 0.99, 6.0, :IN), (-1, 4, 0.9999, 2.0, :UP), (1, 1, 0.0, 10.0, :IN)]
    lambdas = [real(Teukolsky_radial(s, max(2, abs(s), abs(m)), m, a, w, IN).mode.lambda) for (s, m, a, w, _) in cases]
    serial = [CPA.complex_path_amplitudes(c[1], c[2], c[3], c[4], lambdas[i], c[5]).ratio for (i, c) in enumerate(cases)]
    parallel = Vector{ComplexF64}(undef, length(cases))
    Threads.@threads for i in eachindex(cases)
        c = cases[i]
        parallel[i] = CPA.complex_path_amplitudes(c[1], c[2], c[3], c[4], lambdas[i], c[5]).ratio
    end
    @test parallel == serial
end

end # homogeneous
