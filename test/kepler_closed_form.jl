# Closed-form two-body propagation (elliptic) by Lagrange's f and g functions in
# the eccentric-anomaly difference ΔE (Battin, An Introduction to the Mathematics
# and Methods of Astrodynamics, 1999, sec. 4.3). Generic in the number type, so
# ForwardDiff gives the exact STM of the closed-form map.
function kepler_closed_form(x0::AbstractVector, t::Real, μ::Real)
    r0 = SVector(x0[1], x0[2], x0[3])
    v0 = SVector(x0[4], x0[5], x0[6])
    ρ0 = sqrt(sum(abs2, r0))
    a = 1 / (2 / ρ0 - sum(abs2, v0) / μ)
    a > 0 || error("kepler_closed_form: hyperbolic or parabolic state")
    σ0 = (r0' * v0) / sqrt(μ)
    M = sqrt(μ / a^3) * t
    ΔE = M
    for _ in 1:60     # Kepler's equation in ΔE (Battin eq. 4.43)
        F = ΔE + σ0 / sqrt(a) * (1 - cos(ΔE)) - (1 - ρ0 / a) * sin(ΔE) - M
        dF = 1 + σ0 / sqrt(a) * sin(ΔE) - (1 - ρ0 / a) * cos(ΔE)
        δ = F / dF
        ΔE -= δ
        abs(δ) < 1e-16 && break
    end
    r = a + (ρ0 - a) * cos(ΔE) + σ0 * sqrt(a) * sin(ΔE)
    f = 1 - a / ρ0 * (1 - cos(ΔE))
    g = t + sqrt(a^3 / μ) * (sin(ΔE) - ΔE)
    fd = -sqrt(μ * a) / (r * ρ0) * sin(ΔE)
    gd = 1 - a / r * (1 - cos(ΔE))
    return vcat(f * r0 + g * v0, fd * r0 + gd * v0)
end

# state at periapsis of an orbit with a = 1, eccentricity e, inclined by i (μ = 1)
function kepler_periapsis(e::Real; i::Real = 0.3)
    rp = 1 - e
    vp = sqrt((1 + e) / (1 - e))
    return SVector(rp, 0.0, 0.0, 0.0, vp * cos(i), vp * sin(i))
end
