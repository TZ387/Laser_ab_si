# Equation of state of a water-filled spherical cavity in an elastic medium (paper section 1.1).
# Internal functions take the temperature in kelvin; the exported ones take °C.

const T_K = 273.15  # 0 °C in kelvin

boiling_point(m::Tissue) = m.T0 + T_K

latent_heat(m::Tissue, T) = m.q0 - (m.cw - m.cv) * (T - boiling_point(m))  # eq. (6)

# eq. (5), with the latent heat averaged over (T0, T)
function saturation_pressure(m::Tissue, T)
    T0 = boiling_point(m)
    q_avg = m.q0 - (m.cw - m.cv) * (T - T0) / 2
    return m.p0 * exp(q_avg / m.r * (1 / T0 - 1 / T))
end

# Relative cavity volume v = V/V0 and dv/dp, eq. (2) below and eq. (12) above the cross-over volume 4 V0
function relative_volume(m::Tissue, p)
    a1 = (1 + m.nu) / (2 * m.E1)
    p_cross = m.p0 + (cbrt(4) - 1) / a1
    if p < p_cross
        b = 1 + a1 * (p - m.p0)
        return b^3, 3 * a1 * b^2
    end
    a2 = (1 + m.nu) / (2 * m.E2)
    b = 1 + a2 * (p - p_cross)
    return 3 + b^3, 3 * a2 * b^2
end

# Specific heat per unit tissue mass, ΔQ / (ρ S Δz ΔT), from the denominator of eq. (8); inlined, which makes the time
# step faster
@inline function effective_heat_capacity(m::Tissue, T)
    c_solid = (1 - m.w) * m.cs
    T <= boiling_point(m) && return m.w * m.cw + c_solid
    p = saturation_pressure(m, T)
    v, dvdp = relative_volume(m, p)
    q = latent_heat(m, T)
    dpdT = p * q / (m.r * T^2)                                                # eq. (4)
    D = m.r * T * m.rho_w / p - 1
    x = (v - 1) / D                                                           # eq. (3)
    dxdT = dvdp * dpdT / D - (v - 1) * m.r * m.rho_w / p * (1 - T / p * dpdT) / D^2  # eq. (9)
    return m.w * (q * dxdT - (m.cw - m.cv - m.r) * x + m.cw - dpdT / m.rho_w) + c_solid
end

"""
    cavity_state(tissue, T)

Pressure `p` [MPa], relative volume `v` = V/V0 and vapour mass fraction `x` of the water-filled cavities of the tissue
at the temperature `T` [°C], as a named tuple.
"""
function cavity_state(m::Tissue, T)
    TK = T + T_K
    TK <= boiling_point(m) && return (p = m.p0, v = 1.0, x = 0.0)
    p = saturation_pressure(m, TK)
    v, _ = relative_volume(m, p)
    return (p = p, v = v, x = (v - 1) / (m.r * TK * m.rho_w / p - 1))
end

"""
    ablation_temperature(tissue)

Temperature [°C] at which the cavity pressure reaches the tensile strength `sigma_c` and ablation starts. The pressure
peaks at 18.1 MPa, at 591 °C, for the default properties of water; a larger `sigma_c` is an error.
"""
function ablation_temperature(m::Tissue)
    # The pressure of eq. (5) rises with T up to T_max, where dp/dT = 0, and then falls with the averaged latent heat
    T0 = boiling_point(m)
    T_max = m.cw > m.cv ? sqrt(T0 * (T0 + 2m.q0 / (m.cw - m.cv))) : Inf
    lo, hi = T0, min(T_max, T0 + 1000)
    p_max = saturation_pressure(m, hi)
    p_max >= m.sigma_c || error("the cavity pressure never reaches sigma_c = $(m.sigma_c) MPa: it is at most ",
                                "$(round(p_max, sigdigits = 3)) MPa, at $(round(hi - T_K, digits = 1)) °C")
    for _ in 1:100
        mid = (lo + hi) / 2
        saturation_pressure(m, mid) < m.sigma_c ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2 - T_K
end
