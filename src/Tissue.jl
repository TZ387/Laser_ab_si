# Tissue properties. Defaults are human skin from Majaron et al., Appl. Phys. B 69, 71 (1999), Table 1.
# The water, vapour and blood properties at the end are not given in the paper; those of blood are from the IT'IS
# Foundation tissue database. The absorption coefficient is a number or a function μ(T) of the temperature [°C].
Base.@kwdef struct Tissue{M}
    w       :: Float64 = 0.70      # Water content (mass fraction)
    mu      :: M       = 300e3     # Absorption coefficient [1/m]
    rho     :: Float64 = 1100.0    # Average density [kg/m³]
    k       :: Float64 = 0.42      # Thermal conductivity [W/(m·K)]
    cs      :: Float64 = 1700.0    # Specific heat of the solid component [J/(kg·K)]
    E1      :: Float64 = 0.5e6     # Young's modulus below 100 % linear strain [Pa]
    E2      :: Float64 = 48e6      # Young's modulus above 100 % linear strain [Pa]
    nu      :: Float64 = 0.5       # Poisson's ratio
    sigma_c :: Float64 = 3.7e6     # Ultimate tensile strength [Pa]
    A       :: Float64 = 3.1e98    # Arrhenius frequency factor [1/s]
    Ea      :: Float64 = 6.28e5    # Arrhenius activation energy [J/mol]
    rho_w   :: Float64 = 1000.0    # Density of liquid water [kg/m³]
    cw      :: Float64 = 4180.0    # Specific heat of liquid water [J/(kg·K)]
    cv      :: Float64 = 1410.0    # Isochoric specific heat of water vapour [J/(kg·K)]
    r       :: Float64 = 462.0     # Specific gas constant of water vapour [J/(kg·K)]
    q0      :: Float64 = 2.257e6   # Latent heat of evaporation at T0 [J/kg]
    p0      :: Float64 = 1e5       # Initial cavity pressure [Pa]
    T0      :: Float64 = 100.0     # Boiling point of water at p0 [°C]
    rho_b   :: Float64 = 1050.0    # Density of blood [kg/m³]
    cb      :: Float64 = 3617.0    # Specific heat of blood [J/(kg·K)]
    Tissue(w, mu, args...) = (μ = mu isa Real ? Float64(mu) : mu; new{typeof(μ)}(w, μ, args...))
end
