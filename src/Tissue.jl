"""
    Tissue(; keywords...)

Tissue properties. The defaults are human skin from Majaron et al., Appl. Phys. B 69, 71 (1999), Table 1, plus
properties of water, water vapour and blood; those of blood are from the IT'IS Foundation tissue database. Change any
of them with a keyword, e.g. `Tissue(mu = 2500, sigma_c = 3.0)`; `mu` can also be a function of the temperature [°C].
Units as in MCmatlab, with cm and kg; pressures are in J/cm³, which is MPa. `fieldnames(Tissue)` lists the fields, and
the README describes them.
"""
Base.@kwdef struct Tissue{M}
    w       :: Float64 = 0.70      # Water content (mass fraction)
    mu      :: M       = 3000.0    # Absorption coefficient [1/cm], or a function of the temperature [°C]
    rho     :: Float64 = 1.1e-3    # Average density [kg/cm³]
    k       :: Float64 = 0.42e-2   # Thermal conductivity [W/(cm·K)]
    cs      :: Float64 = 1700.0    # Specific heat of the solid component [J/(kg·K)]
    E1      :: Float64 = 0.5       # Young's modulus below 100 % linear strain [MPa]
    E2      :: Float64 = 48.0      # Young's modulus above 100 % linear strain [MPa]
    nu      :: Float64 = 0.5       # Poisson's ratio
    sigma_c :: Float64 = 3.7       # Ultimate tensile strength [MPa]
    A       :: Float64 = 3.1e98    # Arrhenius frequency factor [1/s]
    Ea      :: Float64 = 6.28e5    # Arrhenius activation energy [J/mol]
    rho_w   :: Float64 = 1e-3      # Density of liquid water [kg/cm³]
    cw      :: Float64 = 4180.0    # Specific heat of liquid water [J/(kg·K)]
    cv      :: Float64 = 1410.0    # Isochoric specific heat of water vapour [J/(kg·K)]
    r       :: Float64 = 462.0     # Specific gas constant of water vapour [J/(kg·K)]
    q0      :: Float64 = 2.257e6   # Latent heat of evaporation at T0 [J/kg]
    p0      :: Float64 = 0.1       # Initial cavity pressure [MPa]
    T0      :: Float64 = 100.0     # Boiling point of water at p0 [°C]
    rho_b   :: Float64 = 1.05e-3   # Density of blood [kg/cm³]
    cb      :: Float64 = 3617.0    # Specific heat of blood [J/(kg·K)]
    Tissue(w, mu, args...) = (μ = mu isa Real ? Float64(mu) : mu; new{typeof(μ)}(w, μ, args...))
end
