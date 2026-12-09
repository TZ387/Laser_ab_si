# Lateral beam profiles, for the keyword beam of run_simulation: functions of the position x, y [cm] from the beam axis
# that give the intensity relative to the peak. Any other function of x, y with maximum 1 works too.

"""
    gaussian(w)
    gaussian(wx, wy)

Gaussian beam profile with 1/e² radius `w` [cm], or an elliptical one with the radii `wx` in x and `wy` in y.
"""
gaussian(w) = gaussian(w, w)
gaussian(wx, wy) = (x, y) -> exp(-2 * ((x / wx)^2 + (y / wy)^2))

"""
    super_gaussian(w, n)

Super-Gaussian beam profile with 1/e² radius `w` [cm], `exp(-2(r/w)^n)`: a flat top with soft edges, steeper for larger
`n`.
"""
super_gaussian(w, n) = (x, y) -> exp(-2 * (hypot(x, y) / w)^n)

"""
    flat_top(r)

Flat-top beam profile: a disc of radius `r` [cm] with sharp edges.
"""
flat_top(r) = (x, y) -> float(x^2 + y^2 <= r^2)

"""
    rectangle(a, b)

Flat-top beam profile in the shape of a rectangle with the half-widths `a` in x and `b` in y [cm].
"""
rectangle(a, b) = (x, y) -> float(abs(x) <= a && abs(y) <= b)
