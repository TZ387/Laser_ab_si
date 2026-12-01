# Lateral beam profiles: the intensity relative to the peak at the position x, y [m] from the beam axis. Widths are
# radii or half-widths [m], for the Gaussians at 1/e² of the peak. Any other function of x, y with maximum 1 works too.
gaussian(w) = gaussian(w, w)
gaussian(wx, wy) = (x, y) -> exp(-2 * ((x / wx)^2 + (y / wy)^2))  # elliptical, with radii wx and wy
super_gaussian(w, n) = (x, y) -> exp(-2 * (hypot(x, y) / w)^n)    # flat top with soft edges, steeper for larger n; n = 2 is a Gaussian
flat_top(r) = (x, y) -> float(x^2 + y^2 <= r^2)                     # disc of radius r
rectangle(a, b) = (x, y) -> float(abs(x) <= a && abs(y) <= b)       # half-widths a in x and b in y
