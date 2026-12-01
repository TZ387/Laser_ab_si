# Single Er:YAG pulse with a beam of finite size, in 3D
using LaserAblation
using GLMakie

tissue = Tissue()  # human skin, paper Table 1

laser = Laser(
    fluence = 0.6e4,      # Peak fluence, on the beam axis [J/m²] (0.6 J/cm²)
    duration = 300e-6,    # Pulse duration [s]
)

w = 0.3e-3                     # Beam radius [m]
beam = super_gaussian(w, 6)    # Beam profile: flat top with soft edges, 1/e² radius w
# beam = gaussian(w)           # Gaussian, 1/e² radius w
# beam = gaussian(w, w / 2)    # elliptical Gaussian, 1/e² radii in x and y
# beam = flat_top(w)           # sharp-edged disc of radius w
# beam = rectangle(w, w / 2)   # rectangle, half-widths in x and y
# beam = (x, y) -> ...         # any function of the position relative to the beam axis, with maximum 1
dx = 15e-6                     # Lateral cell size [m]

res = run_simulation(tissue, laser;
    beam,
    x = (0, 0.45e-3),     # Lateral range of the domain [m]; starting at the beam axis, it holds a quarter of the beam
    y = (0, 0.45e-3),     # for a beam that is not symmetric about x = 0 and y = 0, use (-0.45e-3, 0.45e-3) in both
    dx,                   # Lateral cell size [m], set above
    t_end = 2.3e-3,       # End of the simulation [s]: 2 ms after the pulse
    dt = 1e-6,            # Time step [s]
    depth = 80e-6,        # Depth of the domain [m]
    dz = 0.5e-6,          # Cell size in depth [m]
    T_initial = 36.0,     # Initial temperature [°C]
    probes = [0, 10e-6, (w, 0, 0)],          # Temperature probes: depths on the beam axis or points (x, y, z) [m]
    snapshots = [300e-6, 600e-6, 1200e-6],   # Times of the temperature fields [s]
    frames = 100,         # Number of time-lapse frames, for plot_timelapse
    live = false,         # Show the time-lapse during the run
    use_gpu = false,      # Run the time loop on an NVIDIA GPU (needs CUDA); worth it for finer or larger grids
)

E = laser.fluence * sum(beam(x, y) for x in -1e-3:dx:1e-3, y in -1e-3:dx:1e-3) * dx^2  # over a square that holds the beam
println("Pulse energy:             ", round(E * 1e3, digits = 2), " mJ")
println("Peak surface temperature: ", round(res.T_peak[1], digits = 1), " °C")
println("Coagulation depth:        ", round(coagulation_depth(res) * 1e6, digits = 1), " µm on the axis, ",
        round(coagulation_depth(res; x = 0.8w) * 1e6, digits = 1), " µm at x = 0.8 w")
res.t_ablation === nothing || println("Ablation starts at ", round(res.t_ablation * 1e6, digits = 1), " µs")

display(plot_results(res))
display(GLMakie.Screen(), plot_timelapse(res))  # in a new window; plot_timelapse(res; file = "timelapse.mp4") also saves a video
display(GLMakie.Screen(), plot_slices(res))     # peak temperature; plot_slices(res, 1 .- exp.(-res.Omega); label = "Damage") for the damage
