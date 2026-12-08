# Single Er:YAG pulse with a beam of finite size, in 3D
using LaserAblation
using GLMakie

tissue = Tissue()  # human skin, paper Table 1

laser = Laser(
    fluence = 0.6,        # Peak fluence, on the beam axis [J/cm²]
    duration = 300µs,     # Pulse duration
)

w = 0.03                       # Beam radius [cm]
beam = super_gaussian(w, 6)    # Beam profile: flat top with soft edges, 1/e² radius w
# beam = gaussian(w)           # Gaussian, 1/e² radius w
# beam = gaussian(w, w / 2)    # elliptical Gaussian, 1/e² radii in x and y
# beam = flat_top(w)           # sharp-edged disc of radius w
# beam = rectangle(w, w / 2)   # rectangle, half-widths in x and y
# beam = (x, y) -> ...         # any function of the position relative to the beam axis, with maximum 1

res = run_simulation(tissue, laser;
    beam,
    Lx = 0.09,            # Size of the domain [cm] in x, from -Lx/2 to Lx/2 around the beam axis,
    Ly = 0.09,            # in y,
    Lz = 80µm,            # and in depth
    nx = 60,              # Number of cells in x (15 µm each); a beam symmetric about x = 0 is computed on half of them
    ny = 60,              # in y
    nz = 160,             # and in depth (0.5 µm each)
    t_end = laser.duration + 2ms,   # End of the simulation: 2 ms after the pulse
    dt = 1µs,             # Time step
    T_initial = 36.0,     # Initial temperature [°C]
    probes = [0, 10µm, (w, 0, 0)],       # Temperature probes: depths on the beam axis or points (x, y, z)
    snapshots = [300µs, 600µs, 1.2ms],   # Times of the temperature fields
    frames = 100,         # Number of time-lapse frames, for plot_timelapse
    live = false,         # Show the time-lapse during the run
    use_gpu = false,      # Run the time loop on an NVIDIA GPU (needs CUDA); worth it for finer or larger grids
)

E = sum(res.fluence) * (res.x[2] - res.x[1]) * (res.y[2] - res.y[1])  # delivered to the domain
println("Pulse energy:             ", round(E * 1e3, digits = 2), " mJ")
println("Peak temperature:         ", round(maximum(res.T_peak), digits = 1), " °C")
println("Coagulation depth:        ", round(coagulation_depth(res) / µm, digits = 1), " µm on the axis, ",
        round(coagulation_depth(res; x = 0.8w) / µm, digits = 1), " µm at x = 0.8 w")
res.t_ablation === nothing || println("Ablation starts at ", round(res.t_ablation / µs, digits = 1), " µs")

display(plot_results(res))
display(GLMakie.Screen(), plot_timelapse(res))  # in a new window; plot_timelapse(res; file = "timelapse.mp4") also saves a video
display(GLMakie.Screen(), plot_slices(res))     # peak temperature; plot_slices(res, 1 .- exp.(-res.Omega); label = "Damage") for the damage
# save_simulation("Example5.h5", res)   # store the results in an HDF5 file
