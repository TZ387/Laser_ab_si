# Single Er:YAG pulse split into an array of Gaussian microbeams (fractional treatment), in 3D
using LaserAblation
using GLMakie

tissue = Tissue()  # human skin, paper Table 1

laser = Laser(
    fluence = 0.6e4,      # Peak fluence of each microbeam [J/m²] (0.6 J/cm²)
    duration = 300e-6,    # Pulse duration [s]
)

spot = gaussian(50e-6)    # Profile of one microbeam: Gaussian with 1/e² radius 50 µm
pitch = 200e-6            # Distance between neighbouring microbeams [m]
beam = (x, y) -> sum(spot(x - i * pitch, y - j * pitch) for i in -1:1, j in -1:1)  # 3 × 3 microbeams around the axis

res = run_simulation(tissue, laser;
    beam,
    x = (0, 0.4e-3),      # Lateral range of the domain [m]; starting at the axis, it holds a quarter of the array
    y = (0, 0.4e-3),
    dx = 10e-6,           # Lateral cell size [m]
    t_end = 1.3e-3,       # End of the simulation [s]: 1 ms after the pulse
    dt = 1e-6,            # Time step [s]
    depth = 60e-6,        # Depth of the domain [m]
    dz = 0.5e-6,          # Cell size in depth [m]
    T_initial = 36.0,     # Initial temperature [°C]
    probes = [0, (pitch / 2, 0, 0)],   # Surface temperature on the central microbeam and between two microbeams [m]
    snapshots = [300e-6],              # Times of the temperature fields [s]
    frames = 100,         # Number of time-lapse frames, for plot_timelapse
    live = false,         # Show the time-lapse during the run
    use_gpu = false,      # Run the time loop on an NVIDIA GPU (needs CUDA); worth it for finer or larger grids
)

println("Peak surface temperature: ", round(res.T_peak[1], digits = 1), " °C")
println("Coagulation depth:        ", round(coagulation_depth(res) * 1e6, digits = 1), " µm under a microbeam, ",
        round(coagulation_depth(res; x = pitch / 2) * 1e6, digits = 1), " µm between two")
res.t_ablation === nothing || println("Ablation starts at ", round(res.t_ablation * 1e6, digits = 1), " µs")

display(plot_results(res))
display(GLMakie.Screen(), plot_timelapse(res))  # in a new window; plot_timelapse(res; file = "timelapse.mp4") also saves a video
