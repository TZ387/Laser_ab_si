# Single Er:YAG pulse split into an array of Gaussian microbeams (fractional treatment), in 3D
using LaserAblation
using GLMakie

tissue = Tissue()  # human skin, paper Table 1

laser = Laser(
    fluence = 0.6,        # Peak fluence of each microbeam [J/cm²]
    duration = 300µs,     # Pulse duration
)

spot = gaussian(50µm)     # Profile of one microbeam: Gaussian with 1/e² radius 50 µm
pitch = 200µm             # Distance between neighbouring microbeams
beam = (x, y) -> sum(spot(x - i * pitch, y - j * pitch) for i in -1:1, j in -1:1)  # 3 × 3 microbeams around the axis

res = run_simulation(tissue, laser;
    beam,
    Lx = 0.08,            # Size of the domain [cm] in x, from -Lx/2 to Lx/2 around the axis,
    Ly = 0.08,            # in y,
    Lz = 60µm,            # and in depth
    nx = 80,              # Number of cells in x (10 µm each); a symmetric array is computed on half of them
    ny = 80,              # in y
    nz = 120,             # and in depth (0.5 µm each)
    t_end = laser.duration + 1ms,   # End of the simulation: 1 ms after the pulse
    dt = 1µs,             # Time step
    T_initial = 36.0,     # Initial temperature [°C]
    probes = [0, (pitch / 2, 0, 0)],   # Surface temperature on the central microbeam and between two microbeams
    snapshots = [300µs],               # Times of the temperature fields
    frames = 100,         # Number of time-lapse frames, for plot_timelapse
    live = false,         # Show the time-lapse during the run
    use_gpu = false,      # Run the time loop on an NVIDIA GPU (needs CUDA); worth it for finer or larger grids
)

println("Peak temperature:         ", round(maximum(res.T_peak), digits = 1), " °C")
println("Coagulation depth:        ", round(coagulation_depth(res) / µm, digits = 1), " µm under a microbeam, ",
        round(coagulation_depth(res; x = pitch / 2) / µm, digits = 1), " µm between two")
res.t_ablation === nothing || println("Ablation starts at ", round(res.t_ablation / µs, digits = 1), " µs")

display(plot_results(res))
display(GLMakie.Screen(), plot_timelapse(res))  # in a new window; plot_timelapse(res; file = "timelapse.mp4") also saves a video
# save_simulation("Example6.h5", res)   # store the results in an HDF5 file
