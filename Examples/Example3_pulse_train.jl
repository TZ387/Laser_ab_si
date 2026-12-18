# Train of sub-ablative Er:YAG pulses (paper Figs. 11 and 12)
using LaserAblation
using GLMakie

tissue = Tissue()  # human skin, paper Table 1

laser = Laser(
    fluence = 0.6,        # Fluence of one pulse [J/cm²]
    duration = 300µs,     # Pulse duration
    n_pulses = 10,        # Number of pulses
    rep_rate = 10.0,      # Repetition rate [Hz]
)
t_last = (laser.n_pulses - 1) / laser.rep_rate + laser.duration  # end of the last pulse [s]

res = run_simulation(tissue, laser;
    t_end = t_last + 5ms,    # End of the simulation: 5 ms after the last pulse
    dt = 4µs,                # Time step
    Lz = 800µm,              # Depth of the domain
    nz = 800,                # Number of cells in depth (1 µm each)
    T_initial = 36.0,        # Initial temperature [°C]
    probes = [0, 20µm, 50µm, 100µm],   # Depths of the temperature probes
    snapshots = [t_last],              # Times of the temperature profiles
    record_every = 5,                  # Record the probes every 5 time steps
    use_gpu = false,                   # Run the time loop on an NVIDIA GPU (needs CUDA)
)

println("Peak surface temperature: ", round(res.T_peak[1], digits = 1), " °C")
println("Coagulation depth:        ", round(coagulation_depth(res) / µm, digits = 1), " µm")
res.t_ablation === nothing || println("Ablation starts at ", round(res.t_ablation / ms, digits = 3), " ms")

display(GLMakie.Screen(), plot_results(res))
# save_simulation("Example3.h5", res)   # store the results in an HDF5 file
