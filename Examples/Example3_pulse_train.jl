# Train of sub-ablative Er:YAG pulses (paper Figs. 11 and 12)
using LaserAblation

tissue = Tissue()  # human skin, paper Table 1

laser = Laser(
    fluence = 0.6e4,      # Fluence of one pulse [J/m²] (0.6 J/cm²)
    duration = 300e-6,    # Pulse duration [s]
    n_pulses = 10,        # Number of pulses
    rep_rate = 10.0,      # Repetition rate [Hz]
)
t_last = (laser.n_pulses - 1) / laser.rep_rate + laser.duration  # end of the last pulse [s]

res = run_simulation(tissue, laser;
    t_end = t_last + 5e-3,   # End of the simulation [s]: 5 ms after the last pulse
    dt = 4e-6,               # Time step [s]
    Lz = 800e-6,             # Depth of the domain [m]
    nz = 800,                # Number of cells in depth (1 µm each)
    T_initial = 36.0,        # Initial temperature [°C]
    probes = [0, 20e-6, 50e-6, 100e-6],   # Depths of the temperature probes [m]
    snapshots = [t_last],                 # Times of the temperature profiles [s]
    record_every = 5,                     # Record the probes every 5 time steps
    use_gpu = false,                      # Run the time loop on an NVIDIA GPU (needs CUDA)
)

println("Peak surface temperature: ", round(res.T_peak[1], digits = 1), " °C")
println("Coagulation depth:        ", round(coagulation_depth(res) * 1e6, digits = 1), " µm")
res.t_ablation === nothing || println("Ablation starts at ", round(res.t_ablation * 1e3, digits = 3), " ms")

display(plot_results(res))
