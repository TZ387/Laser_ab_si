# Single Er:YAG pulse on human skin (paper Figs. 4 to 6)
using LaserAblation

tissue = Tissue()  # human skin, paper Table 1; change values with keywords, e.g. Tissue(mu = 250e3, sigma_c = 3e6)

laser = Laser(
    fluence = 0.6e4,      # Fluence [J/m²] (0.6 J/cm²)
    duration = 300e-6,    # Pulse duration [s]
)

res = run_simulation(tissue, laser;
    t_end = 5.3e-3,       # End of the simulation [s]: 5 ms after the pulse
    dt = 1e-6,            # Time step [s]
    Lz = 200e-6,          # Depth of the domain [m]
    nz = 400,             # Number of cells in depth (0.5 µm each)
    T_initial = 36.0,     # Initial temperature [°C]
    probes = [0, 10e-6, 20e-6, 30e-6],               # Depths of the temperature probes [m]
    snapshots = [300e-6, 600e-6, 900e-6, 1200e-6],   # Times of the temperature profiles [s]
    use_gpu = false,      # Run the time loop on an NVIDIA GPU (needs CUDA)
)

println("Ablation temperature:     ", round(ablation_temperature(tissue), digits = 1), " °C")
println("Peak surface temperature: ", round(res.T_peak[1], digits = 1), " °C")
println("Coagulation depth:        ", round(coagulation_depth(res) * 1e6, digits = 1), " µm")
res.t_ablation === nothing || println("Ablation starts at ", round(res.t_ablation * 1e6, digits = 1), " µs")

display(plot_results(res))
