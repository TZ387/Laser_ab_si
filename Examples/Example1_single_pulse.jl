# Single Er:YAG pulse on human skin (paper Figs. 4 to 6)
using LaserAblation

tissue = Tissue()  # human skin, paper Table 1; change values with keywords, e.g. Tissue(mu = 2500, sigma_c = 3.0) [1/cm, MPa]

laser = Laser(
    fluence = 0.6,        # Fluence [J/cm²]
    duration = 300µs,     # Pulse duration
)

res = run_simulation(tissue, laser;
    t_end = laser.duration + 5ms,   # End of the simulation: 5 ms after the pulse
    dt = 1µs,             # Time step
    Lz = 200µm,           # Depth of the domain
    nz = 400,             # Number of cells in depth (0.5 µm each)
    T_initial = 36.0,     # Initial temperature [°C]
    probes = [0, 10µm, 20µm, 30µm],             # Depths of the temperature probes
    snapshots = [300µs, 600µs, 900µs, 1.2ms],   # Times of the temperature profiles
    use_gpu = false,      # Run the time loop on an NVIDIA GPU (needs CUDA)
)

println("Ablation temperature:     ", round(ablation_temperature(tissue), digits = 1), " °C")
println("Peak surface temperature: ", round(res.T_peak[1], digits = 1), " °C")
println("Coagulation depth:        ", round(coagulation_depth(res) / µm, digits = 1), " µm")
res.t_ablation === nothing || println("Ablation starts at ", round(res.t_ablation / µs, digits = 1), " µs")

display(plot_results(res))
# save_simulation("Example1.h5", res)   # store the results in an HDF5 file
