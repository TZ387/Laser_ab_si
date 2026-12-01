# Pulse of any temporal shape, given as a function of time or as a vector of intensities
using LaserAblation

tissue = Tissue()  # human skin, paper Table 1

F = 0.6e4         # Fluence [J/m²] (0.6 J/cm²)
τ = 300e-6        # Pulse duration [s]
dt = 1e-6         # Time step [s]
intensity(t) = t <= τ ? 2F / τ * sin(π * t / τ)^2 : 0.0   # Intensity [W/m²] at time t [s]: a sin² pulse of fluence F

laser = intensity                                                     # as a function of time
# laser = [intensity((n - 0.5) * dt) for n in 1:round(Int, τ / dt)]   # or as a vector: element n from (n - 1)dt to n dt

res = run_simulation(tissue, laser;
    t_end = τ + 5e-3,     # End of the simulation [s]: 5 ms after the pulse
    dt,                   # Time step [s], set above
    Lz = 200e-6,          # Depth of the domain [m]
    nz = 400,             # Number of cells in depth (0.5 µm each)
    T_initial = 36.0,     # Initial temperature [°C]
    probes = [0, 10e-6, 20e-6, 30e-6],               # Depths of the temperature probes [m]
    snapshots = [150e-6, 300e-6, 600e-6, 1200e-6],   # Times of the temperature profiles [s]
    use_gpu = false,      # Run the time loop on an NVIDIA GPU (needs CUDA)
)

println("Peak surface temperature: ", round(res.T_peak[1], digits = 1), " °C")
println("Coagulation depth:        ", round(coagulation_depth(res) * 1e6, digits = 1), " µm")
res.t_ablation === nothing || println("Ablation starts at ", round(res.t_ablation * 1e6, digits = 1), " µs")

# Only the shape of the intensity counts; t_end must cover the pulse (for a vector it defaults to its end)
F_th = ablation_threshold(tissue, laser; t_end = τ, dt, Lz = 200e-6, nz = 400)
println("Ablation threshold:       ", round(F_th / 1e4, digits = 3), " J/cm²")

display(plot_results(res))
