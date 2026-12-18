# Pulse of any temporal shape, given as a function of time or as a vector of intensities
using LaserAblation
using GLMakie

tissue = Tissue()  # human skin, paper Table 1

F = 0.6           # Fluence [J/cm²]
τ = 300µs         # Pulse duration
dt = 1µs          # Time step
Lz = 200µm        # Depth of the domain
nz = 400          # Number of cells in depth (0.5 µm each)
intensity(t) = t <= τ ? 2F / τ * sin(π * t / τ)^2 : 0.0   # Intensity [W/cm²] at time t [s]: a sin² pulse of fluence F

laser = intensity                                                     # as a function of time
# laser = [intensity((n - 0.5) * dt) for n in 1:round(Int, τ / dt)]   # or as a vector: element n from (n - 1)dt to n dt

res = run_simulation(tissue, laser;
    t_end = τ + 5ms,      # End of the simulation: 5 ms after the pulse
    dt, Lz, nz,           # Time step and grid, set above
    T_initial = 36.0,     # Initial temperature [°C]
    probes = [0, 10µm, 20µm, 30µm],             # Depths of the temperature probes
    snapshots = [150µs, 300µs, 600µs, 1.2ms],   # Times of the temperature profiles
    use_gpu = false,      # Run the time loop on an NVIDIA GPU (needs CUDA)
)

println("Peak surface temperature: ", round(res.T_peak[1], digits = 1), " °C")
println("Coagulation depth:        ", round(coagulation_depth(res) / µm, digits = 1), " µm")
res.t_ablation === nothing || println("Ablation starts at ", round(res.t_ablation / µs, digits = 1), " µs")

# Only the shape of the intensity counts; t_end must cover the pulse (for a vector it defaults to its end)
F_th = ablation_threshold(tissue, laser; t_end = τ, dt, Lz, nz)
println("Ablation threshold:       ", round(F_th, digits = 3), " J/cm²")

display(GLMakie.Screen(), plot_results(res))
# save_simulation("Example4.h5", res)   # store the results in an HDF5 file
