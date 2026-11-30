# Ablation threshold and the maximum sub-ablative coagulation depth versus pulse duration (paper Figs. 7 and 8)
using LaserAblation
using GLMakie

tissue = Tissue()  # human skin, paper Table 1
durations = [50, 100, 200, 300, 400, 600, 800, 1000, 1200] .* 1e-6  # Pulse durations [s]
grid = (dt = 1e-6, depth = 200e-6, dz = 0.5e-6)                     # Time step [s], domain depth [m], cell size [m]
use_gpu = false                                                      # Run the time loop on an NVIDIA GPU (needs CUDA)

F_th = zeros(length(durations))
z_coag = zeros(length(durations))
for (j, τ) in enumerate(durations)
    F_th[j] = ablation_threshold(tissue, Laser(fluence = 0, duration = τ); grid..., use_gpu)
    # Coagulation depth just below the threshold, 5 ms after the pulse
    z_coag[j] = coagulation_depth(run_simulation(tissue, Laser(fluence = 0.999 * F_th[j], duration = τ);
                                                 t_end = τ + 5e-3, grid..., use_gpu))
    println(round(Int, τ * 1e6), " µs: threshold ", round(F_th[j] / 1e4, digits = 3), " J/cm², coagulation depth ",
            round(z_coag[j] * 1e6, digits = 1), " µm")
end

fig = Figure(size = (1000, 420))
scatterlines!(Axis(fig[1, 1], xlabel = "Pulse duration (µs)", ylabel = "Ablation threshold (J/cm²)"),
              durations .* 1e6, F_th ./ 1e4)
scatterlines!(Axis(fig[1, 2], xlabel = "Pulse duration (µs)", ylabel = "Coagulation depth at threshold (µm)"),
              durations .* 1e6, z_coag .* 1e6)
display(fig)
