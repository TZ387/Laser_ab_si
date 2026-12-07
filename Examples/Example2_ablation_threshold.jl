# Ablation threshold and the maximum sub-ablative coagulation depth versus pulse duration (paper Figs. 7 and 8)
using LaserAblation
using GLMakie

tissue = Tissue()  # human skin, paper Table 1
durations = [50, 100, 200, 300, 400, 600, 800, 1000, 1200] .* µs  # Pulse durations
grid = (dt = 1µs, Lz = 200µm, nz = 400)   # Time step, depth of the domain, number of cells in depth
use_gpu = false                           # Run the time loop on an NVIDIA GPU (needs CUDA)

F_th = zeros(length(durations))
z_coag = zeros(length(durations))
for (j, τ) in enumerate(durations)
    F_th[j] = ablation_threshold(tissue, Laser(fluence = 0, duration = τ); grid..., use_gpu)
    # Coagulation depth just below the threshold, 5 ms after the pulse
    z_coag[j] = coagulation_depth(run_simulation(tissue, Laser(fluence = 0.999 * F_th[j], duration = τ);
                                                 t_end = τ + 5ms, grid..., use_gpu))
    println(round(Int, τ / µs), " µs: threshold ", round(F_th[j] / (J/cm^2), digits = 3), " J/cm², coagulation depth ",
            round(z_coag[j] / µm, digits = 1), " µm")
end

fig = Figure(size = (1000, 420))
scatterlines!(Axis(fig[1, 1], xlabel = "Pulse duration (µs)", ylabel = "Ablation threshold (J/cm²)"),
              durations ./ µs, F_th ./ (J/cm^2))
scatterlines!(Axis(fig[1, 2], xlabel = "Pulse duration (µs)", ylabel = "Coagulation depth at threshold (µm)"),
              durations ./ µs, z_coag ./ µm)
display(fig)
