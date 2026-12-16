# Ablation threshold and the maximum sub-ablative coagulation depth versus pulse duration (paper Figs. 7 and 8)
using LaserAblation
using GLMakie

tissue = Tissue()  # human skin, paper Table 1
durations = [50, 100, 200, 300, 400, 600, 800, 1000, 1200] .* µs  # Pulse durations
dt = 1µs          # Time step
Lz = 200µm        # Depth of the domain
nz = 400          # Number of cells in depth (0.5 µm each)
use_gpu = false   # Run the time loop on an NVIDIA GPU (needs CUDA)

F_th = zeros(length(durations))
z_coag = zeros(length(durations))
for (j, τ) in enumerate(durations)
    # Lowest fluence that ablates: only the pulse duration counts, so the fluence given is ignored
    F_th[j] = ablation_threshold(tissue, Laser(fluence = 0, duration = τ); dt, Lz, nz, use_gpu)
    # Coagulation depth just below the threshold, 5 ms after the pulse
    z_coag[j] = coagulation_depth(run_simulation(tissue, Laser(fluence = 0.999 * F_th[j], duration = τ);
                                                 t_end = τ + 5ms, dt, Lz, nz, use_gpu))
    println(round(Int, τ / µs), " µs: threshold ", round(F_th[j], digits = 3), " J/cm², coagulation depth ",
            round(z_coag[j] / µm, digits = 1), " µm")
end

fig = Figure(size = (1000, 420))
scatterlines!(Axis(fig[1, 1], xlabel = "Pulse duration (µs)", ylabel = "Ablation threshold (J/cm²)"),
              durations ./ µs, F_th)
scatterlines!(Axis(fig[1, 2], xlabel = "Pulse duration (µs)", ylabel = "Coagulation depth at threshold (µm)"),
              durations ./ µs, z_coag ./ µm)
display(GLMakie.Screen(), fig)
