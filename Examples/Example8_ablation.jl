# Single Er:YAG pulses above the ablation threshold: depths of ablation and coagulation versus fluence, and a time-lapse
# of one pulse
using LaserAblation
using GLMakie

tissue = Tissue()  # human skin, paper Table 1
fluences = [0.5, 0.75, 1, 1.5, 2, 3, 4, 6] .* 1e4  # Fluences of the pulse [J/m²]
τ = 300e-6                                         # Pulse duration [s]
grid = (dt = 1e-6, Lz = 300e-6, nz = 600)          # Time step [s], depth of the domain [m], number of cells in depth
use_gpu = false                                    # Run the time loop on an NVIDIA GPU (needs CUDA)

F_th = ablation_threshold(tissue, Laser(fluence = 0, duration = τ); grid..., use_gpu)
println("Ablation threshold: ", round(F_th / 1e4, digits = 3), " J/cm²")

z_abl = zeros(length(fluences))
z_coag = zeros(length(fluences))
for (j, F) in enumerate(fluences)
    result = run_simulation(tissue, Laser(fluence = F, duration = τ); t_end = τ + 5e-3, grid..., use_gpu)  # 5 ms after
    z_abl[j], z_coag[j] = ablation_depth(result), coagulation_depth(result)  # on the beam axis, both from the surface
    println(F / 1e4, " J/cm²: ablation depth ", round(z_abl[j] * 1e6, digits = 1), " µm, coagulation depth ",
            round(z_coag[j] * 1e6, digits = 1), " µm, of which ", round((z_coag[j] - z_abl[j]) * 1e6, digits = 1),
            " µm left below the crater")
end

fig = Figure(size = (700, 450))
ax = Axis(fig[1, 1], xlabel = "Fluence (J/cm²)", ylabel = "Depth (µm)")
scatterlines!(ax, fluences ./ 1e4, z_abl .* 1e6, label = "Ablated")
scatterlines!(ax, fluences ./ 1e4, z_coag .* 1e6, label = "Coagulated, from the surface")
scatterlines!(ax, fluences ./ 1e4, (z_coag .- z_abl) .* 1e6, label = "Coagulated, left below the crater")
vlines!(ax, F_th / 1e4, color = :gray, linestyle = :dash)
axislegend(ax, position = :lt)
display(fig)

# Time-lapse of one pulse: the crater deepens during the pulse, and the coagulated layer below it grows until the tissue cools
res = run_simulation(tissue, Laser(fluence = 3e4, duration = τ);  # 3 J/cm²
                     t_end = τ + 1e-3,                             # 1 ms after the pulse, when the coagulation is almost complete
                     dt = grid.dt, Lz = 150e-6, nz = 300,          # a shallower domain, so that the heated layer fills the plot
                     frames = 100, use_gpu)
display(GLMakie.Screen(), plot_timelapse(res))  # in a new window; plot_timelapse(res; file = "ablation.mp4") also saves a video
