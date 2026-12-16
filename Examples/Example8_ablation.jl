# Single Er:YAG pulses above the ablation threshold: depths of ablation and coagulation versus fluence, and a 3D
# time-lapse of one pulse
using LaserAblation
using GLMakie

tissue = Tissue()  # human skin, paper Table 1
fluences = [0.5, 0.75, 1, 1.5, 2, 3, 4, 6]   # Fluences of the pulse [J/cm²]
τ = 300µs                                    # Pulse duration
dt = 1µs                                     # Time step
Lz = 300µm                                   # Depth of the domain
nz = 600                                     # Number of cells in depth (0.5 µm each)
use_gpu = false                              # Run the time loop on an NVIDIA GPU (needs CUDA)

# Lowest fluence that ablates: only the pulse duration counts, so the fluence given is ignored
F_th = ablation_threshold(tissue, Laser(fluence = 0, duration = τ); dt, Lz, nz, use_gpu)
println("Ablation threshold: ", round(F_th, digits = 3), " J/cm²")

z_abl = zeros(length(fluences))
z_coag = zeros(length(fluences))
for (j, F) in enumerate(fluences)
    result = run_simulation(tissue, Laser(fluence = F, duration = τ); t_end = τ + 5ms, dt, Lz, nz, use_gpu)
    z_abl[j], z_coag[j] = ablation_depth(result), coagulation_depth(result)  # on the beam axis, both from the surface
    println(F, " J/cm²: ablation depth ", round(z_abl[j] / µm, digits = 1), " µm, coagulation depth ",
            round(z_coag[j] / µm, digits = 1), " µm, of which ", round((z_coag[j] - z_abl[j]) / µm, digits = 1),
            " µm left below the crater")
end

fig = Figure(size = (700, 450))
ax = Axis(fig[1, 1], xlabel = "Fluence (J/cm²)", ylabel = "Depth (µm)")
scatterlines!(ax, fluences, z_abl ./ µm, label = "Ablated")
scatterlines!(ax, fluences, z_coag ./ µm, label = "Coagulated, from the surface")
scatterlines!(ax, fluences, (z_coag .- z_abl) ./ µm, label = "Coagulated, left below the crater")
vlines!(ax, F_th, color = :gray, linestyle = :dash)
axislegend(ax, position = :lt)
display(GLMakie.Screen(), fig)

# Time-lapse of one pulse with a Gaussian beam, in 3D: the crater deepens and widens during the pulse, and the coagulated
# layer below it grows until the tissue cools
w = 200µm                                                 # Beam radius (1/e²)
res = run_simulation(tissue, Laser(fluence = 3.0, duration = τ);  # 3 J/cm² on the beam axis
                     beam = gaussian(w),
                     t_end = τ + 1ms,                     # 1 ms after the pulse, when the coagulation is almost complete
                     dt, Lx = 600µm, Ly = 600µm, Lz = 100µm,  # a shallower domain, so that the heated layer fills the plot
                     nx = 40, ny = 40, nz = 200,          # 15 µm cells across, 0.5 µm in depth
                     frames = 100, use_gpu)
display(GLMakie.Screen(), plot_timelapse(res))  # in a new window; plot_timelapse(res; file = "ablation.mp4") also saves a video
