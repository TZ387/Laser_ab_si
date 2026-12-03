# Spots fired one after another, as by a scanner, and a pattern of spots fired together as one pulse, in 3D
using LaserAblation
using GLMakie

tissue = Tissue()  # human skin, paper Table 1

spot = super_gaussian(100e-6, 6)              # Profile of one spot: flat top with soft edges, 1/e² radius 100 µm
at(x0, y0) = (x, y) -> spot(x - x0, y - y0)   # The spot centred at (x0, y0) [m]
row(y0) = (x, y) -> spot(x + 250e-6, y - y0) + spot(x, y - y0) + spot(x - 250e-6, y - y0)  # Three spots in a row at y0
pulse(delay) = Laser(fluence = 0.6e4, duration = 300e-6, delay = delay)  # 0.6 J/cm², 300 µs, starting at delay [s]

beams = [                                     # Each beam is laser => profile; the intensities of all beams add up
    pulse(0.0)    => at(-250e-6, 0),          # A scan: three spots in a row fired one after another, 0.4 ms apart,
    pulse(0.4e-3) => at(0, 0),
    pulse(0.8e-3) => at(250e-6, 0),
    pulse(1.2e-3) => row(300e-6),             # then three spots in the next row fired together, as one pulse
]

res = run_simulation(tissue, beams;
    Lx = 0.9e-3,          # Size of the domain [m] in x, from -Lx/2 to Lx/2,
    Ly = 0.9e-3,          # in y,
    Lz = 80e-6,           # and in depth
    nx = 36,              # Number of cells in x (25 µm each)
    ny = 36,              # in y
    nz = 160,             # and in depth (0.5 µm each)
    t_end = 1.8e-3,       # End of the simulation [s]: 0.3 ms after the last pulse
    dt = 1e-6,            # Time step [s]
    T_initial = 36.0,     # Initial temperature [°C]
    probes = [(-250e-6, 0, 0), (0, 0, 0), (0, 300e-6, 0)],  # Surface temperature on the first two spots of the scan
                                                            # and in the middle of the pattern [m]
    frames = 100,         # Number of time-lapse frames, for plot_timelapse
    live = false,         # Show the time-lapse during the run
    use_gpu = false,      # Run the time loop on an NVIDIA GPU (needs CUDA); worth it for finer or larger grids
)

E = sum(res.fluence) * (res.x[2] - res.x[1]) * (res.y[2] - res.y[1])  # delivered to the domain
println("Delivered energy:         ", round(E * 1e3, digits = 2), " mJ")
println("Peak temperature:         ", round(maximum(res.T_peak), digits = 1), " °C")
println("Coagulation depth:        ", round(coagulation_depth(res; x = -250e-6) * 1e6, digits = 1),
        " µm under the first spot of the scan, ", round(coagulation_depth(res; y = 300e-6) * 1e6, digits = 1),
        " µm in the middle of the pattern")
res.t_ablation === nothing || println("Ablation starts at ", round(res.t_ablation * 1e6, digits = 1), " µs")

display(plot_results(res))
display(GLMakie.Screen(), plot_timelapse(res))  # in a new window; plot_timelapse(res; file = "timelapse.mp4") also saves a video
