# One Er:YAG SMOOTH pulse in the 7 mm dot pattern of a patterned handpiece such as the PS03X, and the heat spreading
# between the dots for 2 s, in 3D. The pattern is that of Kažič et al., J. LA&HA 2023(1): dots 0.85 mm across, which
# cover 25 to 30 % of the spot. It runs for about 3.5 minutes on one CPU thread, and half that on 8 (README, Threads).
using LaserAblation
using GLMakie

tissue = Tissue()  # human skin, paper Table 1

laser = Laser(            # One SMOOTH pulse: a train of micro-pulses
    fluence = 0.6,        # Fluence of each micro-pulse in the dots [J/cm²]: 3.6 J/cm² in all, just below ablation
    duration = 300µs,     # Duration of each micro-pulse
    n_pulses = 6,         # Number of micro-pulses
    rep_rate = 20,        # Repetition rate of the micro-pulses [Hz]: 50 ms apart, over 250 ms
)

dot = flat_top(425µm)     # Profile of one dot: a disc 0.85 mm across
pitch = 1.5mm             # Distance between neighbouring dots, in a hexagonal pattern
centres = [((i + j / 2) * pitch, j * pitch * √3 / 2) for i in -6:6, j in -4:4]  # Centres of the pattern, one on axis
spot = flat_top(3.5mm)    # The 7 mm spot, which holds 19 of the dots
# let gives beam its own dot, centres and spot, which it reads about 100 times faster than the global ones
beam = let dot = dot, centres = centres, spot = spot
    (x, y) -> spot(x, y) * sum(dot(x - x0, y - y0) for (x0, y0) in centres)
end

res = run_simulation(tissue, laser;
    beam,
    Lx = 9mm,             # Size of the domain in x, from -Lx/2 to Lx/2 around the axis,
    Ly = 9mm,             # in y,
    Lz = 1.2mm,           # and in depth, more than the heat reaches by t_end
    nx = 72,              # Number of cells in x (125 µm each); a symmetric pattern is computed on a quarter of them
    ny = 72,              # in y
    nz = 240,             # and in depth (5 µm each: about 4 % lower peaks than finer cells, but a time step of 100 µs)
    t_end = 2.0,          # End of the simulation [s]: 1.75 s after the SMOOTH pulse
    T_initial = 36.0,     # Initial temperature [°C]
    probes = [0, (pitch / 2, 0, 0), (pitch / 2, pitch / 2√3, 0)],  # Surface temperature on the central dot, between two
                                                                    # dots and between three
    snapshots = [250.3ms, 0.5, 1.0, 2.0],  # Times of the temperature fields: the end of the last micro-pulse, and later
    frames = 100,         # Number of time-lapse frames, for plot_timelapse
    live = false,         # Show the time-lapse during the run
    use_gpu = false,      # Run the time loop on an NVIDIA GPU (needs CUDA); worth it for finer or larger grids
)

T_end = round.(res.T_probe[end, :], digits = 1)
println("Peak temperature:         ", round(maximum(res.T_peak), digits = 1), " °C")
println("Coagulation depth:        ", round(coagulation_depth(res) / µm, digits = 1), " µm under a dot, ",
        round(coagulation_depth(res; x = pitch / 2) / µm, digits = 1), " µm between two")
println("Surface temperature at the end: ", T_end[1], " °C on a dot, ", T_end[2], " °C between two, ", T_end[3],
        " °C between three")
res.t_ablation === nothing || println("Ablation starts at ", round(res.t_ablation / µs, digits = 1), " µs")

display(GLMakie.Screen(), plot_results(res))
# The time-lapse in a new window, coloured from 36 to 50 °C to show the heat spreading between the dots, with the peaks
# cut; plot_timelapse(res; file = "timelapse.mp4", colorrange = (36, 50)) also saves a video
display(GLMakie.Screen(), plot_timelapse(res; colorrange = (36, 50)))
# save_simulation("Example6.h5", res)   # store the results in an HDF5 file
