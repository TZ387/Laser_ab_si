module LaserAblation

export Tissue, Laser, SimulationResult
export run_simulation, ablation_threshold, coagulation_depth, ablation_depth
export save_simulation, load_simulation
export cavity_state, ablation_temperature
export gaussian, super_gaussian, flat_top, rectangle
export plot_results, plot_timelapse, plot_slices
export mm, µm, ms, µs

# Units are those of MCmatlab: cm, s, J, W, kg and °C. These write smaller lengths and times, e.g. 200µm or 300µs.
const mm, µm = 0.1, 1e-4
const ms, µs = 1e-3, 1e-6

include("Tissue.jl")
include("Cavity.jl")
include("Beam.jl")
include("Solver.jl")
include("SimulationIO.jl")
include("Plotting.jl")

end # module LaserAblation
