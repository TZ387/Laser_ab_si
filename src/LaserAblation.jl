module LaserAblation

export Tissue, Laser, SimulationResult
export run_simulation, ablation_threshold, coagulation_depth, ablation_depth
export cavity_state, ablation_temperature
export gaussian, super_gaussian, flat_top, rectangle
export plot_results, plot_timelapse, plot_slices

include("Tissue.jl")
include("Cavity.jl")
include("Beam.jl")
include("Solver.jl")
include("Plotting.jl")

end # module LaserAblation
