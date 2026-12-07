module LaserAblation

export Tissue, Laser, SimulationResult
export run_simulation, ablation_threshold, coagulation_depth, ablation_depth
export cavity_state, ablation_temperature
export gaussian, super_gaussian, flat_top, rectangle
export plot_results, plot_timelapse, plot_slices
export J, mJ, cm, mm, µm, ms, µs, MPa

# Units, for writing values in the usual units, e.g. 0.6J/cm^2 or 300µs; the package works in SI
const J, mJ, MPa = 1.0, 1e-3, 1e6
const cm, mm, µm = 1e-2, 1e-3, 1e-6
const ms, µs = 1e-3, 1e-6

include("Tissue.jl")
include("Cavity.jl")
include("Beam.jl")
include("Solver.jl")
include("Plotting.jl")

end # module LaserAblation
