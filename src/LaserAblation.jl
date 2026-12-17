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

using PrecompileTools: @compile_workload

# Compiles the plots with the package, as otherwise the first ones of a session take about 10 s, during which no
# GLMakie window responds
@compile_workload begin
    res = run_simulation(Tissue(), Laser(fluence = 1.0, duration = 20µs); beam = gaussian(20µm), Lx = 80µm, Ly = 80µm,
                         nx = 4, ny = 4, Lz = 20µm, nz = 20, t_end = 30µs, probes = [0.0], snapshots = [10µs],
                         frames = 2)
    for fig in (plot_results(res), plot_timelapse(res), plot_slices(res))
        try
            Makie.colorbuffer(fig)  # draws it, which needs OpenGL
        catch err
            err isa GLMakie.GLFW.GLFWError || rethrow()
        end
    end
    Makie.cleanup_globals()  # as GLMakie does after its own workload
end

end # module LaserAblation
