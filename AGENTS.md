# AGENTS.md

Instructions for AI coding agents working in this repository.

## Project

`LaserAblation` is a Julia package (Julia ≥ 1.12) for simulating heating and ablation of soft tissue by strongly absorbed mid-infrared laser light, in three dimensions. It implements the one-dimensional thermo-mechanical model of Majaron et al., Appl. Phys. B 69, 71 (1999), extended to 3D for beams of any lateral profile: heat diffusion with Beer's-law absorption, the micro-explosion equation of state of tissue water, Arrhenius thermal damage and the onset of ablation, after which the ablated tissue is removed. The absorption coefficient may depend on the temperature. The model, usage and the comparison with the paper are in [README.md](README.md).

## Layout

- `src/LaserAblation.jl` — top-level module. Includes the source files, defines the unit constants `mm`, `µm`, `ms`, `µs` and exports the public API; a new public function must be exported here. Ends with the precompile workload.
- `src/Tissue.jl` — `Tissue`: tissue and water properties, with defaults from the paper's Table 1.
- `src/Cavity.jl` — equation of state of the water-filled cavity: saturation pressure, relative volume, effective heat capacity, `cavity_state`, `ablation_temperature`.
- `src/Beam.jl` — lateral beam profiles (`gaussian`, `super_gaussian`, `flat_top`, `rectangle`), functions of the position relative to the beam axis.
- `src/Solver.jl` — `Laser`, the fluence delivered per time step by a `Laser` or an intensity function or vector (`delivered_fluence`), `SimulationResult`, the time step and its stability limit (`time_step`), the explicit time stepping on the CPU or a CUDA GPU (`stepped_temperature`, `run_simulation`), `ablation_threshold`, `coagulation_depth`, `ablation_depth`.
- `src/SimulationIO.jl` — `save_simulation` and `load_simulation`: a `SimulationResult` in an HDF5 file, with the datasets named after its fields. A field that HDF5 cannot hold needs a method of `stored` and the conversion back in `load_simulation`.
- `src/Plotting.jl` — `plot_results`, the time-lapse (`plot_timelapse`, and the live view of `run_simulation`) and `plot_slices`, with GLMakie. The 3D views share `slices!`, three orthogonal slices moved by sliders.
- `Examples/` — runnable scripts for end users (see below).
- `test/` — test suite, entry point `runtests.jl`. `test/Project.toml` is part of a Pkg workspace and shares the root `Manifest.toml`.

## Less is more

The codebase is meant to stay lean. Prefer the solution with the least code, as long as it stays readable.

- **New features.** Add only the code the feature needs. No boilerplate, and no options or abstractions for cases that do not exist yet.
- **Existing code.** If you see something that can be written more efficiently and with less code, take the opportunity. Make it its own commit, separate from the task you were given. The repetition between example scripts is the exception (see below).
- **Comments.** Keep them few and short. Comment only what the code does not make obvious; no long explanatory blocks, and no comments that restate the code.

## Examples are deliberately simple

The scripts in `Examples/` are meant for end users to open and change settings in: tissue properties, laser parameters, grid, time step, probes and snapshots. They are kept simple on purpose.

- Keep each example a flat, self-contained script with its values inline and commented.
- Do not refactor them: no shared helper file to remove the repetition between examples, no config files or command-line arguments, no extra abstraction or validation.
- When a change in `src/` alters the public API, update every affected example in the same commit, and change only what the API change requires.

## Git

- Commit locally only. Never push or otherwise write to the remote (no `git push`, no pull requests). The maintainer pushes to GitHub.
- One commit is one specific thing. Do not combine unrelated fixes or changes; split them into separate commits. A single change that touches many files, such as a rename across `src/` and all examples, is still one commit.
- Keep commit messages short. A simple commit gets one short subject line and no body. Add a body only when the change needs explaining, such as a solver or model change.
- Follow the existing history: imperative mood, capitalised, no prefix tags, no trailing full stop. For example, `Provide initial description` or `Add License`.

## Running

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'                          # install dependencies
julia --project=. -e 'using LaserAblation'                                   # check that the package loads
julia --project=. -e 'using Pkg; Pkg.test(julia_args = ["--threads=auto"])'  # run the tests on all threads
julia --project=. --threads auto Examples/Example1_single_pulse.jl           # run an example
```

- `Pkg.test` runs the tests of this workspace without the thread count Julia was started with, so the command above sets it. On one thread `each_cell!` splits nothing, and the tests cannot catch an error in the split.
- Match the testing to the change. Run the full test suite after changes that can affect results, such as to the solver, the equation of state or the tissue defaults; it takes about two minutes, with a GPU. A small mechanical change, such as a rename, a moved constant, a comment or the docs, needs at most a check that the package loads, and no extra verification scripts. There is no CI, and none should be added; the tests are run locally.
- The tests compare the code with exact references (the analytic heat-diffusion solution, energy conservation, the equation of state), not with the paper's figures, which are partly wrong. Keep it that way when adding tests.
- The tests do not run the examples. After a change to the public API or to an example, run the affected examples.
- The first load precompiles GLMakie and CUDA and can take several minutes.
- The examples open GLMakie windows, so they need a display; each runs in a few seconds on the CPU, the 3D ones (Examples 5 and 7) in about 10 s, and Example 6, which follows the heat for 2 s, in about 3.5 minutes on one thread and half that on the 8 threads of a 4-core laptop. To run one without windows, call `GLMakie.activate!(visible = false)` before `include`-ing it.

## Things to know before changing the code

- **README.** The Model section of the README describes exactly what the code computes, step by step, and cites the paper's equation numbers, as do the comments in `src/`. Keep it in sync with any change to the model or the numerics, and update the comparison table when results change.
- **Units.** Those of MCmatlab throughout: cm, s, J, W, kg. So fluences are in J/cm², intensities in W/cm², absorption coefficients in 1/cm, densities in kg/cm³, conductivities in W/(cm·K) and heat transfer coefficients in W/(cm²·K); pressures and moduli are in J/cm³, which is MPa. The exported constants `mm`, `µm`, `ms` and `µs` write shorter lengths and times (`200µm`, `300µs`) and convert results (`z / µm`). Temperatures are in °C at the interface (`Tissue.T0`, `T_initial`, the results, `cavity_state`, `ablation_temperature`) and in kelvin in the internal functions of `src/Cavity.jl` and in the time loop; `T_K` converts.
- **Grid.** As in MCmatlab, a box of `Lx × Ly × Lz` in `nx × ny × nz` cell-centred finite volumes, in arrays indexed `(x, y, z)`: `x` and `y` are centred on the beam axis, exactly symmetric about it, and in depth cell `k` spans `[(k - 1)dz, k dz]` and has its centre at `(k - 1/2)dz`. The default `nx = ny = 1` with `Lx = Ly = 0` is one column, the 1D model of the paper; the 1D tests run that way. Beer's law is integrated exactly over the depth of each cell, the beam profile is averaged over its lateral extent, and conduction is written as fluxes between cells, so energy is conserved exactly; the energy-conservation tests rely on this. The sides are insulated, and so is the surface unless `h_air > 0`, so a side is a mirror plane: when every beam profile is symmetric about `x = 0` or `y = 0`, an even number of cells is simulated on half of them, and the results are mirrored back (`halve` and `mirror` in `run_simulation`). The symmetric-beam test checks that this gives the result of the whole box.
- **State.** Only `T` and `Omega` are stored per cell, and the number of ablated cells per column; `T_peak` and the absorbed energy `Q` are records that nothing reads back. `absorbed` gives 0 to an ablated cell, so that `Q` stays in it. The cavity pressure, volume and vapour fraction, and the absorption coefficient, are functions of `T` alone and are computed when needed. The ablation check compares `T` with `ablation_temperature`, which relies on the pressure increasing monotonically with `T`. Ablated cells are NaN in `T`, which makes `stepped_temperature` treat them as insulating and `transmission!` as transparent; that check costs a sixth of the step, so it is switched on (`Val(true)`) only once tissue has been ablated.
- **Intensity.** The time loop sees the laser of each beam only through `delivered_fluence(laser, n, dt)`, the fluence delivered in step `n`. A new kind of intensity source needs a method of it, and of `irradiation_end` and `with_fluence` for `ablation_threshold`. The loop stores the results in a `Float64` vector, which keeps the step type-stable when a user's intensity function reads non-constant globals, as in the examples. The lateral beam profiles are evaluated only once, when the grid is set up, so any Julia function works, also on the GPU. Likewise, an absorption coefficient that depends on the temperature is tabulated at setup, and the GPU kernels get the tissue without it. For a constant one, the light absorbed per layer is computed once, as a vector; otherwise `transmission!` recomputes the light passing each cell in every step, which makes the step 60 to 80 % slower, so keep the two paths apart.
- **Time-lapse.** A frame stores the whole temperature field, so that the slices can be moved in the replay, in single precision to save memory: 100 frames of a 10⁶-cell grid take 400 MB. The coagulation depth of each column stands in for the damage integral. The live view (`live = true`) draws each frame from the time loop, which `sleep`s briefly so that the GLMakie window redraws.
- **Responsive windows.** GLMakie runs the render loop of each open window as a task on the main thread, so whatever occupies that thread for long, computing or compiling, freezes every window, also those of earlier examples. `run_simulation` therefore runs on a spawned task, which takes the spare thread that Julia has by default, and calls the inner method with `invokelatest`; otherwise the main thread would infer it, for seconds, for each new beam or intensity function, which every run of an example defines anew. The GPU and the live view stay on the main thread, the live view because GLMakie is not thread-safe. An interrupt reaches only the main thread, which then sets `interrupted` for the loop to stop. Errors of the task are rethrown as they are, as the tests expect. The plots are compiled, and drawn where there is OpenGL, when the package is precompiled, by the workload in `src/LaserAblation.jl`, as the first ones of a session would otherwise take about 10 s on the main thread. It makes precompiling the package about 50 s longer; while changing `src/` often, it can be switched off locally with the preference `precompile_workload = false` of PrecompileTools.
- **Stability.** `run_simulation` checks `dt` against the stability limit for the heat capacity below 100 °C. That is sufficient only while the effective heat capacity above 100 °C is not smaller, which holds for the skin defaults. Without a `dt` it takes 0.9 of the limit, rounded down to two significant digits. This default depends only on the tissue and the grid, not on the laser or `t_end`, so that `ablation_threshold` and `run_simulation` on the same grid use the same step; keep it so.
- **GPU.** `use_gpu = true` runs the time loop on an NVIDIA GPU with CUDA.jl, in double precision like the CPU. Both share the same loop: `run_simulation` passes the array type (`Array` or `CuArray`) to an inner method, which keeps the loop type-stable, and the loop consists only of broadcasts, `map!` and reductions, with `stepped_temperature` broadcast over the cell indices. Keep it that way, as scalar indexing into device arrays fails. The passes over every cell go through `each_cell!` (Threads, below), which on the GPU is one `broadcast!`, or one `map!` when every argument is an array: `map!` updates cells where a broadcast would iterate slowly over the 1 × 1 × nz arrays of a 1D run on the CPU. Its function must not capture a device array, which CUDA cannot compile, so arrays go to a broadcast whole in a 1-tuple, which on the CPU is faster than a `Ref`. `stepped_temperature` is `@propagate_inbounds` so that the broadcast drops its bounds checks; without it the CPU step is about 15 % slower. The GPU test compares the GPU with the CPU and is skipped when no usable GPU is present.
- **Threads.** On the CPU, `each_cell!` splits a pass over the cells into chunks of layers, which run as tasks on the threads of the default pool, leaving the main thread to GLMakie. A chunk has at least `min_chunk` cells, so a grid of fewer than 2 `min_chunk` cells, such as a 1D run of up to 1023 layers, stays on one thread, where tasks would cost more than they save. There are up to 4 chunks per thread, as the cells above 100 °C cost several times as much and lie together near the surface. The chunks are layers, not ranges of the linear index, whose cell indices would need an integer division each. Every cell is computed as on one thread, so the results do not depend on the number of threads; keep it so, and do not split a sum, such as the `cumsum!` of `transmission!` along the depth. Tasks spawned in `run_simulation` itself would capture `T`, which the swap reassigns, and box it. `T_peak` and the ablation check stay serial, as they cost too little to gain. The Threads test compares the chunks with one broadcast or `map!`.
- **Dependencies.** `Manifest.toml` belongs in the repository and also covers `test/Project.toml`, and every dependency in `Project.toml` has a `[compat]` entry. Change them only when the task is a dependency change.
