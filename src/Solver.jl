using CUDA: CUDA, CuArray

const R_gas = 8.314  # Molar gas constant [J/(mol·K)]

"""
    Laser(; fluence, duration, n_pulses = 1, rep_rate = 0.0, delay = 0.0)

A flat-top laser pulse of `fluence` [J/cm²] at the peak of the beam, lasting `duration` [s] and starting at `delay`
[s], or a train of `n_pulses` such pulses at the repetition rate `rep_rate` [Hz].
"""
Base.@kwdef struct Laser
    fluence  :: Float64          # Fluence of one pulse [J/cm²]
    duration :: Float64          # Pulse duration [s]
    n_pulses :: Int     = 1      # Number of pulses
    rep_rate :: Float64 = 0.0    # Repetition rate [Hz], needed when n_pulses > 1
    delay    :: Float64 = 0.0    # Start of the first pulse [s]
    function Laser(fluence, duration, n_pulses, rep_rate, delay)
        duration > 0 || error("a pulse needs a duration above 0")
        n_pulses == 1 || 0 < duration * rep_rate < 1 ||
            error("n_pulses > 1 needs a rep_rate at which the pulses do not overlap")
        return new(fluence, duration, n_pulses, rep_rate, delay)
    end
end

pulse_start(l::Laser, j) = l.delay + (j == 0 ? 0.0 : j / l.rep_rate)  # j = 0, 1, …, n_pulses - 1

# End of the irradiation [s] by a Laser or an intensity vector; an intensity function has none
irradiation_end(l::Laser, _) = pulse_start(l, l.n_pulses - 1) + l.duration
irradiation_end(I::AbstractVector, dt) = length(I) * dt
irradiation_end(_, _) = error("an intensity function needs t_end")

# Fluence [J/cm²] delivered in time step n, from n dt to (n + 1)dt, by a Laser, an intensity vector or an intensity
# function
delivered_fluence(I::AbstractVector, n, dt) = get(I, n + 1, 0.0) * dt  # zero after the end of the vector
delivered_fluence(I, n, dt) = I((n + 0.5) * dt) * dt                    # midpoint rule
function delivered_fluence(l::Laser, n, dt)
    t = n * dt
    last_started(t) = floor(Int, (t - l.delay) * l.rep_rate)  # index of the last pulse started by time t
    overlap = 0.0
    for j in max(0, last_started(t - l.duration)):min(l.n_pulses - 1, last_started(t + dt))
        ts = pulse_start(l, j)
        overlap += max(0.0, min(t + dt, ts + l.duration) - max(t, ts))
    end
    return l.fluence / l.duration * overlap
end

# Time-lapse frame at t [s], with the temperature [°C] in single precision to save memory, the depths [cm] of each
# column and the peak intensity [W/cm²] in the next step
const Frame = @NamedTuple{t::Float64, I0::Float64, T::Array{Float32, 3}, coagulation_depth::Matrix{Float64},
                          ablation_depth::Matrix{Float64}}

"""
    SimulationResult

Result of `run_simulation`: the temperatures [°C] at the probes over time (`t`, `T_probe`), at the snapshots
(`t_snapshot`, `T_snapshot`), at the end (`T`) and their peak (`T_peak`), the damage integral `Omega`, the absorbed
energy `Q`, the `fluence` delivered to each column and its `ablation_depth`, the onset of ablation `t_ablation`, the
time-lapse `frames` and the time step `dt`. Arrays over the box are indexed `[x, y, z]`, with the cell centres in `x`,
`y` and `z` [cm], and ablated tissue is NaN in the temperatures. The README describes each field.
"""
struct SimulationResult
    tissue         :: Tissue
    x              :: Vector{Float64}             # Lateral cell centres [cm]
    y              :: Vector{Float64}
    z              :: Vector{Float64}             # Depths of the cell centres [cm]
    fluence        :: Matrix{Float64}             # Fluence delivered to each column [J/cm²]
    dt             :: Float64                     # Time step [s]
    t              :: Vector{Float64}             # Times of the probe samples [s]
    probes         :: Vector{NTuple{3, Float64}}  # Probe positions (x, y, z) [cm]
    T_probe        :: Matrix{Float64}             # Temperature at the probes [°C], (length(t), length(probes))
    t_snapshot     :: Vector{Float64}             # Times of the snapshots [s]
    T_snapshot     :: Array{Float64, 4}           # Temperature fields [°C], (x, y, z, snapshot)
    frames         :: Vector{Frame}               # Time-lapse frames, equally spaced in time, and at a stop_at_ablation
    T_peak         :: Array{Float64, 3}           # Peak temperature of each cell [°C], also of ablated cells
    T              :: Array{Float64, 3}           # Final temperature [°C], NaN where the tissue has been ablated
    Omega          :: Array{Float64, 3}           # Damage integral, eq. (10), at the end; ablated cells keep theirs
    Q              :: Array{Float64, 3}           # Energy absorbed by each cell [J/cm³]; ablated cells keep theirs
    ablation_depth :: Matrix{Float64}             # Depth of the tissue ablated from each column [cm]
    t_ablation     :: Union{Float64, Nothing}     # Onset of ablation (p ≥ σc)
end

# Temperature of the neighbour (i, j, k) of a cell at Ti, or Ti, which stops the heat flow, when it has been ablated.
# The check costs a sixth of the step, so it is made only once some tissue has been ablated.
Base.@propagate_inbounds neighbour(T, _, i, j, k, ::Val{false}) = T[i, j, k]
Base.@propagate_inbounds neighbour(T, Ti, i, j, k, ::Val{true}) = (Tn = T[i, j, k]; ifelse(isnan(Tn), Ti, Tn))

# Light absorbed per unit fluence and length [1/cm] by cell (i, j, k), which is layer ℓ below the surface: from the
# fraction of the light that passes the bottom of each cell, or, for a constant absorption coefficient, given per layer
# (ℓ ≤ 0 is an ablated cell, which absorbs nothing)
Base.@propagate_inbounds absorbed(passed::AbstractArray{<:Any, 3}, dz, i, j, k, _) =
    ((k > 1 ? passed[i, j, k - 1] : 1.0) - passed[i, j, k]) / dz
Base.@propagate_inbounds absorbed(per_layer::AbstractVector, _, _, _, _, ℓ) = ℓ > 0 ? per_layer[ℓ] : 0.0

# Energy absorbed by cell I by the end of a step [J/cm³]: Q at its start and the first term of ΔQ in stepped_temperature
Base.@propagate_inbounds function absorbed_energy(Q, I, (_, F, s, light, dz, _...))
    i, j, k = Tuple(I)
    return Q + F[i, j] * absorbed(light, dz, i, j, k, k - s[i, j, 1])
end

# Temperature of cell I after one explicit time step, eq. (8), with the fluence F[i, j] entering column (i, j) below
# its s[i, j, 1] ablated cells. Ghost cells equal to the cell insulate the sides, the surface apart from the air, and
# the faces to ablated cells, which stay NaN; at the bottom the gradient is extrapolated.
Base.@propagate_inbounds function stepped_temperature(T, I, (m, F, s, light, dz, g_x, g_y, g_z, g_air, T_air, g_blood,
                                                      T_blood), ablated)
    nx, ny, nz = size(T)
    i, j, k = Tuple(I)
    Ti = T[I]
    ℓ = k - s[i, j, 1]  # layer below the surface, which ablation moves down
    Base.@propagate_inbounds nb(a, b, c) = neighbour(T, Ti, a, b, c, ablated)
    T_up = nb(i, j, max(k - 1, 1))
    T_down = k < nz ? T[i, j, k + 1] : 2Ti - T_up
    ΔQ = F[i, j] * absorbed(light, dz, i, j, k, ℓ) +                         # [J/cm³]
         g_x * (nb(max(i - 1, 1), j, k) - 2Ti + nb(min(i + 1, nx), j, k)) +
         g_y * (nb(i, max(j - 1, 1), k) - 2Ti + nb(i, min(j + 1, ny), k)) +
         g_z * (T_up - 2Ti + T_down) -
         (ℓ == 1 ? g_air * (Ti - T_air) : 0.0) -
         g_blood[k] * (Ti - T_blood)
    return Ti + ΔQ / (m.rho * effective_heat_capacity(m, Ti))
end

const min_chunk = 512  # fewest cells for a task on a CPU thread; fewer take longer to start than to compute

# map! when every argument is an array, which is faster than a broadcast in 1D, and broadcast! otherwise. F and N make
# Julia compile these for each function and its arguments, which it does not do for arguments that it only passes on.
serial!(f::F, dest, args::Vararg{AbstractArray, N}) where {F, N} = map!(f, dest, args...)
serial!(f::F, dest, args::Vararg{Any, N}) where {F, N} = broadcast!(f, dest, args...)

# dest .= f.(args...), whose array arguments have the shape of dest; an array in a 1-tuple goes to f whole, like one in
# a Ref, which would be slower. On the CPU threads, in chunks of layers of at least min_chunk cells, and up to 4 per
# thread to spread the cells above 100 °C, which cost more and lie together at the top.
function each_cell!(f::F, dest::Array, args::Vararg{Any, N}) where {F, N}
    n, nz = length(dest), size(dest, 3)
    chunks = Threads.nthreads() == 1 ? 1 : clamp(n ÷ min_chunk, 1, min(4Threads.nthreads(), nz))
    chunks == 1 && return serial!(f, dest, args...)
    layers(a, ks) = a isa AbstractArray ? view(a, :, :, ks) : a
    @sync for ks in Iterators.partition(1:nz, cld(nz, chunks))
        Threads.@spawn serial!(f, view(dest, :, :, ks), map(a -> layers(a, ks), args)...)
    end
    return dest
end
each_cell!(f::F, dest, args::Vararg{Any, N}) where {F, N} = serial!(f, dest, args...)  # on the GPU

# Fraction of the light passing the bottom of each cell, by Beer's law with μ at the cell's temperature T [K],
# interpolated in μ_table from T_lo in steps of ΔT; ablated cells, NaN, are transparent. τ is work space.
function transmission!(passed, τ, T, μ_table, T_lo, ΔT, dz)
    # The optical depth of each cell, and summed down to its bottom
    each_cell!((T, μ) -> ifelse(isnan(T), 0.0, lookup(μ, (T - T_lo) / ΔT + 1) * dz), τ, T, (μ_table,))
    cumsum!(passed, τ; dims = 3)
    each_cell!(τ -> exp(-τ), passed, passed)
end

# Linear interpolation in the vector v at the fractional index x, constant beyond its ends
function lookup(v, x)
    i = clamp(unsafe_trunc(Int, x), 1, length(v) - 1)
    w = clamp(x - i, 0.0, 1.0)
    return (1 - w) * v[i] + w * v[i + 1]
end

# Centres of n cells across a width L centred on 0, exactly symmetric about 0
centres(L, n) = ((1:n) .- (n + 1) / 2) .* (L / n)

# Cell indices and weights for linear interpolation between the cell centres c, constant beyond the outer ones
function interpolation(c, p)
    n = length(c)
    n == 1 && return ((1, 1.0), (1, 0.0))
    i = clamp(searchsortedlast(c, p), 1, n - 1)
    w = clamp((p - c[i]) / (c[i + 1] - c[i]), 0.0, 1.0)
    return ((i, 1 - w), (i + 1, w))
end

nearest(c, p) = argmin(abs.(c .- p))

# The array A mirrored along dimension dims and joined to it, when on
unfold(A, dims, on) = on ? cat(reverse(A; dims), A; dims) : A

# The results of the whole box from those of the half or quarter simulated, halved in x when hx and in y when hy
mirror(A, hx, hy) = unfold(unfold(A, 1, hx), 2, hy)

# Depth of the tissue ablated from each column [cm], from the number s of ablated cells at its top
ablated_depth(s, dz, hx, hy) = mirror(Array(s)[:, :, 1] .* dz, hx, hy)

# The probe temperatures T_rec recorded at the times t, as a matrix (time, probe)
probe_matrix(t, T_rec) = permutedims(reshape(T_rec, :, length(t)))

# Time step [s], dt or by default 0.9 of the stability limit rounded down to two significant digits, and the
# conductances over it [J/(cm³·K)] of a cell to a neighbour in x, y and z, none with a single cell across, and of the
# surface cell to the air, in series with its upper half. The keywords are those of run_simulation.
function time_step(m::Tissue, dt, lasers; Lz, nz, Lx = 0.0, Ly = 0.0, nx = 1, ny = 1, h_air = 0.0, _...)
    (nx > 1 && Lx <= 0 || ny > 1 && Ly <= 0) && error("nx > 1 needs a width Lx > 0, and ny > 1 a width Ly > 0")
    dz = Lz / nz
    G_x, G_y, G_z = (n > 1 ? m.k / (L / n)^2 : 0.0 for (n, L) in ((nx, Lx), (ny, Ly), (nz, Lz)))  # per unit time
    G_air = 1 / (1 / h_air + dz / (2 * m.k)) / dz
    # Stability limit, eq. (13) in 3D; the surface cell sets it when h_air > 2k/Δz
    dt_max = m.rho * (m.w * m.cw + (1 - m.w) * m.cs) / (2(G_x + G_y + G_z) + max(0.0, G_air - G_z))
    if dt === nothing
        any(l -> l isa AbstractVector, lasers) && error("an intensity vector needs dt, the duration of its elements")
        isfinite(dt_max) || error("without heat conduction there is no stability limit to set dt by; give dt")
        dt = round(0.9dt_max, RoundDown, sigdigits = 2)
    end
    dt <= dt_max || error("dt = $(round(dt / µs, sigdigits = 3)) µs is above the stability limit of ",
                          "$(round(dt_max / µs, RoundDown, sigdigits = 3)) µs")
    return dt, (G_x, G_y, G_z, G_air) .* dt
end

"""
    run_simulation(tissue, laser; t_end, Lz, nz, keywords...)
    run_simulation(tissue, [laser1 => beam1, laser2 => beam2, ...]; t_end, Lz, nz, keywords...)

Simulate the temperature in the tissue from `t = 0` to `t_end`, and return a `SimulationResult`.

`laser` is the intensity entering the tissue at the peak of the beam, given as one of:
- a `Laser`: flat-top pulses;
- a function `I(t)` [W/cm²] of the time [s];
- a vector, whose element `n` is the intensity [W/cm²] from `(n - 1)dt` to `n dt`, and zero after its end; it needs
  `dt`.

Several beams, each with its own intensity and profile, are given as an array of pairs `laser => beam` in place of
`laser`. Their intensities add up.

Keywords, with lengths in cm, times in s and temperatures in °C:
- `t_end`: end of the simulation.
- `Lz`, `nz`: depth of the box and its number of cells in depth.
- `dt`: time step. By default 0.9 of the stability limit, rounded down to two significant digits: 1 µs for cells
  0.5 µm deep. It must be given for an intensity vector, and without heat conduction, which sets no limit.
- `Lx = 0.0`, `Ly = 0.0`, `nx = 1`, `ny = 1`: width of the box in x and y, centred on the beam axis, and its number
  of cells in each. The defaults are a single column on the beam axis: the 1D model.
- `beam = (x, y) -> 1.0`: lateral profile, the intensity relative to the peak at the position `x`, `y`.
- `T_initial = 36.0`: initial temperature.
- `h_air = 0.0`, `T_air = T_initial`: the surface loses heat to air at `T_air`, with the heat transfer coefficient
  `h_air` [W/(cm²·K)]; 0 for an insulated surface, `Inf` for one held at `T_air`.
- `perfusion = 0.0`, `T_blood = T_initial`: blood at `T_blood` perfuses the tissue at the rate `perfusion` [1/s], a
  number or a function of the depth, and takes up heat at `perfusion * rho_b * cb * (T - T_blood)` per unit volume.
- `stop_at_ablation = false`: stop at the onset of ablation, as in the paper.
- `probes = []`: where to record the temperature over time: depths on the beam axis, or points `(x, y, z)`.
- `record_every = 1`: interval of the probe records, in time steps.
- `snapshots = []`: times, up to `t_end`, at which to record the whole temperature field.
- `frames = 0`: number of time-lapse frames at equal intervals, 0 or at least 2, for `plot_timelapse`; 100 with
  `live = true`.
- `live = false`: show the time-lapse during the run.
- `use_gpu = false`: run the time loop on an NVIDIA GPU with CUDA.jl; the results are ordinary arrays either way.

A cell that reaches the ablation temperature is ablated together with the cells above it, which takes their heat
away. The light then enters the tissue at the new surface. Ablated tissue is NaN in the temperatures, and so is a probe
next to it. When `tissue.mu` is a function of the temperature, each cell absorbs the light with the coefficient at its
own temperature. The sides of the box are insulated. When every beam is symmetric about `x = 0` or `y = 0`, only half
of an even number of cells is simulated, and the results are mirrored back.
"""
function run_simulation(m::Tissue, l; use_gpu = false, kwargs...)
    use_gpu && !CUDA.functional() && error("use_gpu = true, but CUDA.jl found no usable NVIDIA GPU")
    A = use_gpu ? CuArray : Array  # the array type as an argument keeps the loop type-stable
    # On another thread, and called dynamically, so that neither the run nor its compilation for each new function of
    # the user holds up this thread, which runs the GLMakie windows. The GPU and the live view stay on this one.
    interrupted = Threads.Atomic{Bool}(false)  # of this run alone, so that an interrupt stops no other
    simulate() = Base.invokelatest(run_simulation, m, l, A, interrupted; kwargs...)
    (use_gpu || get(kwargs, :live, false)) && return simulate()
    try
        return fetch(Threads.@spawn simulate())
    catch e
        e isa InterruptException && (interrupted[] = true)  # reaches only this thread, so the run is told to stop
        throw(e isa TaskFailedException ? e.task.result : e)
    end
end

function run_simulation(m::Tissue, l, ::Type{A}, interrupted; t_end, dt = nothing, Lz, nz, Lx = 0.0, Ly = 0.0,
                        nx = 1, ny = 1, beam = (x, y) -> 1.0, T_initial = 36.0, h_air = 0.0, T_air = T_initial,
                        perfusion = 0.0, T_blood = T_initial, stop_at_ablation = false, probes = Float64[],
                        snapshots = Float64[], record_every = 1, live = false, frames = live ? 100 : 0) where {A}
    beams = l isa AbstractArray{<:Pair} ? vec(l) : [l => beam]
    lasers = Vector{Any}(first.(beams))  # of any type, so that time_loop is compiled once for all
    # dt is set here, before the closures below capture it, which keeps it from being boxed
    dt, (g_x, g_y, g_z, g_air) = time_step(m, dt, lasers; Lz, nz, Lx, Ly, nx, ny, h_air)
    dx, dy, dz = Lx / nx, Ly / ny, Lz / nz
    x, y, z = centres(Lx, nx), centres(Ly, ny), ((1:nz) .- 0.5) .* dz
    offsets(d) = ((1:8) .- 4.5) ./ 8 .* d  # a profile is averaged over 8 × 8 points per cell
    average(f) = [sum(f(xi + u, yj + v) for u in offsets(dx), v in offsets(dy)) / 64 for xi in x, yj in y]
    profiles = stack(average.(last.(beams)))  # (x, y, beam)

    # When every beam is symmetric about x = 0 (y = 0) and the number of cells is even, the half with x > 0 (y > 0)
    # is simulated, which the insulated side mirrors
    halve(n, dims) = iseven(n) && maximum(abs.(profiles .- reverse(profiles; dims))) <= 1e-12 * maximum(profiles)
    hx, hy = halve(nx, 1), halve(ny, 2)
    ix, iy = hx ? (nx ÷ 2 + 1:nx) : (1:nx), hy ? (ny ÷ 2 + 1:ny) : (1:ny)

    g_blood = A([m.rho_b * m.cb * dt * (perfusion isa Real ? perfusion : perfusion(zk)) for zk in z])  # of each layer
    T_abl = ablation_temperature(m) + T_K
    # An absorption coefficient [1/cm] that depends on the temperature is tabulated over the temperatures [K] the tissue
    # can reach, so that any function works, also on the GPU, whose kernels get the tissue without it
    Ts = range(min(T_initial, T_air, T_blood) + T_K, T_abl, length = 1001)
    μ_table = A([Float64(m.mu isa Real ? m.mu : m.mu(T)) for T in Ts .- T_K])  # Float64 also for integers
    m_step = Tissue((f == :mu ? 0.0 : getfield(m, f) for f in fieldnames(Tissue))...)
    Ea_R = m.Ea / R_gas
    probes = NTuple{3, Float64}[p isa Real ? (0.0, 0.0, p) : Tuple(p) for p in probes]
    L = LinearIndices((length(ix), length(iy), nz))  # trilinear interpolation between the 8 surrounding cell centres
    stencils = [(interpolation(x[ix], hx ? abs(p[1]) : p[1]), interpolation(y[iy], hy ? abs(p[2]) : p[2]),
                 interpolation(z, p[3])) for p in probes]
    probe_i = A([L[sx[a][1], sy[b][1], sz[c][1]] for a in 1:2, b in 1:2, c in 1:2, (sx, sy, sz) in stencils])
    probe_w = [sx[a][2] * sy[b][2] * sz[c][2] for a in 1:2, b in 1:2, c in 1:2, (sx, sy, sz) in stencils]
    snap_steps = sort(Int[round(Int, t / dt) for t in snapshots])
    nsteps = round(Int, t_end / dt)
    any(>(nsteps), snap_steps) && @warn "Snapshots after t_end are not recorded"
    frames == 1 && error("frames must be 0 or at least 2: the first is at t = 0, the last at t_end")
    frame_steps = round.(Int, range(0, nsteps, length = frames))
    live_view = Function[]  # of any type, as lasers
    live && push!(live_view, live_timelapse(m, x, y, z, probes, t_end, T_initial))

    T = A(fill(T_initial + T_K, length(ix), length(iy), nz))
    A === Array && Threads.nthreads() == 1 && length(T) >= 2min_chunk &&
        @info "Julia is running on one thread; start it with --threads auto to use all CPU cores" maxlog = 1
    P = A(profiles[ix, iy, :])
    F = A(zeros(length(ix), length(iy)))  # fluence delivered to each column in a step [J/cm²]
    # For a constant absorption coefficient, the light absorbed by each layer below the surface per unit fluence [1/cm],
    # Beer's law; otherwise the fraction of the light that passes the bottom of each cell, recomputed every step
    light = m.mu isa Real ? A([(exp(-m.mu * (i - 1) * dz) - exp(-m.mu * i * dz)) / dz for i in 1:nz]) : zero(T)
    s = A(zeros(Int, length(ix), length(iy), 1))  # number of ablated cells at the top of each column
    layer = A(reshape(collect(1:nz), 1, 1, nz))
    # As one argument, which makes the broadcast of the step much cheaper to set up
    step_args = (m_step, F, s, light, dz, g_x, g_y, g_z, g_air, T_air + T_K, g_blood, T_blood + T_K)
    (; T, T_peak, Omega, Q, F_total, t_rec, T_rec, t_snap, T_snap, frame_list, t_ablation) =
        time_loop(; interrupted, T, step_args, lasers, P, layer, nsteps, dt, T_abl, stop_at_ablation, record_every,
                  probe_i, probe_w, snap_steps, frame_steps, z, hx, hy, live_view, μ_table, T_lo = first(Ts),
                  ΔT = step(Ts), Ea_R)
    return SimulationResult(m, x, y, z, sum(F_total[b] .* profiles[:, :, b] for b in eachindex(beams)), dt, t_rec,
                            probes, probe_matrix(t_rec, T_rec), t_snap,
                            mirror(reshape(T_snap, size(T)..., length(t_snap)), hx, hy), frame_list,
                            mirror(Array(T_peak) .- T_K, hx, hy), mirror(Array(T) .- T_K, hx, hy),
                            mirror(Array(Omega), hx, hy), mirror(Array(Q), hx, hy), ablated_depth(s, dz, hx, hy),
                            t_ablation)
end

# The time loop of run_simulation, from the temperature T [K]. Its arguments have the same types whatever the functions
# and keywords of the user, so that it is compiled once, and not again for every new beam or intensity function.
function time_loop(; interrupted, T, step_args, lasers, P, layer, nsteps, dt, T_abl, stop_at_ablation, record_every,
                   probe_i, probe_w, snap_steps, frame_steps, z, hx, hy, live_view, μ_table, T_lo, ΔT, Ea_R)
    m_step, F, s, light, dz = step_args
    T_new, T_peak, Omega = similar(T), copy(T), zero(T)
    Q = zero(T)  # energy absorbed by each cell [J/cm³]
    τ = similar(light)  # work space
    F_beam = zeros(length(lasers))  # fluence delivered by each beam in a step, at its peak
    F_total = zero(F_beam)
    t_rec, T_rec, t_snap, T_snap, frame_list = Float64[], Float64[], Float64[], Float64[], Frame[]
    t_ablation = nothing
    any_ablated = false
    js = 1
    for n in 0:nsteps
        interrupted[] && throw(InterruptException())
        t = n * dt
        map!(laser -> delivered_fluence(laser, n, dt), F_beam, lasers)  # a Float64 vector keeps the step type-stable
        F .= 0
        for b in eachindex(F_beam)
            F_beam[b] == 0 || (F .+= F_beam[b] .* view(P, :, :, b))
        end
        ablating = any(>=(T_abl), T)  # ablated cells are NaN and never count
        ablating && t_ablation === nothing && (t_ablation = t)
        stop = ablating && stop_at_ablation
        if ablating && !stop  # ablate the cells at the ablation temperature, with all cells above them
            s .= max.(s, maximum(ifelse.(T .>= T_abl, layer, 0), dims = 3))
            T .= ifelse.(layer .<= s, NaN, T)
            any_ablated = true
        end
        if n % record_every == 0 || n == nsteps || stop
            push!(t_rec, t)
            # gathered by a broadcast, as T[probe_i] is several times slower on the GPU
            append!(T_rec, vec(sum(probe_w .* Array(getindex.(Ref(T), probe_i)), dims = (1, 2, 3))) .- T_K)
        end
        while js <= length(snap_steps) && snap_steps[js] <= n
            push!(t_snap, t)
            append!(T_snap, Array(T) .- T_K)
            js += 1
        end
        if n in frame_steps || stop && !isempty(frame_steps)
            Ω = Array(Omega)
            depth = [coagulation_depth(view(Ω, i, j, :), z) for i in axes(Ω, 1), j in axes(Ω, 2)]
            push!(frame_list, (t = t, I0 = maximum(F) / dt, T = mirror(Float32.(Array(T) .- T_K), hx, hy),
                               coagulation_depth = mirror(depth, hx, hy),
                               ablation_depth = ablated_depth(s, dz, hx, hy)))
            foreach(f -> f(frame_list[end], t_rec, probe_matrix(t_rec, T_rec)), live_view)
        end
        (stop || n == nsteps) && break

        light isa AbstractVector || transmission!(light, τ, T, μ_table, T_lo, ΔT, dz)  # for μ(T)
        F_total .+= F_beam
        all(iszero, F_beam) || each_cell!(absorbed_energy, Q, Q, CartesianIndices(Q), (step_args,))
        each_cell!(stepped_temperature, T_new, (T,), CartesianIndices(T), (step_args,), Val(any_ablated))
        T, T_new = T_new, T
        # Ablated cells keep their damage and peak temperature. The peak costs too little to gain from threads.
        each_cell!((Ω, T) -> isnan(T) ? Ω : Ω + m_step.A * exp(-Ea_R / T) * dt, Omega, Omega, T)
        map!((Tp, T) -> ifelse(T > Tp, T, Tp), T_peak, T_peak, T)
    end
    return (; T, T_peak, Omega, Q, F_total, t_rec, T_rec, t_snap, T_snap, frame_list, t_ablation)
end

"""
    ablation_threshold(tissue, laser; tol = 1e-4, t_end, kwargs...)

Lowest peak fluence [J/cm²] at which ablation starts before `t_end`, found by bisection to within
`tol` [J/cm²]. Only the temporal shape of `laser` counts, not its level. For a `Laser` the result is
the fluence of one pulse, otherwise the fluence delivered up to `t_end`. `t_end` defaults to the end
of the last pulse or of the intensity vector, and must be given for an intensity function. `kwargs`
go to `run_simulation`. Only a single beam is allowed, with its profile given by the keyword `beam`. It stops
with an error if no fluence up to 10⁶ J/cm² ablates.
"""
function ablation_threshold(m::Tissue, l; tol = 1e-4, dt = nothing, t_end = nothing, kwargs...)
    dt = first(time_step(m, dt, (l,); kwargs...))  # the time step of the runs, which with_fluence needs
    t_end = @something(t_end, irradiation_end(l, dt))
    ablates(F) = run_simulation(m, with_fluence(l, F, dt, t_end); t_end, dt, stop_at_ablation = true,
                                kwargs...).t_ablation !== nothing
    lo, hi = 0.0, 1.0
    while !ablates(hi)
        hi < 1e6 || error("no fluence up to 10⁶ J/cm² ablates before t_end")
        lo, hi = hi, 2hi
    end
    while hi - lo > tol
        mid = (lo + hi) / 2
        ablates(mid) ? (hi = mid) : (lo = mid)
    end
    return (lo + hi) / 2
end
ablation_threshold(::Tissue, ::AbstractArray{<:Pair}; kwargs...) =
    error("ablation_threshold takes a single beam; give its profile with the keyword beam")

# The laser scaled to the fluence F [J/cm²]: of one pulse for a Laser, delivered up to t_end otherwise
with_fluence(l::Laser, F, _, _) = Laser(F, l.duration, l.n_pulses, l.rep_rate, l.delay)
function with_fluence(I, F, dt, t_end)
    s = F / sum(delivered_fluence(I, n, dt) for n in 0:round(Int, t_end / dt) - 1)
    return I isa AbstractVector ? s .* I : t -> s * I(t)
end

"""
    ablation_depth(res; x = 0.0, y = 0.0)

Depth [cm] of the tissue ablated from the column of `res` nearest to (`x`, `y`) [cm], by default the beam axis.
"""
ablation_depth(res::SimulationResult; x = 0.0, y = 0.0) = res.ablation_depth[nearest(res.x, x), nearest(res.y, y)]

"""
    coagulation_depth(res; x = 0.0, y = 0.0)
    coagulation_depth(Ω, z)

Depth [cm] of the bottom of the coagulated tissue, where the damage integral drops below Ω = 0.5 for the last time, in
the column of `res` nearest to (`x`, `y`) [cm], by default the beam axis, interpolated in log Ω. It is measured from
the original surface, so ablated tissue, which keeps its damage, counts, and so does tissue above the coagulated layer
that a cooled surface keeps below Ω = 0.5. It is 0 when no tissue is coagulated, and the depth of the bottom cell when
that cell is. The second form takes the damage integral `Ω` of a column at the depths `z`.
"""
function coagulation_depth(res::SimulationResult; x = 0.0, y = 0.0)
    Ω = res.Omega[nearest(res.x, x), nearest(res.y, y), :]
    Ω[end] >= 0.5 && @warn "The whole domain is coagulated; increase the depth"
    return coagulation_depth(Ω, res.z)
end

coagulation_depth(Ω::AbstractVector, z) = front_depth(Ω, z, 0.5, log)

# Depth at which the values v at the depths z fall below level for the last time, interpolated linearly in f(v); 0
# when none reaches it and the bottom when the last does. NaN, ablated tissue, counts as above, so the front is at
# least the crater bottom.
function front_depth(v, z, level, f = identity)
    i = findlast(x -> !(x < level), v)
    i === nothing && return 0.0
    i == length(v) && return z[end]
    isnan(v[i]) && return (z[i] + z[i + 1]) / 2
    return z[i] + (z[i + 1] - z[i]) * (f(v[i]) - f(level)) / (f(v[i]) - f(v[i + 1]))
end
