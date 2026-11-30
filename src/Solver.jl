using CUDA: CUDA, CuArray

const R_gas = 8.314  # Molar gas constant [J/(mol·K)]

# Train of flat-top laser pulses
Base.@kwdef struct Laser
    fluence  :: Float64          # Fluence of one pulse [J/m²]
    duration :: Float64          # Pulse duration [s]
    n_pulses :: Int     = 1      # Number of pulses
    rep_rate :: Float64 = 0.0    # Repetition rate [Hz], needed when n_pulses > 1
end

pulse_start(l::Laser, j) = j == 0 ? 0.0 : j / l.rep_rate  # j = 0, 1, …, n_pulses - 1
irradiation_end(l::Laser) = pulse_start(l, l.n_pulses - 1) + l.duration

# Fluence delivered in the time step [t, t + dt]
function delivered_fluence(l::Laser, t, dt)
    j0 = l.n_pulses == 1 ? 0 : clamp(floor(Int, t * l.rep_rate), 0, l.n_pulses - 1)
    overlap = 0.0
    for j in j0:min(j0 + 1, l.n_pulses - 1)
        ts = pulse_start(l, j)
        overlap += max(0.0, min(t + dt, ts + l.duration) - max(t, ts))
    end
    return l.fluence / l.duration * overlap
end

struct SimulationResult
    z          :: Vector{Float64}          # Cell centres [m]
    t          :: Vector{Float64}          # Times of the probe samples [s]
    probes     :: Vector{Float64}          # Probe depths [m]
    T_probe    :: Matrix{Float64}          # Temperature at the probes [°C], (length(t), length(probes))
    t_snapshot :: Vector{Float64}          # Times of the snapshots [s]
    T_snapshot :: Matrix{Float64}          # Temperature profiles [°C], (length(z), length(t_snapshot))
    T_peak     :: Vector{Float64}          # Peak temperature of each cell [°C]
    T          :: Vector{Float64}          # Final temperature [°C]
    Omega      :: Vector{Float64}          # Arrhenius damage integral, eq. (10), at the end
    t_ablation :: Union{Float64, Nothing}  # Onset of ablation (p ≥ σc), where the simulation stops
end

# Temperature of cell i after one explicit time step: absorbed laser energy and conduction, converted to a
# temperature rise with eq. (8). Broadcast over the cell indices, so the same code runs on the CPU and the GPU.
Base.@propagate_inbounds function stepped_temperature(T, i, m::Tissue, F, absorbed, g)
    N = length(T)
    T_up = T[max(i - 1, 1)]                       # insulated surface: ghost point equal to the surface cell
    T_down = i < N ? T[i + 1] : 2T[N] - T[N - 1]  # bottom: thermal gradient extrapolated into the depth
    ΔQ = F * absorbed[i] + g * (T_up - 2T[i] + T_down)  # [J/m³]
    return T[i] + ΔQ / (m.rho * effective_heat_capacity(m, T[i]))
end

"""
    run_simulation(tissue, laser; t_end, dt, depth, dz, T_initial = 36.0,
                   probes = [], snapshots = [], record_every = 1, use_gpu = false)

Simulate the 1D temperature field from `t = 0` to `t_end` [s] with time step `dt` [s] on cells of
size `dz` [m] down to `depth` [m]. The simulation stops at the onset of ablation. The temperature at
the `probes` depths [m] is recorded every `record_every` steps, and the whole profile at the
`snapshots` times [s]. With `use_gpu = true` the time loop runs on an NVIDIA GPU with CUDA.jl; the
results are ordinary arrays either way.
"""
function run_simulation(m::Tissue, l::Laser; use_gpu = false, kwargs...)
    use_gpu && !CUDA.functional() && error("use_gpu = true, but CUDA.jl found no usable NVIDIA GPU")
    return run_simulation(m, l, use_gpu ? CuArray : Array; kwargs...)  # the array type as an argument keeps the loop type-stable
end

function run_simulation(m::Tissue, l::Laser, ::Type{A}; t_end, dt, depth, dz, T_initial = 36.0,
                        probes = Float64[], snapshots = Float64[], record_every = 1) where {A}
    l.n_pulses == 1 || 0 < l.duration * l.rep_rate < 1 ||
        error("n_pulses > 1 needs a rep_rate at which the pulses do not overlap")
    dt_max = m.rho * (m.w * m.cw + (1 - m.w) * m.cs) * dz^2 / (2 * m.k)  # eq. (13)
    dt <= dt_max || error("dt = $dt s is above the stability limit of $dt_max s")

    N = round(Int, depth / dz)
    z = ((1:N) .- 0.5) .* dz
    absorbed = A([(exp(-m.mu * (i - 1) * dz) - exp(-m.mu * i * dz)) / dz for i in 1:N])  # Beer's law per unit fluence [1/m]
    g = m.k * dt / dz^2
    T_abl = ablation_temperature(m) + T_K
    Ea_R = m.Ea / R_gas
    probes = collect(Float64, probes)
    probe_i = [clamp(floor(Int, d / dz + 0.5), 1, N - 1) for d in probes]  # linear interpolation between cell centres
    probe_w = A([clamp((d - z[i]) / dz, 0.0, 1.0) for (d, i) in zip(probes, probe_i)])
    snap_steps = sort(round.(Int, snapshots ./ dt))

    T = A(fill(T_initial + T_K, N))
    T_new = similar(T)
    T_peak = copy(T)
    Omega = zero(T)
    t_rec, T_rec, t_snap, T_snap = Float64[], Float64[], Float64[], Float64[]
    t_ablation = nothing
    js = 1
    nsteps = round(Int, t_end / dt)
    for n in 0:nsteps
        t = n * dt
        ablating = maximum(T) >= T_abl
        if n % record_every == 0 || n == nsteps || ablating
            push!(t_rec, t)
            append!(T_rec, Array(@. (1 - probe_w) * T[probe_i] + probe_w * T[probe_i + 1] - T_K))
        end
        while js <= length(snap_steps) && snap_steps[js] <= n
            push!(t_snap, t)
            append!(T_snap, Array(T) .- T_K)
            js += 1
        end
        if ablating
            t_ablation = t
            break
        end
        n == nsteps && break

        T_new .= stepped_temperature.(Ref(T), eachindex(T), Ref(m), delivered_fluence(l, t, dt), Ref(absorbed), g)
        T, T_new = T_new, T
        Omega .+= m.A .* exp.(-Ea_R ./ T) .* dt
        T_peak .= max.(T_peak, T)
    end

    return SimulationResult(z, t_rec, probes, permutedims(reshape(T_rec, length(probes), length(t_rec))),
                            t_snap, reshape(T_snap, N, length(t_snap)), Array(T_peak) .- T_K, Array(T) .- T_K,
                            Array(Omega), t_ablation)
end

"""
    ablation_threshold(tissue, laser; tol = 1.0, kwargs...)

Lowest pulse fluence [J/m²] at which ablation starts before the end of the irradiation, found by
bisection to within `tol` [J/m²]. The fluence in `laser` is ignored; `kwargs` go to `run_simulation`.
"""
function ablation_threshold(m::Tissue, l::Laser; tol = 1.0, kwargs...)
    ablates(F) = run_simulation(m, Laser(F, l.duration, l.n_pulses, l.rep_rate);
                                t_end = irradiation_end(l), kwargs...).t_ablation !== nothing
    lo, hi = 0.0, 1e4
    while !ablates(hi)
        lo, hi = hi, 2hi
    end
    while hi - lo > tol
        mid = (lo + hi) / 2
        ablates(mid) ? (hi = mid) : (lo = mid)
    end
    return (lo + hi) / 2
end

# Depth [m] at which the damage integral drops to Ω = 0.5, interpolated in log Ω; 0 when the surface is not coagulated
function coagulation_depth(res::SimulationResult)
    Ω, z = res.Omega, res.z
    Ω[1] < 0.5 && return 0.0
    i = findlast(>=(0.5), Ω)
    if i == length(Ω)
        @warn "The whole domain is coagulated; increase the depth"
        return z[end]
    end
    return z[i] + (z[i + 1] - z[i]) * log(Ω[i] / 0.5) / log(Ω[i] / Ω[i + 1])
end
