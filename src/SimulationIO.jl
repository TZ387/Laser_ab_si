using HDF5: HDF5, h5open, attrs, create_group

"""
    save_simulation(file, res; data...)

Save the result `res` of `run_simulation` in the HDF5 file `file`, which is overwritten, with any further values to
keep with it given as keywords, such as `laser` or `note = "first try"`: numbers, strings, arrays of numbers, and
named tuples, `Laser`s and `Tissue`s of these. The datasets are named after the fields of `res`, and the keywords are
in the group `data`.
"""
function save_simulation(file, res::SimulationResult; data...)
    h5open(file, "w") do f
        attrs(f)["units"] = "cm, s, J, W, kg; temperatures in °C"
        write_fields(f, res)
        isempty(data) || write_fields(create_group(f, "data"), values(data))
    end
    return nothing
end

# Each field of x as a dataset of g, compressed when it is an array, or as a group of its own fields
function write_fields(g, x)
    for name in propertynames(x)
        v = stored(getproperty(x, name))
        if v isa Union{Number, AbstractString, Array{<:Number}}
            g[string(name), shuffle = true, deflate = 3] = v
        elseif v isa Union{NamedTuple, Laser, Tissue}
            write_fields(create_group(g, string(name)), v)
        elseif v !== nothing
            @warn "save_simulation leaves out $name: a file cannot hold a $(v isa Function ? "function" : typeof(v))"
        end
    end
end

# Values in a form that a file can hold: the probes as a matrix (3, probe), the frames as one array per quantity with
# the frame as the last index, and an absorption coefficient that depends on the temperature as a table, with the
# temperatures [°C] in the first row and μ [1/cm] in the second. A value of nothing, such as no frames, is left out.
stored(v) = v
stored(a::AbstractArray{<:Number}) = convert(Array, a)
stored(probes::Vector{NTuple{3, Float64}}) = [p[i] for i in 1:3, p in probes]
stored(frames::Vector{Frame}) =
    isempty(frames) ? nothing : (; (f => stack(getfield.(frames, f)) for f in fieldnames(Frame))...)
function stored(m::Tissue)
    m.mu isa Real && return m
    T = 0:ceil(ablation_temperature(m))
    return (; (f => getfield(m, f) for f in fieldnames(Tissue))..., mu = permutedims([T Float64.(m.mu.(T))]))
end

"""
    res, data = load_simulation(file)

Read a file saved by `save_simulation`: the result `res`, which works in the plots and functions like the one saved,
and the keywords given to `save_simulation` as a named tuple `data`, with a `Laser` as a named tuple. An absorption
coefficient that depends on the temperature is interpolated linearly in its table in the file. A file saved before the
absorbed energy `Q` was recorded gives it as NaN.
"""
function load_simulation(file)
    r = h5open(loaded, file)
    μ, P, F = r.tissue.mu, r.probes, get(r, :frames, nothing)
    mu = μ isa Real ? μ : let T0 = μ[1, 1], table = μ[2, :]
        T -> lookup(table, T - T0 + 1)  # in steps of 1 °C
    end
    frames = F === nothing ? Frame[] : [Frame((F.t[k], F.I0[k], F.T[:, :, :, k], F.coagulation_depth[:, :, k],
                                               F.ablation_depth[:, :, k])) for k in eachindex(F.t)]
    fields = merge(r, (tissue = Tissue(; r.tissue..., mu), probes = [(P[1, k], P[2, k], P[3, k]) for k in axes(P, 2)],
                       frames, t_ablation = get(r, :t_ablation, nothing), Q = get(r, :Q, fill(NaN, size(r.T)))))
    return SimulationResult((fields[f] for f in fieldnames(SimulationResult))...), get(r, :data, (;))
end

# The datasets of a group, and its subgroups in turn, as a named tuple
loaded(g) = (; (Symbol(k) => (o = g[k]; o isa HDF5.Group ? loaded(o) : read(o)) for k in keys(g))...)
