using GLMakie

# Boiling point and ablation temperature, drawn only where they fall within the range of the data
reference_lines!(ax, m) = hlines!(ax, [m.T0, ablation_temperature(m)], color = :gray, linestyle = :dot,
                                  yautolimits = false)

# Numbered probe markers, at the coordinates dims of the probes, e.g. (1, 2) for a map over the surface
function probe_markers!(ax, probes, dims)
    isempty(probes) && return
    points = [Point{length(dims), Float32}(p[collect(dims)] ./ µm) for p in probes]
    scatter!(ax, points, color = :red, overdraw = true)
    text!(ax, points, text = string.(eachindex(probes)), color = :red, overdraw = true)
end

# Tooltip of the data inspector for a map or slices of `values`, an array or an observable, on the cell centres
# [µm]: the centre of the cell under the mouse at p and its value
function cell_label(centres, values, label)
    return function (plot, _, p)
        p = inv(plot.model[]) * Point4(p..., 1)  # Axis3 scales the data to its box
        c = nearest.(centres, Tuple(p)[eachindex(centres)])
        text = ["$name = $(round(x[i], digits = 1)) µm" for (name, x, i) in zip(("x", "y", "Depth"), centres, c)]
        return join([text; "$label = $(round(to_value(values)[c...], sigdigits = 4))"], "\n")
    end
end

# Three orthogonal slices through `values`, an array or an observable, on the cell centres x, y, z [µm], with sliders
# at controls to move them, a switch that shows the value under the mouse in the whole figure and one for a log colour
# scale. Returns the axis and the slice indices, as observables.
function slices!(pos, controls, x, y, z, values; colorrange, label)
    ax = Axis3(pos[1, 1], xlabel = "x (µm)", ylabel = "y (µm)", zlabel = "Depth (µm)", zreversed = true,
               protrusions = (70, 30, 30, 30))  # room for the depth label
    plt = volumeslices!(ax, x, y, z, values; colorrange, inspector_label = cell_label((x, y, z), values, label))
    Colorbar(pos[1, 2], plt; label)
    format(c) = i -> "$(round(c[i], digits = 1)) µm"
    sliders = SliderGrid(controls[1, 1],
                         (label = "x", range = eachindex(x), format = format(x), startvalue = nearest(x, 0)),
                         (label = "y", range = eachindex(y), format = format(y), startvalue = nearest(y, 0)),
                         (label = "Depth", range = eachindex(z), format = format(z), startvalue = length(z))).sliders
    for (slider, index) in zip(sliders, (:yz_index, :xz_index, :xy_index))
        on(i -> plt[index] = i, slider.value; update = true)
    end
    show_values = Toggle(controls[1, 2])  # unlike a Checkbox, not itself inspectable
    Label(controls[1, 3], "Value under mouse")
    # The data inspector is created only when first needed, as it takes about 10 s to compile
    on(c -> (c ? Makie.enable! : Makie.disable!)(DataInspector(ax)), show_values.active)
    log_scale = Toggle(controls[1, 4])
    Label(controls[1, 5], "Log scale")
    on(log_scale.active) do l
        if l  # the range first, as the colour bar cannot tick a log scale from zero
            low = colorrange[1] > 0 ? colorrange[1] : minimum(filter(>(0), to_value(values)))
            plt.colorrange = (low, colorrange[2])
            plt.colorscale = log10
        else
            plt.colorscale = identity
            plt.colorrange = colorrange
        end
    end
    return ax, [slider.value for slider in sliders]
end

# Outlines of the boiled (dashed), coagulated (solid) and ablated (dotted) zones on the vertical slices ix and iy, from
# the observables T [°C], and D and A, the coagulation and ablation depths [µm] of each column
function zone_lines!(ax, x, y, z, T, D, A, ix, iy, T0)
    depth(d) = d > 0 ? d : NaN  # breaks the line where the zone does not reach the column
    boiled(i, j) = depth(front_depth(view(T[], i, j, :), z, T0))
    coagulated(i, j) = depth(D[][i, j])
    ablated(i, j) = depth(A[][i, j])
    for (zone, linestyle) in ((boiled, :dash), (coagulated, :solid), (ablated, :dot))
        lines!(ax, lift((i, _...) -> Point3f.(x[i], y, zone.(i, eachindex(y))), ix, T, D, A); color = :white, linestyle,
               inspectable = false)  # would hide the tooltip of the slices near the outlines
        lines!(ax, lift((j, _...) -> Point3f.(x, y[j], zone.(eachindex(x), j)), iy, T, D, A); color = :white, linestyle,
               inspectable = false)
    end
end

# Map of the values A over the surface, on the cell centres x, y [µm], with a colour bar; returns the axis
function surface_map!(pos, x, y, A, title, label, colorrange = Makie.automatic)
    ax = Axis(pos[1, 1]; xlabel = "x (µm)", ylabel = "y (µm)", aspect = DataAspect(), title)
    Colorbar(pos[1, 2], heatmap!(ax, x, y, A; colorrange, inspector_label = cell_label((x, y), A, label)); label)
    return ax
end

"""
    plot_results(res)

Temperature at the probes over time, and the temperature and thermal damage profiles on the beam axis. With a lateral
extent of the domain also the peak temperature in three slices that sliders move, with the boiled, coagulated and
ablated zones, maps of the delivered fluence and the ablation and coagulation depths, and the ablated and coagulated
volumes. With "Value under mouse" switched on, the mouse over a slice or map shows the position and value of the cell
under it. "Log scale" colours the slices on a log scale.
"""
function plot_results(res::SimulationResult)
    lateral = length(res.x) > 1 && length(res.y) > 1
    fig = Figure(size = (1500, lateral ? 1200 : 480))
    z = res.z ./ µm
    i, j = nearest(res.x, 0), nearest(res.y, 0)

    ax = Axis(fig[1, 1], xlabel = "Time (ms)", ylabel = "Temperature (°C)", title = "Temperature at the probes")
    for (s, p) in enumerate(res.probes)
        lines!(ax, res.t .* 1e3, res.T_probe[:, s], label = "$s: $(round.(p ./ µm, digits = 1)) µm")
    end
    reference_lines!(ax, res.tissue)
    isempty(res.probes) || axislegend(ax)

    ax = Axis(fig[1, 2], xlabel = "Depth (µm)", ylabel = "Temperature (°C)",
              title = "Temperature profiles on the beam axis")
    for (s, t) in enumerate(res.t_snapshot)
        lines!(ax, z, res.T_snapshot[i, j, :, s], label = "$(round(t * 1e3, digits = 3)) ms")
    end
    lines!(ax, z, res.T_peak[i, j, :], color = :black, linestyle = :dash, label = "peak")
    reference_lines!(ax, res.tissue)
    axislegend(ax)

    ax = Axis(fig[1, 3], xlabel = "Depth (µm)", ylabel = "Ω", yscale = log10, title = "Thermal damage on the beam axis")
    lines!(ax, z, max.(res.Omega[i, j, :], 1e-4))  # the clamp keeps the log scale finite, below the visible range
    ylims!(ax, low = 1e-3)
    hlines!(ax, 0.5, color = :gray, linestyle = :dash)
    vlines!(ax, coagulation_depth(res) / µm, color = :red, linestyle = :dash)
    ablation_depth(res) > 0 && vlines!(ax, ablation_depth(res) / µm, color = :black, linestyle = :dot)

    lateral || return fig
    x, y = res.x ./ µm, res.y ./ µm
    depth = [coagulation_depth(res.Omega[a, b, :], res.z) for a in eachindex(res.x), b in eachindex(res.y)] ./ µm
    g = fig[2:4, 1:2]
    ax, (ix, iy, _) = slices!(g, g[2, 1:2], x, y, z, res.T_peak; colorrange = extrema(res.T_peak),
                              label = "Peak temperature (°C)")
    ax.title = "Peak temperature; boiled within the dashed lines, coagulated within the solid lines, ablated above " *
               "the dotted lines"
    zone_lines!(ax, x, y, z, Observable(res.T_peak), Observable(depth), Observable(res.ablation_depth ./ µm), ix, iy,
                res.tissue.T0)
    probe_markers!(ax, res.probes, (1, 2, 3))

    ax = surface_map!(fig[2, 3], x, y, res.fluence, "Delivered fluence", "Fluence (J/cm²)")
    probe_markers!(ax, res.probes, (1, 2))

    A = res.ablation_depth ./ µm
    volume = sum(res.ablation_depth) * (res.x[2] - res.x[1]) * (res.y[2] - res.y[1])
    surface_map!(fig[3, 3], x, y, A, "Ablation depth; ablated volume $(round(volume / mm^3, sigdigits = 3)) mm³",
                 "Ablation depth (µm)", (0, max(maximum(A), 1)))

    volume = count(>=(0.5), res.Omega) * prod(c[2] - c[1] for c in (res.x, res.y, res.z))
    surface_map!(fig[4, 3], x, y, depth,
                 "Coagulation depth; coagulated volume $(round(volume / mm^3, sigdigits = 3)) mm³",
                 "Coagulation depth (µm)", (0, max(maximum(depth), 1)))
    return fig
end

# Time-lapse figure with a fixed colour range. Returns it and show!(frame, t, T_probe), which draws the frame and the
# probe temperatures T_probe, recorded at the times t, up to the frame.
function timelapse_figure(m::Tissue, x, y, z, probes, t_end, colorrange)
    lateral = length(x) > 1 && length(y) > 1
    fig = Figure(size = (1200, lateral ? 1050 : 750))
    title = Observable("")
    xs, ys, zs = x ./ µm, y ./ µm, z ./ µm
    T = Observable(fill(Float32(colorrange[1]), length(xs), length(ys), length(zs)))
    D = Observable(zeros(length(xs), length(ys)))
    A = Observable(zeros(length(xs), length(ys)))

    if lateral
        ax, (ix, iy, _) = slices!(fig[1, :], fig[3, :], xs, ys, zs, T; colorrange, label = "Temperature (°C)")
        ax.title = "Boiling within the dashed lines, coagulated within the solid lines, ablated above the dotted lines"
        zone_lines!(ax, xs, ys, zs, T, D, A, ix, iy, m.T0)
        probe_markers!(ax, probes, (1, 2, 3))
    else
        i, j = nearest(xs, 0), nearest(ys, 0)
        a, d = lift(A -> A[i, j], A), lift(D -> D[i, j], D)
        ax = Axis(fig[1, :], xlabel = "Depth (µm)", ylabel = "Temperature (°C)",
                  title = lift((a, d) -> "Temperature profile on the beam axis; ablated $(round(a, digits = 1)) µm, " *
                                         "coagulated $(round(d - a, digits = 1)) µm below the crater", a, d))
        vspan!(ax, 0, a, color = (:black, 0.3), label = "Ablated")
        vspan!(ax, a, d, color = (:orange, 0.3), label = "Coagulated")
        lines!(ax, zs, lift(T -> T[i, j, :], T))
        reference_lines!(ax, m)
        limits!(ax, extrema(zs)..., colorrange...)
        axislegend(ax)
    end

    curves = [Observable(Point2f[]) for _ in probes]
    t_now = Observable(0.0)
    if !isempty(probes)
        ax = Axis(fig[2, :], xlabel = "Time (ms)", ylabel = "Temperature (°C)", title = "Temperature at the probes",
                  height = 220)
        for (s, p) in enumerate(probes)
            lines!(ax, curves[s], label = "$s: $(round.(p ./ µm, digits = 1)) µm")
        end
        vlines!(ax, t_now, color = :black)
        reference_lines!(ax, m)
        limits!(ax, 0, t_end * 1e3, colorrange...)
        axislegend(ax)
    end
    Label(fig[0, :], title, fontsize = 18, tellwidth = false)
    trim!(fig.layout)  # the empty row without probes would take space

    show! = function (f, t, T_probe)
        T[] = f.T
        D[] = f.coagulation_depth ./ µm
        A[] = f.ablation_depth ./ µm
        k = searchsortedlast(t, f.t)
        for (s, curve) in enumerate(curves)
            curve[] = Point2f.(t[1:k] .* 1e3, T_probe[1:k, s])
        end
        t_now[] = f.t * 1e3
        title[] = "t = $(round(f.t * 1e3, digits = 3)) ms, laser $(f.I0 > 0 ? "on" : "off"), " *
                  "maximum $(round(maximum(filter(!isnan, f.T)), digits = 1)) °C"
    end
    return fig, show!
end

# Shows the time-lapse in a new window during a run; returns the function that draws each frame
function live_timelapse(m::Tissue, x, y, z, probes, t_end, T_initial)
    fig, show! = timelapse_figure(m, x, y, z, probes, t_end, (T_initial, ablation_temperature(m)))
    display(GLMakie.Screen(), fig)
    return (args...) -> (show!(args...); sleep(0.001))  # the sleep lets the window redraw and react to the sliders
end

"""
    plot_timelapse(res; file = nothing, framerate = 20, colorrange = nothing)

Replay of the time-lapse frames of `res`, recorded with `frames` in `run_simulation`: the temperature in three slices
that sliders move, with the boiling, coagulated and ablated zones, or for a single column its profile, with the ablated
and coagulated layers, and the probe temperatures, with a time slider and a play button. With a `file` name such as
`"timelapse.mp4"`, the replay is also saved as a video. `colorrange = (T_lo, T_hi)` [°C] sets the temperatures that
the colours and the probe plot span, by default from the initial to the peak temperature; a narrower one shows the
heat spreading after short peaks, which it cuts.
"""
function plot_timelapse(res::SimulationResult; file = nothing, framerate = 20, colorrange = nothing)
    isempty(res.frames) && error("the result has no time-lapse frames; run the simulation with frames > 0")
    T_min, T_max = res.frames[1].T[1], maximum(res.T_peak)
    fig, show! = timelapse_figure(res.tissue, res.x, res.y, res.z, res.probes, res.frames[end].t,
                                  @something(colorrange, (T_min, max(T_max, T_min + 1))))
    controls = GridLayout(fig[end + 1, :])
    play = Button(controls[1, 1], label = "Play / pause")
    slider = Slider(controls[1, 2], range = eachindex(res.frames), startvalue = length(res.frames))
    on(k -> show!(res.frames[k], res.t, res.T_probe), slider.value; update = true)

    playing = Ref(false)
    on(play.clicks) do _
        playing[] = !playing[]
        playing[] && @async begin
            slider.value[] == length(res.frames) && set_close_to!(slider, 1)
            while playing[] && slider.value[] < length(res.frames)
                sleep(1 / framerate)
                set_close_to!(slider, slider.value[] + 1)
            end
            playing[] = false
        end
    end

    file === nothing || record(k -> set_close_to!(slider, k), fig, file, eachindex(res.frames); framerate)
    return fig
end

"""
    plot_slices(res, data = res.T_peak; label = "Peak temperature (°C)")

Three orthogonal slices through a field of `res` given by `data`, such as `res.T_peak`, `res.T`,
`res.T_snapshot[:, :, :, k]`, the damage integral `res.Omega` or the fractional damage `1 .- exp.(-res.Omega)`, with
sliders to move them. The depth is stretched relative to x and y. With "Value under mouse" switched on, the mouse over
a slice shows the position and value of the cell under it. "Log scale" colours the slices on a log scale, which suits
fields that span many orders of magnitude, such as `res.Omega`.
"""
function plot_slices(res::SimulationResult, data = res.T_peak; label = "Peak temperature (°C)")
    fig = Figure(size = (900, 850))
    slices!(fig[1, 1], fig[2, 1], res.x ./ µm, res.y ./ µm, res.z ./ µm, data;
            colorrange = extrema(filter(!isnan, data)), label)  # NaN is ablated tissue
    return fig
end
