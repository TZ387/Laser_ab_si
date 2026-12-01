using GLMakie

# A domain that starts at x = 0 or y = 0 is insulated there, so it holds the half of a beam that is symmetric about that
# plane. For display, the coordinates c and the data A along dimension dims are mirrored there to show the whole beam.
mirrored(c) = length(c) > 1 && abs(2c[1] - (c[2] - c[1])) < 1e-6 * (c[2] - c[1])
unfold(c) = mirrored(c) ? [-reverse(c); c] : c
unfold(A, c, dims) = mirrored(c) ? cat(reverse(A; dims), A; dims) : A

log_damage(Ω) = log.(max.(Ω, 1e-4))  # the contour of Ω = 0.5 is interpolated in log Ω, as in coagulation_depth

# Boiling point and ablation temperature, drawn only where they fall within the range of the data
reference_lines!(ax, m) = hlines!(ax, [m.T0, ablation_temperature(m)], color = :gray, linestyle = :dot, yautolimits = false)

function probe_markers!(ax, probes, i1, i2)
    isempty(probes) && return
    scatter!(ax, [p[i1] * 1e6 for p in probes], [p[i2] * 1e6 for p in probes], color = :red)
    text!(ax, [p[i1] * 1e6 for p in probes], [p[i2] * 1e6 for p in probes], text = string.(eachindex(probes)), color = :red)
end

"""
    plot_results(res)

Temperature at the probes over time, and the temperature and thermal damage profiles on the beam axis. With a lateral
extent of the domain also the peak temperature in the x-z plane through the beam axis, the delivered fluence and the
coagulation depth along x and over the surface, and the coagulated volume. Domains that start at a symmetry plane
are mirrored there, to show the whole beam.
"""
function plot_results(res::SimulationResult)
    fig = Figure(size = (1500, length(res.x) > 1 ? 1000 : 480))
    z = res.z .* 1e6
    i, j = nearest(res.x, 0), nearest(res.y, 0)

    ax = Axis(fig[1, 1], xlabel = "Time (ms)", ylabel = "Temperature (°C)", title = "Temperature at the probes")
    for (s, p) in enumerate(res.probes)
        lines!(ax, res.t .* 1e3, res.T_probe[:, s], label = "$s: $(round.(p .* 1e6, digits = 1)) µm")
    end
    reference_lines!(ax, res.tissue)
    isempty(res.probes) || axislegend(ax)

    ax = Axis(fig[1, 2], xlabel = "Depth (µm)", ylabel = "Temperature (°C)", title = "Temperature profiles on the beam axis")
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
    vlines!(ax, coagulation_depth(res) * 1e6, color = :red, linestyle = :dash)

    length(res.x) > 1 || return fig
    x = unfold(res.x) .* 1e6
    depth = [coagulation_depth(res.Omega[a, b, :], res.z) for a in eachindex(res.x), b in eachindex(res.y)] .* 1e6
    y_label = "y = $(round(res.y[j] * 1e6, digits = 1)) µm"

    g = fig[2:3, 1:2]  # one layout, so that the x axes of the cross-section and the profiles below it line up
    ax_xz = Axis(g[1, 1], xlabel = "x (µm)", ylabel = "Depth (µm)", yreversed = true,
                 title = "Peak temperature at $y_label; boiled within the dashed line, coagulated within the solid line")
    T_xz = unfold(res.T_peak[:, j, :], res.x, 1)
    hm = heatmap!(ax_xz, x, z, T_xz)
    contour!(ax_xz, x, z, T_xz, levels = [res.tissue.T0], color = :white, linestyle = :dash)
    contour!(ax_xz, x, z, log_damage(unfold(res.Omega[:, j, :], res.x, 1)), levels = [log(0.5)], color = :white)
    probe_markers!(ax_xz, res.probes, 1, 3)
    Colorbar(g[1, 2], hm, label = "Temperature (°C)")

    # without margins in x, as the axes are linked to the cross-section
    ax = Axis(g[2, 1], xlabel = "x (µm)", ylabel = "Fluence (J/cm²)", title = "Along x at $y_label", xautolimitmargin = (0, 0))
    ax_depth = Axis(g[2, 1], ylabel = "Coagulation depth (µm)", yaxisposition = :right, xautolimitmargin = (0, 0))
    hidespines!(ax_depth)
    hidexdecorations!(ax_depth)
    linkxaxes!(ax_xz, ax, ax_depth)
    fluence_line = lines!(ax, x, unfold(res.fluence[:, j], res.x, 1) ./ 1e4)
    depth_line = lines!(ax_depth, x, unfold(depth[:, j], res.x, 1), color = Makie.wong_colors()[2])
    ylims!(ax, low = 0)
    ylims!(ax_depth, low = 0)  # also aligns the zeros of the two axes
    axislegend(ax, [fluence_line, depth_line], ["delivered fluence", "coagulation depth"])

    length(res.y) > 1 || return fig
    y = unfold(res.y) .* 1e6
    surface(A) = unfold(unfold(A, res.x, 1), res.y, 2)
    ax = Axis(fig[2, 3][1, 1], xlabel = "x (µm)", ylabel = "y (µm)", aspect = DataAspect(), title = "Delivered fluence")
    hm = heatmap!(ax, x, y, surface(res.fluence) ./ 1e4)
    probe_markers!(ax, res.probes, 1, 2)
    Colorbar(fig[2, 3][1, 2], hm, label = "Fluence (J/cm²)")

    cell = prod(c[2] - c[1] for c in (res.x, res.y, res.z)) * (1 + mirrored(res.x)) * (1 + mirrored(res.y))
    volume = count(>=(0.5), res.Omega) * cell
    ax = Axis(fig[3, 3][1, 1], xlabel = "x (µm)", ylabel = "y (µm)", aspect = DataAspect(),
              title = "Coagulation depth; coagulated volume $(round(volume * 1e9, sigdigits = 3)) mm³")
    hm = heatmap!(ax, x, y, surface(depth), colorrange = (0, max(maximum(depth), 1)))
    Colorbar(fig[3, 3][1, 2], hm, label = "Coagulation depth (µm)")
    return fig
end

# Time-lapse figure of a run on the cells x, y, z with the given probes, up to t_end, with a fixed colour range.
# Returns the figure and a function show!(frame, t, T_probe) that draws a frame and the probe temperatures T_probe,
# recorded at the times t, up to the time of the frame.
function timelapse_figure(m::Tissue, x, y, z, probes, t_end, colorrange)
    fig = Figure(size = (1500, 850))
    title = Observable("")
    xs, ys, zs = unfold(x) .* 1e6, unfold(y) .* 1e6, z .* 1e6
    T_xz = Observable(fill(colorrange[1], length(xs), length(zs)))
    Ω_xz = Observable(zeros(length(xs), length(zs)))
    T_xy = Observable(fill(colorrange[1], length(xs), length(ys)))

    if length(x) > 1
        ax = Axis(fig[1, 1], xlabel = "x (µm)", ylabel = "Depth (µm)", yreversed = true,
                  title = "Temperature at y = $(round(y[nearest(y, 0)] * 1e6, digits = 1)) µm; " *
                          "boiling within the dashed line, coagulated within the solid line")
        hm = heatmap!(ax, xs, zs, T_xz; colorrange)
        contour!(ax, xs, zs, T_xz, levels = [m.T0], color = :white, linestyle = :dash)
        contour!(ax, xs, zs, lift(log_damage, Ω_xz), levels = [log(0.5)], color = :white)
        if length(y) > 1
            heatmap!(Axis(fig[1, 2], xlabel = "x (µm)", ylabel = "y (µm)", aspect = DataAspect(), title = "Surface temperature"),
                     xs, ys, T_xy; colorrange)
            colsize!(fig.layout, 2, Aspect(1, (ys[end] - ys[1]) / (xs[end] - xs[1])))  # no gap beside the map
        end
        Colorbar(fig[1, 3], hm, label = "Temperature (°C)")
    else
        ax = Axis(fig[1, 1], xlabel = "Depth (µm)", ylabel = "Temperature (°C)", title = "Temperature profile")
        lines!(ax, zs, lift(vec, T_xz))
        reference_lines!(ax, m)
        limits!(ax, extrema(zs)..., colorrange...)
    end

    curves = [Observable(Point2f[]) for _ in probes]
    t_now = Observable(0.0)
    if !isempty(probes)
        ax = Axis(fig[2, :], xlabel = "Time (ms)", ylabel = "Temperature (°C)", title = "Temperature at the probes")
        for (s, p) in enumerate(probes)
            lines!(ax, curves[s], label = "$s: $(round.(p .* 1e6, digits = 1)) µm")
        end
        vlines!(ax, t_now, color = :black)
        reference_lines!(ax, m)
        limits!(ax, 0, t_end * 1e3, colorrange...)
        axislegend(ax)
    end
    Label(fig[0, :], title, fontsize = 18, tellwidth = false)  # after the rest, to span all columns

    show! = function (f, t, T_probe)
        T_xz[] = unfold(f.T_xz, x, 1)
        Ω_xz[] = unfold(f.Omega_xz, x, 1)
        T_xy[] = unfold(unfold(f.T_xy, x, 1), y, 2)
        k = searchsortedlast(t, f.t)
        for (s, curve) in enumerate(curves)
            curve[] = Point2f.(t[1:k] .* 1e3, T_probe[1:k, s])
        end
        t_now[] = f.t * 1e3
        title[] = "t = $(round(f.t * 1e3, digits = 3)) ms, laser $(f.I0 > 0 ? "on" : "off"), " *
                  "maximum $(round(maximum(f.T_xz), digits = 1)) °C"
    end
    return fig, show!
end

# Shows the time-lapse in a new window during a run; returns the function that draws each frame
function live_timelapse(m::Tissue, x, y, z, probes, t_end, T_initial)
    fig, show! = timelapse_figure(m, x, y, z, probes, t_end, (T_initial, ablation_temperature(m)))
    display(GLMakie.Screen(), fig)
    return (args...) -> (show!(args...); sleep(0.001))  # the sleep lets the window redraw
end

"""
    plot_timelapse(res; file = nothing, framerate = 20)

Replay of the time-lapse frames of `res`, recorded with `frames` in `run_simulation`: the temperature and the boiling
and coagulated zones in the x-z plane through the beam axis, the surface temperature, and the probe temperatures, with
a slider and a play button. With a `file` name such as `"timelapse.mp4"`, the replay is also saved as a video.
"""
function plot_timelapse(res::SimulationResult; file = nothing, framerate = 20)
    isempty(res.frames) && error("the result has no time-lapse frames; run the simulation with frames > 0")
    T_min, T_max = res.frames[1].T_xz[1], maximum(res.T_peak)
    fig, show! = timelapse_figure(res.tissue, res.x, res.y, res.z, res.probes, res.frames[end].t,
                                  (T_min, max(T_max, T_min + 1)))
    controls = GridLayout(fig[3, :])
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
`res.T_snapshot[:, :, :, k]` or the fractional damage `1 .- exp.(-res.Omega)`, with sliders to move them. The depth is
stretched relative to x and y, and domains that start at a symmetry plane are mirrored there.
"""
function plot_slices(res::SimulationResult, data = res.T_peak; label = "Peak temperature (°C)")
    x, y, z = unfold(res.x) .* 1e6, unfold(res.y) .* 1e6, res.z .* 1e6
    values = unfold(unfold(data, res.x, 1), res.y, 2)
    fig = Figure(size = (900, 850))
    ax = Axis3(fig[1, 1], xlabel = "x (µm)", ylabel = "y (µm)", zlabel = "Depth (µm)", zreversed = true,
               viewmode = :fit)  # :fit keeps the axis labels within the figure
    plt = volumeslices!(ax, x, y, z, values, colorrange = extrema(values))
    Colorbar(fig[1, 2], limits = extrema(values), label = label)
    format(c) = i -> "$(round(c[i], digits = 1)) µm"
    sliders = SliderGrid(fig[2, 1:2],
                         (label = "x", range = eachindex(x), format = format(x), startvalue = nearest(x, 0)),
                         (label = "y", range = eachindex(y), format = format(y), startvalue = nearest(y, 0)),
                         (label = "Depth", range = eachindex(z), format = format(z), startvalue = length(z))).sliders
    for (slider, index) in zip(sliders, (:yz_index, :xz_index, :xy_index))
        on(i -> plt[index] = i, slider.value; update = true)
    end
    return fig
end
