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
