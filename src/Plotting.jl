using GLMakie

# Temperature at the probes over time, and the temperature and thermal damage profiles on the beam axis
function plot_results(res::SimulationResult)
    fig = Figure(size = (1500, 480))
    z = res.z .* 1e6
    i, j = nearest(res.x, 0), nearest(res.y, 0)

    ax = Axis(fig[1, 1], xlabel = "Time (ms)", ylabel = "Temperature (°C)", title = "Temperature at the probes")
    for (s, p) in enumerate(res.probes)
        lines!(ax, res.t .* 1e3, res.T_probe[:, s], label = "$(round.(p .* 1e6, digits = 1)) µm")
    end
    isempty(res.probes) || axislegend(ax)

    ax = Axis(fig[1, 2], xlabel = "Depth (µm)", ylabel = "Temperature (°C)", title = "Temperature profiles")
    for (s, t) in enumerate(res.t_snapshot)
        lines!(ax, z, res.T_snapshot[i, j, :, s], label = "$(round(t * 1e3, digits = 3)) ms")
    end
    lines!(ax, z, res.T_peak[i, j, :], color = :black, linestyle = :dash, label = "peak")
    axislegend(ax)

    ax = Axis(fig[1, 3], xlabel = "Depth (µm)", ylabel = "Ω", yscale = log10, title = "Thermal damage")
    lines!(ax, z, max.(res.Omega[i, j, :], 1e-4))  # the clamp keeps the log scale finite, below the visible range
    ylims!(ax, low = 1e-3)
    hlines!(ax, 0.5, color = :gray, linestyle = :dash)
    vlines!(ax, coagulation_depth(res) * 1e6, color = :red, linestyle = :dash)

    return fig
end
