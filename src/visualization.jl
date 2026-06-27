using Plots

"""Plot a planar trajectory and selected SPICE body tracks in astronomical units."""
function plot_trajectory(
    config::Config,
    trajectory::TrajectoryResult;
    bodies::Vector{String}=String[],
    save_path=nothing,
    show_plot::Bool=false,
)
    spacecraft_x = [state.r[1] / ASTRONOMICAL_UNIT_KM for state in trajectory.states]
    spacecraft_y = [state.r[2] / ASTRONOMICAL_UNIT_KM for state in trajectory.states]
    plt = plot(
        spacecraft_x,
        spacecraft_y;
        color=:black,
        linewidth=2,
        label="spacecraft",
        aspect_ratio=:equal,
        xlabel="x (AU)",
        ylabel="y (AU)",
        title="2D ECLIPJ2000 Planar Trajectory",
        legend=:outertopright,
    )
    scatter!(plt, [0.0], [0.0]; color=:orange, markersize=8, label="Sun")

    for name in unique(lowercase.(bodies))
        states = [
            get_body_state_et(config, et, name)
            for et in trajectory.et
        ]
        x = [state.r[1] / ASTRONOMICAL_UNIT_KM for state in states]
        y = [state.r[2] / ASTRONOMICAL_UNIT_KM for state in states]
        plot!(plt, x, y; linewidth=1.5, label=name)
        scatter!(plt, [x[end]], [y[end]]; markersize=4, label=false)
    end
    scatter!(
        plt,
        [spacecraft_x[1], spacecraft_x[end]],
        [spacecraft_y[1], spacecraft_y[end]];
        markershape=[:circle, :square],
        color=:black,
        markersize=5,
        label=false,
    )

    if save_path !== nothing
        path = String(save_path)
        mkpath(dirname(path))
        savefig(plt, path)
    end
    show_plot && display(plt)
    return plt
end

"""Write the standard planar trajectory plot for a transfer design."""
function save_results(
    config::Config,
    design::TransferDesign,
    output_path;
    bodies::Vector{String}=[design.departure, design.target],
)
    mkpath(output_path)
    plot_trajectory(
        config,
        design.trajectory;
        bodies=bodies,
        save_path=joinpath(output_path, "trajectory.png"),
    )
    return output_path
end
