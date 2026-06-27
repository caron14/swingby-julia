module SwingbyChallenge

include("types.jl")
include("physics.jl")
include("coordinates.jl")
include("ephemeris.jl")
include("lambert.jl")
include("simulation.jl")
include("visualization.jl")
include("analysis.jl")

export ASTRONOMICAL_UNIT_KM,
    SECONDS_PER_DAY,
    BodyModel,
    Config,
    FlybyResult,
    LambertConvergenceError,
    Maneuver,
    PlanarState,
    TrajectoryResult,
    TransferDesign,
    TransferMetrics,
    analyze_planar_flyby,
    body,
    correct_best_candidates,
    correct_transfer,
    datetime_to_et,
    design_transfer,
    ensure_kernels!,
    get_body_state,
    get_body_state_et,
    get_body_state_timeseries,
    hohmann_estimate,
    planar_equation_of_motion,
    plot_trajectory,
    propagate_orbit,
    save_results,
    search_launch_window,
    solve_lambert_2d,
    synodic_period_days,
    transfer_summary,
    transform_to_rotating_coordinate_system,
    write_git_history_report

end
