using Dates
using StaticArrays

const Vector2 = SVector{2,Float64}

"""Position (km) and velocity (km/s) in the two-dimensional ECLIPJ2000 plane."""
struct PlanarState
    r::Vector2
    v::Vector2
end

PlanarState(x::Real, y::Real, vx::Real, vy::Real) =
    PlanarState(Vector2(x, y), Vector2(vx, vy))

"""Physical and SPICE metadata for a modeled solar-system body."""
struct BodyModel
    name::String
    spice_target::String
    gm::Float64
    radius::Float64
    collision_supported::Bool
end

"""Instantaneous planar velocity change at elapsed propagation time `epoch_s`."""
struct Maneuver
    epoch_s::Float64
    delta_v::Vector2
end

Maneuver(epoch_s::Real, delta_v::AbstractVector{<:Real}) =
    Maneuver(Float64(epoch_s), Vector2(delta_v))

"""Saved states and exact elapsed/ephemeris times from one propagation."""
struct TrajectoryResult
    start_date::DateTime
    times_s::Vector{Float64}
    et::Vector{Float64}
    utc::Vector{DateTime}
    states::Vector{PlanarState}
    maneuvers::Vector{Maneuver}
end

"""Departure, arrival, energy, and terminal-error metrics for a transfer."""
struct TransferMetrics
    v_inf_departure::Vector2
    v_inf_arrival::Vector2
    c3::Float64
    arrival_delta_v::Float64
    miss_distance::Float64
end

"""A Lambert-seeded and optionally corrected planar interplanetary transfer."""
struct TransferDesign
    departure::String
    target::String
    launch_date::DateTime
    arrival_date::DateTime
    path::Symbol
    direction::Symbol
    initial_state::PlanarState
    arrival_lambert_velocity::Vector2
    trajectory::TrajectoryResult
    metrics::TransferMetrics
    correction_iterations::Int
end

"""Result of a patched-conic planar gravity-assist calculation."""
struct FlybyResult
    outgoing_v_inf::Vector2
    turn_angle::Float64
    b_parameter::Float64
    periapsis_radius::Float64
end
