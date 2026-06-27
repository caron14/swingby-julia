using Dates
using LinearAlgebra
using OrdinaryDiffEq
using StaticArrays

function _state_vector(state::PlanarState)
    return @SVector [state.r[1], state.r[2], state.v[1], state.v[2]]
end

function _planar_state(u)
    return PlanarState(u[1], u[2], u[3], u[4])
end

function _default_state_provider(config::Config)
    return (et, name) -> get_body_state_et(config, et, name)
end

function _collision_callbacks(
    config::Config,
    et0::Float64,
    perturbers::Vector{String},
    state_provider,
    collision_body::Base.RefValue{Union{Nothing,String}},
)
    callbacks = Any[]

    function sun_condition(u, t, integrator)
        return hypot(u[1], u[2]) - body(config, "sun").radius
    end
    function sun_collision!(integrator)
        collision_body[] = "sun"
        terminate!(integrator)
    end
    push!(callbacks, ContinuousCallback(sun_condition, sun_collision!))

    for name in perturbers
        model = body(config, name)
        model.collision_supported || continue
        condition = let body_name=name, radius=model.radius
            function (u, t, integrator)
                planet_r = state_provider(et0 + t, body_name).r
                return hypot(u[1] - planet_r[1], u[2] - planet_r[2]) -
                       radius
            end
        end
        affect! = let body_name=name
            function (integrator)
                collision_body[] = body_name
                terminate!(integrator)
            end
        end
        push!(callbacks, ContinuousCallback(condition, affect!))
    end
    return CallbackSet(callbacks...)
end

function _solve_segment(
    config::Config,
    initial_state::PlanarState,
    tspan::Tuple{Float64,Float64},
    save_times::Vector{Float64},
    et0::Float64,
    perturbers::Vector{String},
    state_provider;
    reltol::Float64,
    position_abstol::Float64,
    velocity_abstol::Float64,
)
    params = (
        config=config,
        et0=et0,
        perturbers=perturbers,
        state_provider=state_provider,
    )
    problem = ODEProblem(
        planar_equation_of_motion,
        _state_vector(initial_state),
        tspan,
        params,
    )
    collision_body = Ref{Union{Nothing,String}}(nothing)
    callbacks = _collision_callbacks(
        config,
        et0,
        perturbers,
        state_provider,
        collision_body,
    )
    solution = solve(
        problem,
        Vern9();
        saveat=save_times,
        tstops=save_times,
        callback=callbacks,
        reltol=reltol,
        abstol=SVector{4,Float64}(
            position_abstol,
            position_abstol,
            velocity_abstol,
            velocity_abstol,
        ),
    )
    collision_body[] === nothing ||
        throw(DomainError(
            collision_body[],
            "spacecraft intersects $(collision_body[])",
        ))
    successful_retcode(solution) ||
        error("orbit propagation failed with retcode $(solution.retcode)")
    return solution
end

"""
Propagate a complete planar state for `duration_s` seconds.

The Sun is always active. `perturbers` add heliocentric direct and indirect
accelerations, and maneuvers are applied exactly once at their elapsed epochs.
"""
function propagate_orbit(
    config::Config,
    initial_state::PlanarState;
    start_date::DateTime,
    duration_s::Real,
    perturbers::Vector{String}=String[],
    maneuvers::Vector{Maneuver}=Maneuver[],
    saveat_s::Real=SECONDS_PER_DAY,
    et0::Union{Nothing,Real}=nothing,
    state_provider=nothing,
    reltol::Real=1e-10,
    position_abstol::Real=1e-3,
    velocity_abstol::Real=1e-9,
)
    duration = Float64(duration_s)
    save_interval = Float64(saveat_s)
    duration > 0 || throw(ArgumentError("duration_s must be positive"))
    save_interval > 0 || throw(ArgumentError("saveat_s must be positive"))

    normalized_perturbers = unique(lowercase.(perturbers))
    all(name -> name != "sun", normalized_perturbers) ||
        throw(ArgumentError("the Sun is always included and must not be listed as a perturber"))
    foreach(name -> body(config, name), normalized_perturbers)

    sorted_maneuvers = sort(copy(maneuvers); by=m -> m.epoch_s)
    maneuver_times = [maneuver.epoch_s for maneuver in sorted_maneuvers]
    all(time -> 0 < time < duration, maneuver_times) ||
        throw(ArgumentError("maneuver epochs must be strictly inside the propagation interval"))
    length(unique(maneuver_times)) == length(maneuver_times) ||
        throw(ArgumentError("maneuver epochs must be unique"))

    initial_et = et0 === nothing ? datetime_to_et(start_date) : Float64(et0)
    provider = state_provider === nothing ?
               _default_state_provider(config) : state_provider

    output_times = collect(0.0:save_interval:duration)
    endpoint_tolerance = min(1.0, save_interval * 1e-6)
    if !isempty(output_times) &&
       abs(output_times[end] - duration) <= endpoint_tolerance
        output_times[end] = duration
    else
        push!(output_times, duration)
    end
    append!(output_times, maneuver_times)
    output_times = sort(unique(output_times))

    boundaries = [0.0; maneuver_times; duration]
    saved_times = Float64[]
    saved_states = PlanarState[]
    current_state = initial_state

    for segment_index in 1:(length(boundaries) - 1)
        start_time = boundaries[segment_index]
        stop_time = boundaries[segment_index + 1]
        if segment_index > 1
            maneuver = sorted_maneuvers[segment_index - 1]
            current_state = PlanarState(
                current_state.r,
                current_state.v + maneuver.delta_v,
            )
            if !isempty(saved_times) && saved_times[end] == start_time
                pop!(saved_times)
                pop!(saved_states)
            end
        end

        segment_save_times = [
            time for time in output_times if start_time <= time <= stop_time
        ]
        first(segment_save_times) == start_time ||
            pushfirst!(segment_save_times, start_time)
        last(segment_save_times) == stop_time ||
            push!(segment_save_times, stop_time)

        solution = _solve_segment(
            config,
            current_state,
            (start_time, stop_time),
            segment_save_times,
            initial_et,
            normalized_perturbers,
            provider;
            reltol=Float64(reltol),
            position_abstol=Float64(position_abstol),
            velocity_abstol=Float64(velocity_abstol),
        )
        append!(saved_times, Float64.(solution.t))
        append!(saved_states, _planar_state.(solution.u))
        current_state = saved_states[end]
    end

    et = initial_et .+ saved_times
    utc = [
        start_date + Millisecond(round(Int, time * 1000))
        for time in saved_times
    ]
    return TrajectoryResult(
        start_date,
        saved_times,
        et,
        utc,
        saved_states,
        sorted_maneuvers,
    )
end

function _arrival_residual(
    config::Config,
    initial_state::PlanarState,
    target::String,
    start_date::DateTime,
    duration_s::Float64,
    perturbers::Vector{String},
    et0::Float64,
    state_provider,
)
    trajectory = propagate_orbit(
        config,
        initial_state;
        start_date=start_date,
        duration_s=duration_s,
        perturbers=perturbers,
        saveat_s=duration_s,
        et0=et0,
        state_provider=state_provider,
    )
    target_state = state_provider(et0 + duration_s, target)
    residual = trajectory.states[end].r - target_state.r
    return residual, trajectory, target_state
end

"""
Correct the two initial velocity components to meet a target's planar position.
"""
function correct_transfer(
    config::Config,
    initial_state::PlanarState,
    target::AbstractString;
    start_date::DateTime,
    duration_s::Real,
    perturbers::Vector{String}=String[],
    tolerance_km::Real=100.0,
    max_iterations::Integer=10,
    finite_difference_step::Real=1e-5,
    output_saveat_s::Real=SECONDS_PER_DAY,
    et0::Union{Nothing,Real}=nothing,
    state_provider=nothing,
)
    duration = Float64(duration_s)
    normalized_target = lowercase(target)
    normalized_perturbers = lowercase.(perturbers)
    normalized_target in normalized_perturbers &&
        throw(ArgumentError("target body must not also be a perturber"))
    initial_et = et0 === nothing ? datetime_to_et(start_date) : Float64(et0)
    provider = state_provider === nothing ?
               _default_state_provider(config) : state_provider
    current = initial_state

    for iteration in 0:max_iterations
        residual, trajectory, target_state = _arrival_residual(
            config,
            current,
            normalized_target,
            start_date,
            duration,
            normalized_perturbers,
            initial_et,
            provider,
        )
        if norm(residual) <= tolerance_km
            final_trajectory = propagate_orbit(
                config,
                current;
                start_date=start_date,
                duration_s=duration,
                perturbers=normalized_perturbers,
                saveat_s=output_saveat_s,
                et0=initial_et,
                state_provider=provider,
            )
            final_target_state = provider(
                initial_et + duration,
                normalized_target,
            )
            final_miss = norm(
                final_trajectory.states[end].r - final_target_state.r,
            )
            final_miss <= tolerance_km ||
                error(
                    "final saved trajectory exceeds target tolerance: " *
                    "$(final_miss) km",
                )
            return current,
                final_trajectory,
                final_target_state,
                iteration,
                final_miss
        end
        iteration == max_iterations && break

        jacobian = zeros(2, 2)
        step = Float64(finite_difference_step)
        for axis in 1:2
            perturbation = axis == 1 ? Vector2(step, 0.0) : Vector2(0.0, step)
            perturbed = PlanarState(current.r, current.v + perturbation)
            perturbed_residual, _, _ = _arrival_residual(
                config,
                perturbed,
                normalized_target,
                start_date,
                duration,
                normalized_perturbers,
                initial_et,
                provider,
            )
            jacobian[:, axis] = (perturbed_residual - residual) / step
        end
        abs(det(jacobian)) > 1e-12 ||
            error("transfer correction Jacobian is singular")
        correction = Vector2(-(jacobian \ residual))

        accepted = false
        for scale in (1.0, 0.5, 0.25, 0.125, 0.0625)
            candidate = PlanarState(
                current.r,
                Vector2(current.v + scale * correction),
            )
            candidate_residual, _, _ = _arrival_residual(
                config,
                candidate,
                normalized_target,
                start_date,
                duration,
                normalized_perturbers,
                initial_et,
                provider,
            )
            if norm(candidate_residual) < norm(residual)
                current = candidate
                accepted = true
                break
            end
        end
        accepted || error("transfer correction line search failed")
    end
    error("transfer correction did not converge within $(max_iterations) iterations")
end

"""
Design a post-escape planar transfer from SPICE endpoints and a Lambert seed.
"""
function design_transfer(
    config::Config;
    departure::AbstractString,
    target::AbstractString,
    launch_date::DateTime,
    arrival_date::DateTime,
    path::Symbol=:short,
    direction::Symbol=:prograde,
    perturbers::Vector{String}=String[],
    correct::Bool=true,
    tolerance_km::Real=100.0,
)
    arrival_date > launch_date ||
        throw(ArgumentError("arrival_date must be after launch_date"))
    departure_name = lowercase(departure)
    target_name = lowercase(target)
    departure_name == target_name &&
        throw(ArgumentError("departure and target bodies must differ"))
    endpoint_names = Set([departure_name, target_name])
    isempty(intersect(endpoint_names, Set(lowercase.(perturbers)))) ||
        throw(ArgumentError("departure and target bodies cannot be perturbers"))

    et0 = datetime_to_et(launch_date)
    arrival_et = datetime_to_et(arrival_date)
    duration = arrival_et - et0
    provider = _default_state_provider(config)
    departure_state = provider(et0, departure_name)
    target_state = provider(et0 + duration, target_name)
    transfer_v1, transfer_v2 = solve_lambert_2d(
        departure_state.r,
        target_state.r,
        duration,
        body(config, "sun").gm;
        path=path,
        direction=direction,
    )
    lambert_initial = PlanarState(departure_state.r, transfer_v1)

    if correct
        corrected_initial, trajectory, corrected_target, iterations, miss =
            correct_transfer(
                config,
                lambert_initial,
                target_name;
                start_date=launch_date,
                duration_s=duration,
                perturbers=perturbers,
                tolerance_km=tolerance_km,
                et0=et0,
                state_provider=provider,
            )
        arrival_state = trajectory.states[end]
        metrics = TransferMetrics(
            corrected_initial.v - departure_state.v,
            arrival_state.v - corrected_target.v,
            norm(corrected_initial.v - departure_state.v)^2,
            norm(arrival_state.v - corrected_target.v),
            miss,
        )
        return TransferDesign(
            departure_name,
            target_name,
            launch_date,
            arrival_date,
            path,
            direction,
            corrected_initial,
            transfer_v2,
            trajectory,
            metrics,
            iterations,
        )
    end

    trajectory = propagate_orbit(
        config,
        lambert_initial;
        start_date=launch_date,
        duration_s=duration,
        perturbers=perturbers,
        et0=et0,
        state_provider=provider,
    )
    arrival_state = trajectory.states[end]
    miss = norm(arrival_state.r - target_state.r)
    metrics = TransferMetrics(
        transfer_v1 - departure_state.v,
        arrival_state.v - target_state.v,
        norm(transfer_v1 - departure_state.v)^2,
        norm(arrival_state.v - target_state.v),
        miss,
    )
    return TransferDesign(
        departure_name,
        target_name,
        launch_date,
        arrival_date,
        path,
        direction,
        lambert_initial,
        transfer_v2,
        trajectory,
        metrics,
        0,
    )
end

"""
Compute a patched-conic planar flyby for an incoming excess-velocity vector.
"""
function analyze_planar_flyby(
    config::Config,
    planet::AbstractString,
    incoming_v_inf;
    periapsis_altitude::Real,
    turn_side::Symbol=:left,
)
    turn_side in (:left, :right) ||
        throw(ArgumentError("turn_side must be :left or :right"))
    model = body(config, planet)
    model.collision_supported ||
        throw(ArgumentError(
            "$(planet) uses a barycenter ephemeris and cannot be used for close flyby analysis",
        ))
    altitude = Float64(periapsis_altitude)
    altitude >= 0 ||
        throw(ArgumentError("periapsis_altitude must be nonnegative"))
    velocity = Vector2(incoming_v_inf)
    speed = norm(velocity)
    speed > 0 || throw(ArgumentError("incoming_v_inf must be nonzero"))
    periapsis_radius = model.radius + altitude
    eccentricity = 1 + periapsis_radius * speed^2 / model.gm
    turn_angle = 2asin(1 / eccentricity)
    b_parameter = model.gm / speed^2 * sqrt(eccentricity^2 - 1)
    signed_angle = turn_side == :left ? turn_angle : -turn_angle
    rotation = @SMatrix [
        cos(signed_angle) -sin(signed_angle)
        sin(signed_angle) cos(signed_angle)
    ]
    outgoing = rotation * velocity
    return FlybyResult(
        Vector2(outgoing),
        turn_angle,
        b_parameter,
        periapsis_radius,
    )
end
