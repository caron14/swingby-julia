using Dates
using LinearAlgebra

"""Return a circular, coplanar Hohmann estimate between two orbital radii."""
function hohmann_estimate(
    config::Config,
    departure_radius::Real,
    target_radius::Real,
)
    r1 = Float64(departure_radius)
    r2 = Float64(target_radius)
    r1 > 0 && r2 > 0 ||
        throw(ArgumentError("orbital radii must be positive"))
    gm_sun = body(config, "sun").gm
    semimajor = (r1 + r2) / 2
    transfer_time_s = pi * sqrt(semimajor^3 / gm_sun)
    departure_circular_speed = sqrt(gm_sun / r1)
    arrival_circular_speed = sqrt(gm_sun / r2)
    departure_transfer_speed = sqrt(gm_sun * (2 / r1 - 1 / semimajor))
    arrival_transfer_speed = sqrt(gm_sun * (2 / r2 - 1 / semimajor))
    return (
        transfer_time_s=transfer_time_s,
        departure_delta_v=abs(departure_transfer_speed - departure_circular_speed),
        arrival_delta_v=abs(arrival_circular_speed - arrival_transfer_speed),
        semimajor_axis=semimajor,
    )
end

"""Return the synodic period, in days, of two positive orbital periods."""
function synodic_period_days(period1_days::Real, period2_days::Real)
    period1 = Float64(period1_days)
    period2 = Float64(period2_days)
    period1 > 0 && period2 > 0 ||
        throw(ArgumentError("orbital periods must be positive"))
    denominator = abs(1 / period1 - 1 / period2)
    denominator > 0 ||
        throw(ArgumentError("equal orbital periods have no finite synodic period"))
    return 1 / denominator
end

"""Rank a grid of planar Lambert candidates by C3 and arrival excess speed."""
function search_launch_window(
    config::Config;
    departure::AbstractString,
    target::AbstractString,
    launch_dates,
    travel_days,
    path::Symbol=:short,
    direction::Symbol=:prograde,
    perturbers::Vector{String}=String[],
    top_n::Integer=10,
)
    top_n > 0 || throw(ArgumentError("top_n must be positive"))
    candidates = TransferDesign[]
    failures = NamedTuple[]

    for launch_date in launch_dates
        launch = DateTime(launch_date)
        for days in travel_days
            days > 0 || continue
            arrival = launch + Day(days)
            try
                push!(
                    candidates,
                    design_transfer(
                        config;
                        departure=departure,
                        target=target,
                        launch_date=launch,
                        arrival_date=arrival,
                        path=path,
                        direction=direction,
                        perturbers=perturbers,
                        correct=false,
                    ),
                )
            catch error
                if error isa LambertConvergenceError ||
                   error isa DomainError ||
                   error isa ArgumentError ||
                   error isa ErrorException
                    push!(failures, (
                        launch_date=launch,
                        travel_days=Int(days),
                        reason=sprint(showerror, error),
                    ))
                else
                    rethrow()
                end
            end
        end
    end

    sort!(
        candidates;
        by=design -> (
            design.metrics.c3,
            design.metrics.arrival_delta_v,
            design.metrics.miss_distance,
        ),
    )
    count = min(top_n, length(candidates))
    return candidates[1:count], failures
end

"""Apply N-body terminal correction to the leading launch-window candidates."""
function correct_best_candidates(
    config::Config,
    candidates::Vector{TransferDesign};
    count::Integer=3,
    perturbers::Vector{String}=String[],
    tolerance_km::Real=100.0,
)
    corrected = TransferDesign[]
    failures = NamedTuple[]
    for candidate in candidates[1:min(count, length(candidates))]
        try
            push!(
                corrected,
                design_transfer(
                    config;
                    departure=candidate.departure,
                    target=candidate.target,
                    launch_date=candidate.launch_date,
                    arrival_date=candidate.arrival_date,
                    path=candidate.path,
                    direction=candidate.direction,
                    perturbers=perturbers,
                    correct=true,
                    tolerance_km=tolerance_km,
                ),
            )
        catch error
            push!(failures, (
                launch_date=candidate.launch_date,
                arrival_date=candidate.arrival_date,
                reason=sprint(showerror, error),
            ))
        end
    end
    sort!(
        corrected;
        by=design -> (
            design.metrics.miss_distance,
            design.metrics.c3,
            design.metrics.arrival_delta_v,
        ),
    )
    return corrected, failures
end

"""Return user-facing physical metrics and classification for a transfer."""
function transfer_summary(design::TransferDesign)
    classification = design.metrics.miss_distance <= 100 &&
                     design.metrics.arrival_delta_v <= 1e-3 ?
                     "rendezvous" : "intercept"
    return (
        model="2D ECLIPJ2000 planar approximation",
        classification=classification,
        departure=design.departure,
        target=design.target,
        launch_date=design.launch_date,
        arrival_date=design.arrival_date,
        path=design.path,
        direction=design.direction,
        travel_days=(design.arrival_date - design.launch_date).value /
                    (1000 * SECONDS_PER_DAY),
        departure_v_inf=norm(design.metrics.v_inf_departure),
        arrival_v_inf=norm(design.metrics.v_inf_arrival),
        c3=design.metrics.c3,
        arrival_delta_v=design.metrics.arrival_delta_v,
        planar_miss_distance=design.metrics.miss_distance,
        correction_iterations=design.correction_iterations,
    )
end

function write_git_history_report(; output_path="git_history.md", since="30 days ago")
    command = `git log --since=$since --pretty=format:%an%x7C%s`
    history = read(command, String)
    commits = Dict{String,Dict{String,Vector{String}}}()
    for line in split(chomp(history), '\n')
        isempty(line) && continue
        parts = split(line, '|'; limit=2)
        length(parts) == 2 || continue
        author, message = parts
        feature, description = occursin(":", message) ?
                               split(message, ":"; limit=2) :
                               ("general", message)
        author_map = get!(commits, author, Dict{String,Vector{String}}())
        push!(get!(author_map, strip(feature), String[]), strip(description))
    end

    open(output_path, "w") do io
        println(io, "# Git History - Last 30 Days\n")
        for author in sort(collect(keys(commits)))
            println(io, "## Team Member: $(author)\n")
            for feature in sort(collect(keys(commits[author])))
                println(io, "### Feature: $(feature)")
                for message in commits[author][feature]
                    println(io, "- $(message)")
                end
                println(io)
            end
        end
    end
    return output_path
end
