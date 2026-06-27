#!/usr/bin/env julia

using Dates
using SwingbyChallenge

const OUTPUT_ROOT = normpath(
    joinpath(@__DIR__, "..", "docs", "images", "readme"),
)

function generate_example(
    config::Config,
    name::String;
    target::String,
    launch_date::DateTime,
    travel_days::Int,
    perturbers::Vector{String}=String[],
    plotted_bodies::Vector{String}=["earth", target],
)
    design = design_transfer(
        config;
        departure="earth",
        target=target,
        launch_date=launch_date,
        arrival_date=launch_date + Day(travel_days),
        perturbers=perturbers,
        correct=true,
    )
    output_path = joinpath(OUTPUT_ROOT, name)
    save_results(
        config,
        design,
        output_path;
        bodies=plotted_bodies,
    )
    println(name, ": ", transfer_summary(design))
    return design
end

config = Config()

generate_example(
    config,
    "earth_mars_2022";
    target="mars",
    launch_date=DateTime(2022, 9, 23),
    travel_days=260,
)

generate_example(
    config,
    "earth_jupiter_2020";
    target="jupiter",
    launch_date=DateTime(2020, 3, 31),
    travel_days=950,
)

generate_example(
    config,
    "earth_jupiter_perturbed_2020";
    target="jupiter",
    launch_date=DateTime(2020, 3, 31),
    travel_days=950,
    perturbers=["mars", "saturn"],
    plotted_bodies=["earth", "mars", "jupiter", "saturn"],
)
