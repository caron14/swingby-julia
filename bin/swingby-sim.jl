#!/usr/bin/env julia

using Dates
using LinearAlgebra
using SwingbyChallenge

function parse_args()
    args = Dict{String,Any}(
        "target" => "jupiter",
        "output" => "",
        "launch_date" => "",
        "arrival_date" => "",
        "travel_days" => 0,
        "path" => "short",
        "direction" => "prograde",
    )
    i = 1
    while i <= length(ARGS)
        arg = ARGS[i]
        if arg in [
            "--target",
            "--output",
            "--launch-date",
            "--arrival-date",
            "--travel-days",
            "--path",
            "--direction",
        ]
            i == length(ARGS) &&
                throw(ArgumentError("missing value for $(arg)"))
            value = ARGS[i + 1]
            key = replace(arg[3:end], "-" => "_")
            args[key] = arg == "--travel-days" ? parse(Int, value) : value
            i += 2
        elseif arg in ["-h", "--help"]
            println("""
            Usage: julia --project=. bin/swingby-sim.jl [options]

            Options:
              --target jupiter|mars
              --output DIR
              --launch-date yyyy-mm-dd
              --arrival-date yyyy-mm-dd
              --travel-days DAYS
              --path short|long
              --direction prograde|retrograde

            The model starts after Earth escape and uses a 2D ECLIPJ2000
            planar Lambert transfer. Surface launch is not modeled.
            """)
            exit(0)
        else
            throw(ArgumentError("unknown argument: $(arg)"))
        end
    end
    return args
end

function preset(args)
    target = lowercase(args["target"])
    defaults = if target == "jupiter"
        (
            launch=DateTime(2022, 10, 13),
            travel_days=1_000,
            output="output_jupiter",
        )
    elseif target == "mars"
        (
            launch=DateTime(2022, 9, 23),
            travel_days=260,
            output="output",
        )
    else
        throw(ArgumentError("unknown target: $(target). Use jupiter or mars."))
    end

    launch = isempty(args["launch_date"]) ?
             defaults.launch : DateTime(args["launch_date"])
    arrival = if !isempty(args["arrival_date"])
        DateTime(args["arrival_date"])
    else
        days = args["travel_days"] > 0 ?
               args["travel_days"] : defaults.travel_days
        launch + Day(days)
    end
    return (
        target=target,
        output=isempty(args["output"]) ? defaults.output : args["output"],
        launch=launch,
        arrival=arrival,
        path=Symbol(lowercase(args["path"])),
        direction=Symbol(lowercase(args["direction"])),
    )
end

function main()
    params = preset(parse_args())
    config = Config()
    design = design_transfer(
        config;
        departure="earth",
        target=params.target,
        launch_date=params.launch,
        arrival_date=params.arrival,
        path=params.path,
        direction=params.direction,
        correct=true,
    )
    save_results(config, design, params.output)
    summary = transfer_summary(design)
    println("Model: $(summary.model)")
    println("Classification: $(summary.classification)")
    println("Launch: $(summary.launch_date)")
    println("Arrival: $(summary.arrival_date)")
    println("Departure v_inf: $(round(summary.departure_v_inf; digits=3)) km/s")
    println("Arrival v_inf: $(round(summary.arrival_v_inf; digits=3)) km/s")
    println("C3: $(round(summary.c3; digits=3)) km^2/s^2")
    println("Planar miss distance: $(round(summary.planar_miss_distance; digits=3)) km")
    println("Output: $(params.output)")
end

main()
