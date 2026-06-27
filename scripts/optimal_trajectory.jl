#!/usr/bin/env julia

using Dates
using SwingbyChallenge

config = Config()
launch_dates = DateTime(2022, 9, 1):Day(5):DateTime(2022, 11, 30)
candidates, failures = search_launch_window(
    config;
    departure="earth",
    target="jupiter",
    launch_dates=launch_dates,
    travel_days=850:25:1_050,
    top_n=10,
)

println("Top planar Lambert candidates")
for candidate in candidates
    summary = transfer_summary(candidate)
    println(
        "$(Date(summary.launch_date)) -> $(Date(summary.arrival_date)): " *
        "C3=$(round(summary.c3; digits=2)), " *
        "arrival v_inf=$(round(summary.arrival_v_inf; digits=2)) km/s",
    )
end
println("Rejected candidates: $(length(failures))")
