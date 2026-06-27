#!/usr/bin/env julia

using Dates
using SwingbyChallenge

config = Config()
candidates, _ = search_launch_window(
    config;
    departure="earth",
    target="jupiter",
    launch_dates=DateTime(2022, 10, 1):Day(2):DateTime(2022, 11, 15),
    travel_days=850:10:1_050,
    top_n=10,
)
corrected, failures = correct_best_candidates(config, candidates; count=3)
isempty(corrected) && error("no corrected transfer converged: $(failures)")
best = first(corrected)
println(transfer_summary(best))
save_results(config, best, "output_jupiter")
