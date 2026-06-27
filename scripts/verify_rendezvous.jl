#!/usr/bin/env julia

using Dates
using SwingbyChallenge

config = Config()
design = design_transfer(
    config;
    departure="earth",
    target="jupiter",
    launch_date=DateTime(2022, 10, 13),
    arrival_date=DateTime(2022, 10, 13) + Day(1_000),
    correct=true,
)
println(transfer_summary(design))
