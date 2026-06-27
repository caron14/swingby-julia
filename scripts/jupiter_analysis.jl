#!/usr/bin/env julia

using Dates
using SwingbyChallenge

config = Config()
estimate = hohmann_estimate(
    config,
    ASTRONOMICAL_UNIT_KM,
    5.2 * ASTRONOMICAL_UNIT_KM,
)
println("2D circular coplanar Hohmann estimate")
println("Transfer time: $(estimate.transfer_time_s / SECONDS_PER_DAY) days")
println("Departure delta-v: $(estimate.departure_delta_v) km/s")
println("Arrival delta-v: $(estimate.arrival_delta_v) km/s")
println("Earth-Jupiter synodic period: $(synodic_period_days(365.25, 11.86 * 365.25)) days")
