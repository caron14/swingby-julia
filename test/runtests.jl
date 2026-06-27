using Dates
using LinearAlgebra
using StaticArrays
using Test

using SwingbyChallenge

const TEST_START = DateTime(2022, 1, 1)
const TEST_PROVIDER = (et, name) -> PlanarState(1.0e9, 0.0, 0.0, 0.0)

@testset "Configuration and coordinates" begin
    config = Config()
    @test config.frame == "ECLIPJ2000"
    @test body(config, "sun").gm ≈ 1.32712440018e11
    @test body(config, "earth").collision_supported
    @test !body(config, "jupiter").collision_supported
    @test_throws ArgumentError body(config, "unknown")

    x, y = transform_to_rotating_coordinate_system(
        [1.0];
        y=[0.0],
        omega=1.0,
        time=[pi / 2],
    )
    @test x ≈ [0.0] atol=1e-12
    @test y ≈ [-1.0] atol=1e-12
end

@testset "Planar dynamics" begin
    config = Config()
    state = @SVector [ASTRONOMICAL_UNIT_KM, 0.0, 0.0, 1.0]
    params = (
        config=config,
        et0=0.0,
        perturbers=String[],
        state_provider=TEST_PROVIDER,
    )
    derivative = planar_equation_of_motion(state, params, 0.0)
    expected = -body(config, "sun").gm / ASTRONOMICAL_UNIT_KM^2
    @test derivative[1:2] == @SVector [0.0, 1.0]
    @test derivative[3] ≈ expected rtol=1e-14
    @test derivative[4] == 0.0

    planet_r = @SVector [5ASTRONOMICAL_UNIT_KM, 0.0]
    provider = (et, name) ->
        PlanarState(planet_r, SVector{2,Float64}(0.0, 0.0))
    perturbed_params = (
        config=config,
        et0=0.0,
        perturbers=["jupiter"],
        state_provider=provider,
    )
    perturbed = planar_equation_of_motion(state, perturbed_params, 0.0)
    direct_indirect = body(config, "jupiter").gm * (
        (planet_r - state[1:2]) / norm(planet_r - state[1:2])^3 -
        planet_r / norm(planet_r)^3
    )
    @test perturbed[3:4] - derivative[3:4] ≈ direct_indirect rtol=1e-13
end

@testset "Lambert solver" begin
    config = Config()
    gm = body(config, "sun").gm
    r1 = ASTRONOMICAL_UNIT_KM
    r2 = 5.2ASTRONOMICAL_UNIT_KM
    semimajor = (r1 + r2) / 2
    tof = pi * sqrt(semimajor^3 / gm)
    v1, v2 = solve_lambert_2d(
        SVector{2,Float64}(r1, 0.0),
        SVector{2,Float64}(-r2, 0.0),
        tof,
        gm,
    )
    @test norm(v1) ≈ sqrt(gm * (2 / r1 - 1 / semimajor)) rtol=1e-12
    @test norm(v2) ≈ sqrt(gm * (2 / r2 - 1 / semimajor)) rtol=1e-12

    target = 5.2r1 * @SVector [cos(2.0), sin(2.0)]
    general_tof = 900SECONDS_PER_DAY
    general_v1, _ = solve_lambert_2d(
        SVector{2,Float64}(r1, 0.0),
        target,
        general_tof,
        gm,
    )
    trajectory = propagate_orbit(
        config,
        PlanarState(SVector{2,Float64}(r1, 0.0), general_v1);
        start_date=TEST_START,
        duration_s=general_tof,
        saveat_s=general_tof,
        et0=0.0,
        state_provider=TEST_PROVIDER,
    )
    @test norm(trajectory.states[end].r - target) < 1.0

    long_v1, _ = solve_lambert_2d(
        SVector{2,Float64}(r1, 0.0),
        target,
        general_tof,
        gm;
        path=:long,
        direction=:retrograde,
    )
    long_trajectory = propagate_orbit(
        config,
        PlanarState(SVector{2,Float64}(r1, 0.0), long_v1);
        start_date=TEST_START,
        duration_s=general_tof,
        saveat_s=general_tof,
        et0=0.0,
        state_provider=TEST_PROVIDER,
    )
    @test norm(long_trajectory.states[end].r - target) < 1.0
    @test_throws ArgumentError solve_lambert_2d(
        SVector{2,Float64}(r1, 0.0),
        target,
        general_tof,
        gm;
        path=:short,
        direction=:retrograde,
    )
    @test_throws LambertConvergenceError solve_lambert_2d(
        SVector{2,Float64}(r1, 0.0),
        SVector{2,Float64}(2r1, 0.0),
        general_tof,
        gm,
    )
end

@testset "Propagation invariants and timing" begin
    config = Config()
    gm = body(config, "sun").gm
    initial = PlanarState(
        ASTRONOMICAL_UNIT_KM,
        0.0,
        0.0,
        sqrt(gm / ASTRONOMICAL_UNIT_KM),
    )
    period = 2pi * sqrt(ASTRONOMICAL_UNIT_KM^3 / gm)
    trajectory = propagate_orbit(
        config,
        initial;
        start_date=TEST_START,
        duration_s=period,
        saveat_s=period / 100,
        et0=0.0,
        state_provider=TEST_PROVIDER,
    )
    radii = norm.(state.r for state in trajectory.states)
    energies = [
        dot(state.v, state.v) / 2 - gm / norm(state.r)
        for state in trajectory.states
    ]
    @test maximum(abs.(radii .- radii[1])) / radii[1] < 1e-9
    @test maximum(abs.(energies .- energies[1])) / abs(energies[1]) < 1e-9
    @test norm(trajectory.states[end].r - initial.r) < 1.0

    zero_gravity_bodies = copy(config.bodies)
    sun = body(config, "sun")
    zero_gravity_bodies["sun"] = BodyModel(
        sun.name,
        sun.spice_target,
        0.0,
        sun.radius,
        sun.collision_supported,
    )
    zero_gravity = Config(zero_gravity_bodies, config.frame)
    maneuver_time = SECONDS_PER_DAY
    timed = propagate_orbit(
        zero_gravity,
        PlanarState(1.0e8, 0.0, 1.0, 0.0);
        start_date=TEST_START,
        duration_s=2SECONDS_PER_DAY,
        saveat_s=SECONDS_PER_DAY,
        maneuvers=[Maneuver(maneuver_time, [0.5, 0.0])],
        et0=0.0,
        state_provider=TEST_PROVIDER,
    )
    @test timed.times_s == [0.0, SECONDS_PER_DAY, 2SECONDS_PER_DAY]
    @test timed.states[2].v ≈ @SVector [1.5, 0.0]
    @test timed.states[end].r[1] ≈
          1.0e8 + SECONDS_PER_DAY + 1.5SECONDS_PER_DAY

    near_daily_endpoint = propagate_orbit(
        zero_gravity,
        PlanarState(1.0e8, 0.0, 1.0, 0.0);
        start_date=TEST_START,
        duration_s=2SECONDS_PER_DAY + 0.002,
        saveat_s=SECONDS_PER_DAY,
        et0=0.0,
        state_provider=TEST_PROVIDER,
    )
    @test near_daily_endpoint.times_s == [
        0.0,
        SECONDS_PER_DAY,
        2SECONDS_PER_DAY + 0.002,
    ]
end

@testset "Transfer correction and analysis" begin
    config = Config()
    gm = body(config, "sun").gm
    r1 = @SVector [ASTRONOMICAL_UNIT_KM, 0.0]
    r2 = 2ASTRONOMICAL_UNIT_KM * @SVector [cos(1.2), sin(1.2)]
    tof = 400SECONDS_PER_DAY
    v1, _ = solve_lambert_2d(r1, r2, tof, gm)
    provider = (et, name) ->
        PlanarState(r2, SVector{2,Float64}(0.0, 0.0))
    corrected, trajectory, _, iterations, miss = correct_transfer(
        config,
        PlanarState(r1, v1),
        "mars";
        start_date=TEST_START,
        duration_s=tof,
        et0=0.0,
        state_provider=provider,
        tolerance_km=1.0,
    )
    @test corrected.v ≈ v1 atol=1e-8
    @test iterations == 0
    @test miss < 1.0
    @test length(trajectory.states) > 2
    @test norm(trajectory.states[end].r - r2) < 1.0

    estimate = hohmann_estimate(
        config,
        ASTRONOMICAL_UNIT_KM,
        5.2ASTRONOMICAL_UNIT_KM,
    )
    @test estimate.transfer_time_s / SECONDS_PER_DAY ≈ 997.8 atol=1.0
    @test synodic_period_days(365.25, 11.86 * 365.25) ≈ 398.88 atol=0.1

    flyby = analyze_planar_flyby(
        config,
        "earth",
        SVector{2,Float64}(10.0, 0.0);
        periapsis_altitude=300.0,
    )
    @test norm(flyby.outgoing_v_inf) ≈ 10.0
    @test 0 < flyby.turn_angle < pi
    @test flyby.periapsis_radius == body(config, "earth").radius + 300.0
    @test_throws ArgumentError analyze_planar_flyby(
        config,
        "jupiter",
        SVector{2,Float64}(10.0, 0.0);
        periapsis_altitude=1_000.0,
    )
end
